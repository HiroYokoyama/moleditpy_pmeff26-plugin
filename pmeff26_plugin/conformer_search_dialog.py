"""Conformational search and live 3D preview dialog for PMEFF26."""

from __future__ import annotations

import logging
from typing import Any, List, Optional

# pylint: disable=no-name-in-module
from PySide6.QtCore import Qt, QThread, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QMessageBox,
    QProgressBar,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from .conformer_search import filter_conformers, search_conformers
from .parameters import ParameterError

logger = logging.getLogger(__name__)

WINDOW_KEY = "pmeff26_conformer_search"
TITLE = "PMEFF26 Conformational Search"


def _current_mol(context: Any):
    """Read the active RDKit molecule from *context*."""
    mol = getattr(context, "current_mol", None)
    if mol is not None:
        return mol
    return getattr(context, "current_molecule", None)


def _host_window(context: Any):
    getter = getattr(context, "get_main_window", None)
    if callable(getter):
        return getter()
    return getattr(context, "main_window", None)


class ConformerSearchWorker(QThread):
    """Embeds and optimizes conformers with PMEFF26 off the GUI thread."""

    progress = Signal(int, int, str)
    failed = Signal(str)
    refused = Signal(object)
    completed = Signal(object, list, bool)

    def __init__(self, mol: Any, num_confs: int, max_iter: int, parent=None):
        super().__init__(parent)
        self.mol = mol
        self.num_confs = num_confs
        self.max_iter = max_iter
        self._stop = False

    def stop(self) -> None:
        """Request early termination between batches or optimization steps."""
        self._stop = True

    def run(self) -> None:
        try:
            mol_calc, results, was_stopped = search_conformers(
                self.mol,
                num_confs=self.num_confs,
                max_iter=self.max_iter,
                progress_callback=lambda done, total, msg: self.progress.emit(done, total, msg),
                cancel_callback=lambda: self._stop,
            )
            if not results and not was_stopped:
                self.failed.emit("Optimization failed with PMEFF26.")
                return
            self.completed.emit(mol_calc, results, was_stopped)
        except ParameterError as exc:
            self.refused.emit(exc)
        except Exception as exc:  # pylint: disable=broad-exception-caught
            logger.exception("PMEFF26 conformational search failed")
            self.failed.emit(f"Error during search: {exc}")


class ConformerSearchDialog(QDialog):
    """Modeless dialog for sampling, ranking, and previewing PMEFF26 conformers."""

    def __init__(self, context: Any, max_iter_fn, refused_fn=None, parent=None):
        super().__init__(parent)
        self.context = context
        self._max_iter_fn = max_iter_fn
        self._refused_fn = refused_fn
        self.setWindowTitle(f"{TITLE} & Preview")
        self.resize(460, 560)

        self.target_mol = _current_mol(context)
        self.temp_mol = None
        self.conformer_data: List[tuple] = []
        self.results_raw: List[tuple] = []
        self.worker: Optional[ConformerSearchWorker] = None
        self._pending_close: Optional[str] = None

        self.original_coords: list = []
        self.preview_coords: Optional[list] = None
        self._snapshot_original(self.target_mol)

        self._init_ui()

    def _snapshot_original(self, mol: Any) -> None:
        self.original_coords = []
        if mol is not None and mol.GetNumConformers() > 0:
            conf = mol.GetConformer()
            self.original_coords = [
                conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms())
            ]

    def _init_ui(self) -> None:
        layout = QVBoxLayout(self)

        self.lbl_info = QLabel(
            "Click 'Run Search' to generate and optimize conformers with PMEFF26.\n"
            "Select a row to preview."
        )
        layout.addWidget(self.lbl_info)

        controls = QHBoxLayout()
        controls.addWidget(QLabel("Conformers:"))
        self.spin_confs = QSpinBox()
        self.spin_confs.setRange(1, 1000)
        self.spin_confs.setValue(30)
        controls.addWidget(self.spin_confs)
        controls.addStretch()
        layout.addLayout(controls)

        self.cb_show_all = QCheckBox("Show All Conformers (ignore energy redundancy)")
        self.cb_show_all.setChecked(False)
        self.cb_show_all.toggled.connect(self.apply_filter_and_update)
        layout.addWidget(self.cb_show_all)

        self.progress = QProgressBar()
        self.progress.setRange(0, 100)
        self.progress.setValue(0)
        self.progress.setVisible(False)
        layout.addWidget(self.progress)

        self.table = QTableWidget()
        self.table.setColumnCount(3)
        self.table.setHorizontalHeaderLabels(
            ["Rank", "Rel. Energy (kcal/mol)", "Energy (kcal/mol)"]
        )
        self.table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.Stretch
        )
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.currentItemChanged.connect(self.preview_conformer)
        layout.addWidget(self.table)

        buttons = QHBoxLayout()
        self.btn_run = QPushButton("Run Search")
        self.btn_run.clicked.connect(self.run_search)

        self.btn_stop = QPushButton("Stop")
        self.btn_stop.setEnabled(False)
        self.btn_stop.clicked.connect(self.stop_search)

        self.btn_close = QPushButton("Close")
        self.btn_close.clicked.connect(self.accept)

        buttons.addWidget(self.btn_run)
        buttons.addWidget(self.btn_stop)
        buttons.addWidget(self.btn_close)
        layout.addLayout(buttons)

    def _unregister(self) -> None:
        reg = getattr(self.context, "register_window", None)
        if callable(reg):
            reg(WINDOW_KEY, None)

    def accept(self) -> None:
        if not self._shutdown_worker():
            self._pending_close = "accept"
            return
        if self.target_mol is not None and _current_mol(self.context) is self.target_mol:
            push_undo = getattr(self.context, "push_undo_checkpoint", None)
            if callable(push_undo):
                push_undo()
        super().accept()
        self._unregister()

    def reject(self) -> None:
        if not self._shutdown_worker():
            self._pending_close = "reject"
            return
        if (
            self.target_mol is not None
            and _current_mol(self.context) is self.target_mol
            and self.original_coords
            and self._preview_on_screen()
        ):
            conf = self.target_mol.GetConformer()
            for i, pos in enumerate(self.original_coords):
                conf.SetAtomPosition(i, pos)
            refresh = getattr(self.context, "refresh_3d_view", None)
            if callable(refresh):
                refresh()
        super().reject()
        self._unregister()

    def closeEvent(self, event) -> None:  # pylint: disable=invalid-name
        self.accept()
        event.ignore()

    def _preview_on_screen(self) -> bool:
        if self.preview_coords is None or self.target_mol is None:
            return False
        conf = self.target_mol.GetConformer()
        return len(self.preview_coords) == self.target_mol.GetNumAtoms() and all(
            tuple(conf.GetAtomPosition(i)) == pos
            for i, pos in enumerate(self.preview_coords)
        )

    def _shutdown_worker(self) -> bool:
        worker = self.worker
        if worker is not None and worker.isRunning():
            worker.stop()
            self.lbl_info.setText("Stopping search before closing...")
            return False
        self.worker = None
        return True

    def _worker_finished(self) -> None:
        self.worker = None
        self._set_running(False)
        pending = self._pending_close
        self._pending_close = None
        if pending == "accept":
            self.accept()
        elif pending == "reject":
            self.reject()

    def _set_running(self, running: bool) -> None:
        self.btn_run.setEnabled(not running)
        self.btn_stop.setEnabled(running)
        self.spin_confs.setEnabled(not running)
        self.progress.setVisible(running)
        if running:
            self.progress.setValue(0)

    def run_search(self) -> None:
        """Start conformer sampling and PMEFF26 optimization in the background."""
        if self.worker is not None:
            return
        current_mol = _current_mol(self.context)
        if current_mol is None:
            QMessageBox.warning(self, TITLE, "No molecule loaded.")
            return
        if current_mol.GetNumConformers() == 0:
            QMessageBox.warning(self, TITLE, "Molecule has no 3D coordinates.")
            return
        from rdkit import Chem  # pylint: disable=import-outside-toplevel

        if len(Chem.GetMolFrags(current_mol)) > 1:  # pylint: disable=no-member
            QMessageBox.warning(
                self,
                TITLE,
                "The molecule consists of separate fragments (a salt, complex or "
                "dimer). Their arrangement cannot be searched; run the search on "
                "one fragment at a time.",
            )
            return

        if current_mol is not self.target_mol or not self._preview_on_screen():
            self.target_mol = current_mol
            self.preview_coords = None
            self._snapshot_original(self.target_mol)

        self.temp_mol = None
        self.results_raw = []
        self.conformer_data = []
        self.table.setRowCount(0)
        self._set_running(True)
        self.lbl_info.setText("Running PMEFF26 conformational search...")

        mol_copy = Chem.Mol(self.target_mol)  # pylint: disable=no-member
        self.worker = ConformerSearchWorker(
            mol_copy, self.spin_confs.value(), self._max_iter_fn(), parent=self
        )
        self.worker.progress.connect(self.on_progress)
        self.worker.failed.connect(self.on_failed)
        self.worker.refused.connect(self.on_refused)
        self.worker.completed.connect(self.on_completed)
        self.worker.finished.connect(self._worker_finished)
        self.worker.start()

    def stop_search(self) -> None:
        """Stop the running search while keeping conformers found so far."""
        if self.worker is None:
            return
        self.worker.stop()
        self.btn_stop.setEnabled(False)
        self.lbl_info.setText("Stopping... (keeping conformers found so far)")

    def on_progress(self, done: int, total: int, message: str) -> None:
        """Update progress bar and status text."""
        if total > 0:
            self.progress.setValue(int(done * 100 / total))
        self.lbl_info.setText(message)

    def on_failed(self, message: str) -> None:
        """Display an error message when the search fails."""
        self._set_running(False)
        QMessageBox.warning(self, TITLE, message)
        self.lbl_info.setText("Failed.")

    def on_refused(self, exc: ParameterError) -> None:
        """Display PMEFF26's standard missing-parameter refusal."""
        self._set_running(False)
        self.lbl_info.setText("Molecule outside PMEFF26 parameter set.")
        if callable(self._refused_fn):
            self._refused_fn(exc)
        else:
            QMessageBox.warning(self, TITLE, str(exc))

    def on_completed(self, mol_calc: Any, results: list, was_stopped: bool) -> None:
        """Receive finished conformers and populate the results table."""
        self._set_running(False)
        if _current_mol(self.context) is not self.target_mol:
            self.lbl_info.setText("Molecule changed. Restart search.")
            return
        if not results:
            self.lbl_info.setText("Stopped before any conformer was optimized.")
            return
        self.temp_mol = mol_calc
        self.results_raw = results
        self.apply_filter_and_update()
        if was_stopped:
            self.lbl_info.setText(f"Stopped. {self.lbl_info.text()}")

    def apply_filter_and_update(self) -> None:
        """Filter redundant conformers according to the checkbox and refresh the table."""
        if not self.results_raw:
            return
        if self.cb_show_all.isChecked():
            self.conformer_data = list(self.results_raw)
        else:
            self.conformer_data = filter_conformers(self.results_raw)
        self.update_table()
        message = (
            f"Showing {len(self.conformer_data)} conformers "
            f"(Total found: {len(self.results_raw)})."
        )
        n_unconverged = sum(len(entry) > 2 for entry in self.conformer_data)
        if n_unconverged:
            message += f"\n{n_unconverged} did not converge (listed last, not ranked)."
        self.lbl_info.setText(message)

    def update_table(self) -> None:
        """Populate the table with ranked conformers and relative energies."""
        self.table.setRowCount(0)
        converged_energies = [e[0] for e in self.conformer_data if len(e) == 2]
        base_energy = min(converged_energies) if converged_energies else (
            self.conformer_data[0][0] if self.conformer_data else 0.0
        )
        for rank, entry in enumerate(self.conformer_data):
            energy, cid = entry[0], entry[1]
            unconverged = len(entry) > 2
            row_idx = self.table.rowCount()
            self.table.insertRow(row_idx)

            rank_item = QTableWidgetItem("-" if unconverged else str(rank + 1))
            rank_item.setData(Qt.ItemDataRole.UserRole, cid)
            self.table.setItem(row_idx, 0, rank_item)

            rel_str = "-" if unconverged else f"{energy - base_energy:.4f}"
            self.table.setItem(row_idx, 1, QTableWidgetItem(rel_str))

            energy_str = f"{energy:.4f}" + (" (not converged)" if unconverged else "")
            self.table.setItem(row_idx, 2, QTableWidgetItem(energy_str))

    def preview_conformer(self, current, _previous) -> None:
        """Display the selected conformer in MoleditPy's 3D view."""
        if self.temp_mol is None or self.target_mol is None or current is None:
            return
        if _current_mol(self.context) is not self.target_mol:
            self.lbl_info.setText("Molecule changed in main window. Restart search.")
            return

        row = current.row()
        cid = self.table.item(row, 0).data(Qt.ItemDataRole.UserRole)
        if self.temp_mol.GetNumAtoms() != self.target_mol.GetNumAtoms():
            self.lbl_info.setText("Error: Molecule changed in main window. Restart search.")
            return

        source_conf = self.temp_mol.GetConformer(cid)
        target_conf = self.target_mol.GetConformer()
        self.preview_coords = []
        for i in range(self.target_mol.GetNumAtoms()):
            pos = source_conf.GetAtomPosition(i)
            target_conf.SetAtomPosition(i, pos)
            self.preview_coords.append(tuple(pos))

        if hasattr(self.context, "current_mol"):
            self.context.current_mol = self.target_mol
        refresh = getattr(self.context, "refresh_3d_view", None)
        if callable(refresh):
            refresh()


def show_conformer_search(context: Any, max_iter_fn, refused_fn=None) -> Optional[ConformerSearchDialog]:
    """Open or raise the modeless PMEFF26 conformational search dialog."""
    mw = _host_window(context)
    if _current_mol(context) is None:
        QMessageBox.warning(mw, TITLE, "No molecule loaded.")
        return None

    get_win = getattr(context, "get_window", None)
    if callable(get_win):
        existing = get_win(WINDOW_KEY)
        if existing is not None:
            existing.show()
            existing.raise_()
            existing.activateWindow()
            return existing

    dialog = ConformerSearchDialog(context, max_iter_fn, refused_fn=refused_fn, parent=mw)
    reg_win = getattr(context, "register_window", None)
    if callable(reg_win):
        reg_win(WINDOW_KEY, dialog)
    dialog.show()
    return dialog
