"""Approximate IR spectrum window: curve and sticks drawn with QPainter."""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np

# pylint: disable=no-name-in-module
from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QDialog,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .result_dialog import _show_modeless

LOW, HIGH = 400.0, 4000.0  # cm^-1, drawn from HIGH (left) to LOW (right)
DEFAULT_SCALE = 0.96  # usual factor from harmonic DFT to observed frequencies
DEFAULT_WIDTH = 15.0  # Lorentzian half width, cm^-1
NOTE = (
    "Approximate guide only. Peak positions of a force field are typically "
    "uncertain by several tens of cm⁻¹ and heights are rough. Do not use this "
    "to tell similar compounds apart."
)


def broaden(freqs: Sequence[float], intensities: Sequence[float], grid: np.ndarray,
            scale: float = DEFAULT_SCALE, width: float = DEFAULT_WIDTH) -> np.ndarray:
    """Sum of Lorentzians whose height is the intensity of the mode."""
    out = np.zeros_like(grid, dtype=float)
    for f, i in zip(freqs, intensities):
        if f > 0.0:
            out += i / (1.0 + ((grid - f * scale) / width) ** 2)
    return out


class SpectrumPlot(QWidget):
    """Peaks hang downwards as in a transmission spectrum, high wavenumber left."""

    def __init__(self, freqs, intensities, parent=None):
        super().__init__(parent)
        self.freqs, self.intensities = list(freqs), list(intensities)
        self.scale, self.width_cm = DEFAULT_SCALE, DEFAULT_WIDTH
        self.show_lines = True
        self.grid = np.arange(LOW, HIGH + 1.0, 2.0)
        self.setMinimumSize(640, 320)

    def curve(self) -> np.ndarray:
        """Broadened intensities on the drawing grid."""
        return broaden(self.freqs, self.intensities, self.grid, self.scale, self.width_cm)

    def lines(self) -> list:
        """(scaled wavenumber, intensity) of every mode inside the window."""
        return [
            (f * self.scale, i)
            for f, i in zip(self.freqs, self.intensities)
            if LOW <= f * self.scale <= HIGH
        ]

    def paintEvent(self, _event) -> None:  # pylint: disable=invalid-name
        """Draw the baseline on top and the absorption below it."""
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.fillRect(self.rect(), QColor("white"))
        area = QRectF(12, 24, self.width() - 24, self.height() - 52)
        y = self.curve()
        top = float(y.max()) or 1.0

        def px(wavenumber):
            return area.left() + (HIGH - wavenumber) / (HIGH - LOW) * area.width()

        def py(value):
            return area.top() + value / top * area.height() * 0.88

        painter.setPen(QPen(QColor("black"), 1))
        painter.drawLine(area.bottomLeft(), area.bottomRight())
        for tick in range(500, 4001, 500):
            x = px(tick)
            painter.drawLine(QPointF(x, area.bottom()), QPointF(x, area.bottom() + 5))
            painter.drawText(QRectF(x - 30, area.bottom() + 7, 60, 16),
                             Qt.AlignmentFlag.AlignCenter, str(tick))
        if self.show_lines:
            painter.setPen(QPen(QColor("#c0392b"), 1))
            for w, v in self.lines():
                painter.drawLine(QPointF(px(w), area.top()), QPointF(px(w), py(v)))
        painter.setPen(QPen(QColor("#1f4e99"), 1.5))
        painter.drawPolyline(QPolygonF([QPointF(px(w), py(v)) for w, v in zip(self.grid, y)]))
        painter.setPen(QColor("#444444"))
        labelled: list = []
        for k in np.argsort(y)[::-1]:  # label the highest separate maxima
            if len(labelled) == 8 or y[k] < 0.05 * top:
                break
            if 0 < k < len(y) - 1 and y[k] >= y[k - 1] and y[k] >= y[k + 1]:
                x = px(self.grid[k])
                if all(abs(x - other) > 34 for other in labelled):
                    labelled.append(x)
                    painter.drawText(QRectF(x - 30, py(y[k]) + 3, 60, 14),
                                     Qt.AlignmentFlag.AlignCenter, f"{self.grid[k]:.0f}")
        painter.drawText(QRectF(area.left(), 2, area.width(), 16),
                         Qt.AlignmentFlag.AlignRight, "wavenumber (cm⁻¹)")
        painter.end()


def show_spectrum(freqs, intensities, parent: Any = None) -> QDialog:
    """Open the spectrum of the given modes in a window of its own."""
    dialog = QDialog(parent if isinstance(parent, QWidget) else None)
    dialog.setWindowTitle("PMEFF26 IR Spectrum (approximate)")
    dialog.resize(760, 460)
    layout = QVBoxLayout(dialog)
    plot = SpectrumPlot(freqs, intensities)
    layout.addWidget(plot, 1)
    controls = QHBoxLayout()

    def spin(text, value, low, high, step, decimals, apply):
        box = QDoubleSpinBox()
        box.setDecimals(decimals)
        box.setRange(low, high)
        box.setSingleStep(step)
        box.setValue(value)

        def changed(new):
            apply(new)
            plot.update()

        box.valueChanged.connect(changed)
        controls.addWidget(QLabel(text))
        controls.addWidget(box)

    spin("Frequency scale:", plot.scale, 0.8, 1.2, 0.01, 2, lambda v: setattr(plot, "scale", v))
    spin("Line half width (cm⁻¹):", plot.width_cm, 2, 60, 1, 0,
         lambda v: setattr(plot, "width_cm", v))
    sticks = QCheckBox("Line spectrum")
    sticks.setChecked(plot.show_lines)

    def toggle(on):
        plot.show_lines = bool(on)
        plot.update()

    sticks.toggled.connect(toggle)
    controls.addWidget(sticks)
    controls.addStretch(1)
    copy = QPushButton("Copy data")

    def copy_data():
        rows = "\n".join(f"{w:.0f}\t{v:.3f}" for w, v in zip(plot.grid, plot.curve()))
        QApplication.clipboard().setText("wavenumber\tintensity\n" + rows)

    copy.clicked.connect(copy_data)
    controls.addWidget(copy)
    layout.addLayout(controls)
    note = QLabel(NOTE)
    note.setWordWrap(True)
    layout.addWidget(note)
    _show_modeless(dialog)
    return dialog
