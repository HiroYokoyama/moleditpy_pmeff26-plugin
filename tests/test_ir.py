"""IR intensity model: derivatives, fit recovery and the spectrum curve."""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("scipy")

from fitting import fit as fitmod  # noqa: E402
from fitting.fit_ir import fit_ir  # noqa: E402
from fitting.init_parameters import skeleton  # noqa: E402
from pmeff26_plugin.assign import assign  # noqa: E402
from pmeff26_plugin.ir import dipole_derivatives, intensities, terms  # noqa: E402
from pmeff26_plugin.parameters import ParameterSet, default_parameters  # noqa: E402


def _molecule(smiles, seed=7):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=seed)
    return mol


def test_dipole_derivative_matches_the_dipole_of_moved_atoms():
    """Static charges only: d mu / d x is the derivative of sum q x."""
    mol = _molecule("CCO")
    a = assign(mol, default_parameters())
    x = mol.GetConformer().GetPositions()
    table = {"charge": default_parameters().ir["charge"]}
    got = dipole_derivatives(x, a, table)
    charge = got[::3, 0]
    assert charge.sum() == pytest.approx(0.0, abs=1e-9)
    np.testing.assert_allclose(got[1::3, 1], charge)


def test_neutral_molecule_has_no_dipole_change_on_translation():
    mol = _molecule("CC(=O)N")
    a = assign(mol, default_parameters())
    d = dipole_derivatives(mol.GetConformer().GetPositions(), a, default_parameters().ir)
    np.testing.assert_allclose(d.reshape(-1, 3, 3).sum(axis=0), 0.0, atol=1e-8)


def test_fit_recovers_the_generating_fluxes():
    molecules = [_molecule(s) for s in ("CO", "CCO", "COC", "CC=O", "OCCO", "CCCO")]
    params = fitmod.provisional(skeleton(), molecules)
    rng = np.random.default_rng(1)
    records, truth = [], []
    for n, mol in enumerate(molecules):
        a = assign(mol, params, allow_missing=True)
        x = mol.GetConformer().GetPositions()
        _fixed, basis = terms(x, a)
        if not truth:
            truth = {}
        for name in basis:
            truth.setdefault(name, rng.uniform(-0.3, 0.3))
        d = sum(truth[name] * m for name, m in basis.items())
        records.append(({"id": f"tr_{n}", "coords": x.tolist(), "dipdr": (d * 4.80321).tolist()}, mol))
    tables, used = fit_ir(records, params, dict.fromkeys(("charge", "bond_flux", "adjacent_flux", "angle_flux"), 1e-4))
    assert used == len(molecules)
    for rec, mol in records:
        a = assign(mol, params, allow_missing=True)
        got = dipole_derivatives(np.array(rec["coords"]), a, tables)
        np.testing.assert_allclose(got, rec["dipdr"], atol=0.05)


def test_intensity_of_a_diatomic_is_the_squared_charge_derivative():
    hess = np.zeros((6, 6))
    hess[np.ix_([0, 3], [0, 3])] = [[500.0, -500.0], [-500.0, 500.0]]
    dmu = np.zeros((6, 3))
    dmu[0, 0], dmu[3, 0] = 2.0, -2.0
    got = intensities(hess, np.array([2.0, 2.0]), dmu)
    assert got[-1] == pytest.approx(42.2561 * 4.0)  # reduced mass 1
    assert np.allclose(got[:-1], 0.0)


def test_spectrum_places_the_scaled_peak():
    pytest.importorskip("PySide6")
    from pmeff26_plugin.spectrum_dialog import broaden

    grid = np.arange(400.0, 4001.0)
    y = broaden([1000.0, -50.0], [10.0, 99.0], grid, scale=0.96, width=10.0)
    assert grid[y.argmax()] == 960.0 and y.max() == pytest.approx(10.0)


def test_line_spectrum_is_on_by_default_and_peaks_point_down():
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication, QCheckBox

    from pmeff26_plugin.spectrum_dialog import SpectrumPlot, show_spectrum

    app = QApplication.instance() or QApplication([])
    dialog = show_spectrum([1000.0, 5000.0], [100.0, 1.0])
    plot = dialog.findChild(SpectrumPlot)
    box = dialog.findChild(QCheckBox)
    assert box.isChecked() and plot.show_lines
    assert plot.lines() == [(960.0, 100.0)]
    box.setChecked(False)
    assert not plot.show_lines
    plot.resize(700, 400)
    image = plot.grab().toImage()
    column = int(round((12 + (4000 - 960) / 3600 * (plot.width() - 24)) * image.devicePixelRatio()))
    dark = [row for row in range(image.height() // 2, int(image.height() * 0.9))
            if image.pixelColor(column, row).blue() > image.pixelColor(column, row).red() + 40]
    assert dark, "the peak should reach into the lower half"
    dialog.close()
    app.processEvents()
