#!/usr/bin/env python3
"""Compare PMEFF26 with MMFF94 and UFF against the DFT reference data.

    python -m fitting.compare       # writes reference/compare_report.md

Every force field optimizes each validation molecule from its DFT geometry;
bond lengths, angles and harmonic frequencies are compared with DFT. Only the
molecules all three force fields can describe enter the table, so the numbers
refer to the same set. MMFF94 and UFF come from RDKit.

The torsion scans give relative energies at the fixed DFT geometries. PMEFF26
was fitted to these scans, MMFF94 and UFF were not: that table is no test of
PMEFF26, only a check of the fit.
"""

from __future__ import annotations

import json
import sys

import numpy as np

from pmeff26_plugin.assign import assign
from pmeff26_plugin.core import energy_and_gradient, frequencies_from_hessian, optimize
from pmeff26_plugin.parameters import ParameterError, ParameterSet

from . import level
from .fast import DELTA, grad_hess, pmap
from .fit import HARTREE_KCAL, _angle, mol_of

METHODS = ("PMEFF26", "MMFF94", "UFF")
REGIONS = ((0, 500), (500, 1000), (1000, 1500), (1500, 2000), (2000, 5000))  # cm-1
LARGE = 500.0  # cm-1: a molecule beyond this has lost its structure


def rdkit_field(mol, method: str):
    """(force field, its molecule) for a copy of *mol*, or None without parameters.

    The force field works on the conformer of that molecule, so the caller
    has to keep both.
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.Mol(mol)  # MMFF changes the aromaticity flags
    if method == "UFF":
        if not AllChem.UFFHasAllMoleculeParams(mol):
            return None
        return AllChem.UFFGetMoleculeForceField(mol, ignoreInterfragInteractions=False), mol
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94")
    if props is None:
        return None
    return AllChem.MMFFGetMoleculeForceField(mol, props, ignoreInterfragInteractions=False), mol


def rdkit_gradient(field, flat) -> np.ndarray:
    """Gradient at *flat*. ``CalcGrad`` alone reuses the interatomic distances
    of the previous call; ``CalcEnergy`` brings them up to date."""
    field.CalcEnergy(flat.tolist())
    return np.array(field.CalcGrad(flat.tolist()))


def minimum(mol, method: str, system, x0):
    """(converged, optimized coordinates, Hessian)."""
    if method == "PMEFF26":
        x, result = optimize(x0, system, max_iter=5000, f_tol=1e-3)
        return result.converged, x, grad_hess(x, system)[1]
    field, _owner = rdkit_field(mol, method)
    field.Initialize()
    status = 1
    for _ in range(20):
        status = field.Minimize(maxIts=2000, forceTol=1e-6, energyTol=1e-12)
        if status == 0:
            break
    flat = np.array(field.Positions(), float).ravel()
    hess = np.empty((flat.size, flat.size))
    for c in range(flat.size):
        y = flat.copy()
        y[c] += DELTA
        plus = rdkit_gradient(field, y)
        y[c] -= 2.0 * DELTA
        hess[c] = (plus - rdkit_gradient(field, y)) / (2.0 * DELTA)
    hess = 0.5 * (hess + hess.T)
    return status == 0, flat.reshape(-1, 3), hess


def errors(x0, mol, system, h_dft):
    """method -> (converged, bond errors, angle errors, frequency errors)."""
    out = {}
    n_vib = max(x0.size - 6, 0)
    f_dft = np.sort(frequencies_from_hessian(h_dft, system.masses))[-n_vib:] if n_vib else None
    for method in METHODS:
        converged, x, hess = minimum(mol, method, system, x0)
        bond = [np.linalg.norm(x[i] - x[j]) - np.linalg.norm(x0[i] - x0[j]) for i, j in system.bond_idx]
        angle = [_angle(x, *t) - _angle(x0, *t) for t in system.angle_idx]
        freq = np.sort(frequencies_from_hessian(hess, system.masses))[-n_vib:] - f_dft if n_vib else []
        out[method] = (bool(converged), np.array(bond), np.array(angle), np.array(freq))
    return out


def scan_rmse(rec, params):
    """method -> RMSE (kcal/mol) of the relative energies of one torsion scan."""
    mol = mol_of({**rec, "coords": rec["points"][0]["coords"]})
    try:
        system = assign(mol, params).system
    except ParameterError:
        return None
    fields = {m: rdkit_field(mol, m) for m in METHODS[1:]}
    if None in fields.values():
        return None
    for field, _owner in fields.values():
        field.Initialize()
    xs = [np.array(p["coords"]) for p in rec["points"]]
    dft = np.array([p["energy"] for p in rec["points"]]) * HARTREE_KCAL
    energies = {"PMEFF26": [energy_and_gradient(x, system)[0] for x in xs]}
    for m, (field, _owner) in fields.items():
        energies[m] = [field.CalcEnergy(x.ravel().tolist()) for x in xs]
    out = {}
    for m, e in energies.items():
        d = np.array(e) - dft
        out[m] = float(np.sqrt(np.mean((d - d.mean()) ** 2)))
    return out


def rms(values) -> float:
    return float(np.sqrt(np.mean(np.square(values))))


def report(records, hessians, params) -> str:
    tasks, kept, skipped = [], [], []
    for rec in records:
        if not rec["usable"] or rec["kind"] != "validate" or rec["id"] not in hessians:
            continue
        mol = mol_of(rec)
        lacking = [m for m in METHODS[1:] if rdkit_field(mol, m) is None]
        system = None
        try:
            system = assign(mol, params).system
        except ParameterError:
            lacking.insert(0, "PMEFF26")
        if lacking:
            skipped.append((rec, lacking))
        else:
            tasks.append((np.array(rec["coords"]), mol, system, hessians[rec["id"]]))
            kept.append(rec)
    results = pmap(errors, tasks)
    total = len(kept) + len(skipped)
    lines = [
        "# PMEFF26 compared with MMFF94 and UFF", "",
        f"Reference: {level.NAME or 'wB97X-D'}/def2-TZVP. Parameter file version {params.data['version']}.", "",
        "## Validation molecules (not used in the PMEFF26 fit)", "",
        f"{len(kept)} of {total} molecules, those that all three force fields can describe. Root mean "
        "square errors over all bonds, angles and frequencies; in brackets the median of the values per molecule.", "",
        "| force field | bond length (A) | angle (deg) | frequency (cm-1) | not converged | molecules off by > 500 cm-1 |",
        "|---|---|---|---|---|---|",
    ]
    for m in METHODS:
        cells = []
        for part, digits in ((1, 4), (2, 2), (3, 0)):
            per = [r[m][part] for r in results if len(r[m][part])]
            cells.append(f"{rms(np.concatenate(per)):.{digits}f} ({np.median([rms(v) for v in per]):.{digits}f})")
        failed = sum(not r[m][0] for r in results)
        large = sum(len(r[m][3]) > 0 and rms(r[m][3]) > LARGE for r in results)
        lines.append(f"| {m} | {' | '.join(cells)} | {failed} | {large} |")
    best = {m: 0 for m in METHODS}
    for r in results:
        best[min(METHODS, key=lambda m, r=r: rms(r[m][3]))] += 1
    lines += ["", "Molecules for which each force field has the smallest frequency error: "
              + ", ".join(f"{m} {n}" for m, n in best.items()) + "."]
    f_dft = np.concatenate([
        np.sort(frequencies_from_hessian(h, system.masses))[-(x.size - 6):]
        for x, _mol, system, h in tasks if x.size > 6
    ])
    lines += ["", "Frequency error by region: root mean square (mean signed), cm-1.", "",
              "| DFT frequency | modes | " + " | ".join(METHODS) + " |", "|---|---|" + "---|" * len(METHODS)]
    for low, high in REGIONS:
        sel = (f_dft >= low) & (f_dft < high)
        if sel.any():
            cells = [np.concatenate([r[m][3] for r in results])[sel] for m in METHODS]
            lines.append(f"| {low}-{high} | {sel.sum()} | "
                         + " | ".join(f"{rms(v):.0f} ({v.mean():+.0f})" for v in cells) + " |")
    lines += ["", "The reference is unscaled harmonic DFT. MMFF94 and UFF were made to reproduce observed "
              "frequencies, which lie several percent lower for X-H stretches; much of their deviation "
              "above 2000 cm-1 is this difference and not an error of theirs."]
    lack = {m: sum(m in names for _r, names in skipped) for m in METHODS}
    lines += ["", f"Without parameters (of {total}): " + ", ".join(f"{m} {n}" for m, n in lack.items()) + "."]

    scans = [(r["id"], r["smiles"], s) for r in records if r["usable"] and r["kind"] == "scan"
             for s in [scan_rmse(r, params)] if s]
    if scans:
        lines += ["", "## Torsion scans (PMEFF26 was fitted to these; not a test of it)", "",
                  f"Relative energies at fixed DFT geometries, {len(scans)} scans, error per scan in kcal/mol.", "",
                  "| force field | median | largest |", "|---|---|---|"]
        for m in METHODS:
            v = [s[m] for _i, _s, s in scans]
            lines.append(f"| {m} | {np.median(v):.2f} | {max(v):.2f} |")
    lines += ["", "## Frequency error per molecule (cm-1)", "",
              "| id | SMILES | " + " | ".join(METHODS) + " |", "|---|---|" + "---|" * len(METHODS)]
    for rec, r in zip(kept, results, strict=True):
        lines.append(f"| {rec['id']} | `{rec['smiles']}` | " + " | ".join(f"{rms(r[m][3]):.0f}" for m in METHODS) + " |")
    return "\n".join(lines) + "\n"


def main() -> int:
    records = json.loads((level.REF / "reference_data.json").read_text(encoding="utf-8"))
    with np.load(level.REF / "reference_hessians.npz") as npz:
        hessians = {k: npz[k] for k in npz.files}
    params = ParameterSet(json.loads(level.PARAMETER_FILE.read_text(encoding="utf-8")))
    text = report(records, hessians, params)
    (level.REF / "compare_report.md").write_text(text, encoding="utf-8", newline="\n")
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
