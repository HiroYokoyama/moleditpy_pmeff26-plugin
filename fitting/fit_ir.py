"""Fit the charge-flux model of :mod:`pmeff26_plugin.ir` to DFT dipole derivatives."""

from __future__ import annotations

from collections import defaultdict

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from pmeff26_plugin.assign import assign
from pmeff26_plugin.ir import DEBYE_PER_EA, TABLES, terms
from pmeff26_plugin.parameters import ParameterError, ParameterSet

# Pull towards zero: fluxes the data do not determine stay out of the way.
RIDGE = {"charge": 0.1, "bond_flux": 0.3, "adjacent_flux": 0.3, "angle_flux": 0.3}


def formal_charges(mol) -> list:
    return [a.GetFormalCharge() for a in mol.GetAtoms()]


def fit_ir(train: list, params: ParameterSet, ridge: dict = RIDGE):
    """Return (tables, number of molecules) from (record, molecule) pairs.

    A record contributes if it carries ``dipdr``, the (3N, 3) DFT dipole
    derivatives in D/A.
    """
    columns: dict = {}
    rows, cols, vals, rhs = [], [], [], []
    offset = used = 0
    for rec, mol in train:
        target = rec.get("dipdr")
        if target is None:
            continue
        try:
            a = assign(mol, params)
        except ParameterError:
            continue
        fixed, basis = terms(np.array(rec["coords"]), a, formal_charges(mol))
        target = np.array(target, dtype=float)
        rhs.append(target.ravel() / DEBYE_PER_EA - fixed.ravel())
        for name, matrix in basis.items():
            flat = matrix.ravel()
            nz = np.nonzero(flat)[0]
            rows.extend(offset + nz)
            cols.extend([columns.setdefault(name, len(columns))] * len(nz))
            vals.extend(flat[nz])
        offset += target.size
        used += 1
    if not used:
        return {}, 0
    a_mat = sparse.csr_matrix((vals, (rows, cols)), shape=(offset, len(columns)))
    penalty = sparse.diags([ridge[name[0]] ** 2 for name in columns])
    sol = spsolve((a_mat.T @ a_mat + penalty).tocsc(), a_mat.T @ np.concatenate(rhs))
    tables: dict = defaultdict(dict)
    for (table, key), col in columns.items():
        tables[table][key] = round(float(sol[col]), 5)
    return {name: dict(sorted(tables[name].items())) for name in TABLES}, used
