"""Approximate infrared intensities from bond charges and charge fluxes.

The intensity of a normal mode is the square of the dipole derivative along
it. Fixed point charges describe that derivative poorly, so this module has
its own small model, fitted to the DFT dipole derivatives: every bond carries
a charge transfer that changes when bonds around it stretch or angles bend.

    mu = sum_bonds t_b (x_first - x_second)  + (formal charges)
    t_b = charge_b + flux of its own length
        + flux of adjacent bond lengths + flux of adjacent angles

Only the derivative of ``mu`` is needed, and it is linear in the parameters.
Nothing here enters the energy: structures and frequencies do not change.
"""

from __future__ import annotations

import numpy as np

DEBYE_PER_EA = 4.80321
KM_PER_MOL = 42.2561  # per D^2 / (amu A^2)
TABLES = ("charge", "bond_flux", "adjacent_flux", "angle_flux")


def terms(x: np.ndarray, assignment, formal=None):
    """Return (fixed part, {(table, key): matrix}) of d mu / d x, in e.

    The matrices have shape (3N, 3): coordinate by dipole component.
    """
    x = np.asarray(x, dtype=float)
    n = len(x)
    types, system = assignment.types, assignment.system
    basis: dict = {}

    def entry(table, key):
        name = (table, key)
        if name not in basis:
            basis[name] = np.zeros((3 * n, 3))
        return basis[name]

    def moving(matrix, f, s):  # d(x_f - x_s)/dx
        matrix[3 * f : 3 * f + 3] += np.eye(3)
        matrix[3 * s : 3 * s + 3] -= np.eye(3)

    def changing(matrix, gradient, u):  # u (dg/dx)
        for atom, g in gradient:
            matrix[3 * atom : 3 * atom + 3] += np.outer(g, u)

    def stretch(i, j):
        d = x[i] - x[j]
        d = d / np.linalg.norm(d)
        return ((i, d), (j, -d))

    keys = {}
    for (i, j), key in zip(system.bond_idx, assignment.bond_keys):
        keys[(i, j)] = keys[(j, i)] = key
        if types[i] == types[j]:
            continue  # the two ends are equivalent: no direction to transfer in
        f, s = (i, j) if types[i] < types[j] else (j, i)
        moving(entry("charge", key), f, s)
        changing(entry("bond_flux", key), stretch(i, j), x[f] - x[s])

    for i, j, k in system.angle_idx:
        u, v = x[i] - x[j], x[k] - x[j]
        ru, rv = np.linalg.norm(u), np.linalg.norm(v)
        cos_t = np.clip(u @ v / (ru * rv), -1.0, 1.0)
        sin_t = np.sqrt(1.0 - cos_t * cos_t)
        bend = None
        if sin_t > 0.05:  # near 180 degrees the angle has no unique gradient
            gi = -(v / (ru * rv) - cos_t * u / ru**2) / sin_t
            gk = -(u / (ru * rv) - cos_t * v / rv**2) / sin_t
            bend = ((i, gi), (k, gk), (j, -(gi + gk)))
        # Transfer from the centre j to one end, driven by the other side.
        for end, other in ((i, k), (k, i)):
            key = f"{types[end]}|{types[j]}|{types[other]}"
            changing(entry("adjacent_flux", key), stretch(j, other), x[end] - x[j])
            if bend is not None:
                changing(entry("angle_flux", key), bend, x[end] - x[j])

    fixed = np.zeros((3 * n, 3))
    if formal is not None:
        for atom, q in enumerate(formal):
            fixed[3 * atom : 3 * atom + 3] += q * np.eye(3)
    return fixed, basis


def dipole_derivatives(x: np.ndarray, assignment, table: dict, formal=None) -> np.ndarray:
    """(3N, 3) d mu / d x in D/A for the parameter tables of the "ir" block."""
    total, basis = terms(x, assignment, formal)
    for (name, key), matrix in basis.items():
        value = table.get(name, {}).get(key)
        if value:
            total += value * matrix
    return total * DEBYE_PER_EA


def intensities(hess: np.ndarray, masses: np.ndarray, dmu: np.ndarray) -> np.ndarray:
    """IR intensities (km/mol) of all 3N modes, in ascending frequency order."""
    w = np.repeat(1.0 / np.sqrt(np.asarray(masses, dtype=float)), 3)
    _, vec = np.linalg.eigh(hess * np.outer(w, w))
    along = vec.T @ (dmu * w[:, None])
    return KM_PER_MOL * np.einsum("ij,ij->i", along, along)
