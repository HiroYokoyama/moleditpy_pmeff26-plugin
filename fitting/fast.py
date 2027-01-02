"""Speed helpers of the fit: batched numerical Hessians and a process pool.

The Hessians are the same central differences as ``core.hessian``. All
displaced geometries are evaluated in one vectorized call, as one big system
of disjoint copies of the molecule, instead of one Python call each.
"""

from __future__ import annotations

import multiprocessing
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from pmeff26_plugin.core import PI_TWIST_EPS, System, _dihedral, energy_and_gradient

DELTA = 1e-4
MAX_TERMS = 200_000  # terms evaluated in one call; keeps the arrays in cache/memory
_INDEX = ("bond_idx", "angle_idx", "sb_idx", "tors_idx", "pair_idx")
_VALUES = (
    "bond_r0", "bond_k", "angle_t0", "angle_k", "angle_n", "sb_k", "sb_r0", "sb_t0",
    "tors_v", "tors_n", "tors_gamma", "tors_improper", "pair_rmin", "pair_eps", "pair_qq",
)


# --- process pool -----------------------------------------------------------

_pool = None


def workers() -> int:
    """Number of worker processes (``PMEFF26_WORKERS`` overrides the default)."""
    return int(os.environ.get("PMEFF26_WORKERS", "0")) or max((os.cpu_count() or 2) - 1, 1)


def pmap(func, tasks: list, minimum: int = 32) -> list:
    """``[func(*t) for t in tasks]`` on all cores, in order; serial if short."""
    global _pool
    if len(tasks) < minimum or workers() == 1:
        return [func(*t) for t in tasks]
    if _pool is None:
        # The workers inherit this: one BLAS thread each, or they fight for cores.
        for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
            os.environ[name] = "1"
        _pool = ProcessPoolExecutor(workers(), mp_context=multiprocessing.get_context("spawn"))
    # Largest molecules first, so that no long task is left for the end.
    futures = {}
    for k in sorted(range(len(tasks)), key=lambda k: -_size(tasks[k])):
        futures[k] = _pool.submit(func, *tasks[k])
    return [futures[k].result() for k in range(len(tasks))]


def _size(task) -> int:
    return max((t.size for t in task if isinstance(t, np.ndarray)), default=0)


# --- batched Hessians -------------------------------------------------------


def displaced(x: np.ndarray, atoms, delta: float = DELTA) -> np.ndarray:
    """(2, 3 * len(atoms), N, 3): +delta and -delta copies of *x*."""
    atoms = np.asarray(atoms, int)
    m = 3 * len(atoms)
    out = np.broadcast_to(x, (2, m) + x.shape).copy()
    row = np.arange(m)
    out[0, row, np.repeat(atoms, 3), row % 3] += delta
    out[1, row, np.repeat(atoms, 3), row % 3] -= delta
    return out


def _copies(system: System, count: int, n: int) -> System:
    """*count* disjoint copies of the non-pi terms of a molecule of *n* atoms."""
    arrays = {}
    for name in _INDEX:
        idx = getattr(system, name)
        if len(idx):
            shift = np.repeat(np.arange(count) * n, len(idx))[:, None]
            arrays[name] = np.tile(idx, (count, 1)) + shift
    for name in _VALUES:
        v = getattr(system, name)
        if len(v):
            arrays[name] = np.tile(v, (count,) + (1,) * (v.ndim - 1))
    return System(masses=np.tile(system.masses, count), **arrays)


def _gradients(xs: np.ndarray, system: System) -> np.ndarray:
    """Gradients of the non-pi terms for the geometries *xs* (B, N, 3)."""
    n = xs.shape[1]
    terms = sum(len(getattr(system, name)) for name in _INDEX)
    if not terms:
        return np.zeros_like(xs)
    step = max(MAX_TERMS // terms, 1)
    out = np.empty_like(xs)
    big = None
    for start in range(0, len(xs), step):
        part = xs[start : start + step]
        if big is None or big.num_atoms != len(part) * n:
            big = _copies(system, len(part), n)
        out[start : start + step] = energy_and_gradient(part.reshape(-1, 3), big)[1].reshape(part.shape)
    return out


def assemble(grads: np.ndarray, atoms, n3: int, delta: float = DELTA) -> np.ndarray:
    """Symmetric Hessian from the gradients at the ``displaced`` geometries."""
    atoms = np.asarray(atoms, int)
    g = grads.reshape(2, 3 * len(atoms), n3)
    hess = np.zeros((n3, n3))
    hess[(3 * atoms[:, None] + np.arange(3)).ravel()] = (g[0] - g[1]) / (2.0 * delta)
    return 0.5 * (hess + hess.T)


def grad_hess(x: np.ndarray, system: System):
    """Gradient (flat) and Hessian; only atoms that occur in a term are moved."""
    g = energy_and_gradient(x, system)[1].ravel()
    used = [getattr(system, name).ravel() for name in _INDEX]
    if len(system.pi_atoms):
        used += [system.pi_atoms, system.pi_path_idx.ravel()]
    atoms = np.unique(np.concatenate(used)).astype(int)
    if not len(atoms):
        return g, np.zeros((x.size, x.size))
    xs = displaced(x, atoms).reshape((-1,) + x.shape)
    grads = _gradients(xs, system)
    if len(system.pi_atoms):
        grads += PiGeometry(xs, system).gradients(
            system.pi_alpha, system.pi_beta, system.pi_delta, system.pi_rref)
    return g, assemble(grads, atoms, x.size)


class PiGeometry:
    """The parameter-independent part of the pi gradient for many geometries.

    Same expressions as ``core._pi_term``; the distances and dihedral
    derivatives are kept, so trial parameters cost only the diagonalization.
    """

    def __init__(self, xs: np.ndarray, system: System):
        self.shape = xs.shape
        count, n = xs.shape[:2]
        self.bond = system.pi_bond
        self.n_occ = int(round(system.pi_occ.sum())) // 2
        nb = len(self.bond)
        self.a, self.b = system.pi_atoms[self.bond[:, 0]], system.pi_atoms[self.bond[:, 1]]
        d = xs[:, self.a] - xs[:, self.b]
        self.r = np.linalg.norm(d, axis=2)
        self.unit = d / np.maximum(self.r, 1e-10)[..., None]
        norm = np.sqrt(1.0 + PI_TWIST_EPS**2)
        c2 = np.ones((count, nb))
        # dc2[g, b, atom, xyz]: derivative of the mean cos^2 of bond b
        self.dc2 = None
        paths = system.pi_path_idx
        if len(paths):
            m = len(paths)
            shift = np.repeat(np.arange(count) * n, m)[:, None]
            phi, di, dj, dk, dl, ok = _dihedral(xs.reshape(-1, 3), np.tile(paths, (count, 1)) + shift)
            number = np.bincount(system.pi_path_bond, minlength=nb).astype(float)
            slot = np.repeat(np.arange(count) * nb, m) + np.tile(system.pi_path_bond, count)
            total = np.bincount(slot, weights=np.cos(phi) ** 2, minlength=count * nb).reshape(count, nb)
            c2 = np.where(number > 0, total / np.maximum(number, 1.0), 1.0)
            coef = np.where(ok, -np.sin(2.0 * phi), 0.0) / np.tile(number[system.pi_path_bond], count)
            dc2 = np.zeros((count * nb * n, 3))
            for col, dphi in enumerate((di, dj, dk, dl)):
                np.add.at(dc2, slot * n + np.tile(paths[:, col], count), coef[:, None] * dphi)
            self.dc2 = dc2.reshape(count, nb, n * 3)
        root = np.sqrt(c2 + PI_TWIST_EPS**2)
        self.twist = root / norm
        self.dtwist = 1.0 / (2.0 * root * norm)

    def gradients(self, alpha, beta, delta, rref) -> np.ndarray:
        """(B, N, 3) pi gradients for one set of per-atom / per-bond parameters."""
        count = self.shape[0]
        i, j = self.bond[:, 0], self.bond[:, 1]
        th = np.tanh(delta * (self.r - rref))
        radial = beta * (1.0 - th)
        size = len(alpha)
        ham = np.zeros((count, size, size))
        ham[:, np.arange(size), np.arange(size)] = alpha
        ham[:, i, j] = ham[:, j, i] = -radial * self.twist
        occ = np.linalg.eigh(ham)[1][:, :, : self.n_occ]
        w = 4.0 * np.einsum("gbk,gbk->gb", occ[:, i], occ[:, j])
        pull = (w * beta * delta * (1.0 - th * th) * self.twist)[..., None] * self.unit
        out = np.zeros(self.shape)
        for k in range(len(self.bond)):
            out[:, self.a[k]] += pull[:, k]
            out[:, self.b[k]] -= pull[:, k]
        if self.dc2 is not None:
            out += np.einsum("gb,gbc->gc", -w * radial * self.dtwist, self.dc2).reshape(self.shape)
        return out
