"""Headless conformational search using RDKit ETKDGv3 and PMEFF26."""

from __future__ import annotations

import copy
import math
from typing import Any, Callable, List, Optional, Sequence, Tuple

import numpy as np

from .core import OptimizationCancelled, optimize
from .forcefield import parameterize
from .parameters import ParameterSet

EMBED_BATCH = 5
ENERGY_THRESHOLD = 1e-4  # kcal/mol for deduplicating conformers


def filter_conformers(
    results: Sequence[Tuple[Any, ...]],
    threshold: float = ENERGY_THRESHOLD,
) -> List[Tuple[Any, ...]]:
    """Return conformer entries with near-duplicate energies removed."""
    filtered: List[Tuple[Any, ...]] = []
    for entry in results:
        if all(abs(entry[0] - existing[0]) >= threshold for existing in filtered):
            filtered.append(entry)
    return filtered


def search_conformers(
    mol: Any,
    num_confs: int = 30,
    max_iter: int = 2000,
    f_tol: float = 1e-3,
    params: Optional[ParameterSet] = None,
    progress_callback: Optional[Callable[[int, int, str], None]] = None,
    cancel_callback: Optional[Callable[[], bool]] = None,
) -> Tuple[Any, List[Tuple[Any, ...]], bool]:
    """Generate and optimize conformers of *mol* with PMEFF26.

    Returns ``(mol_with_confs, results, was_stopped)``, where each entry in
    *results* is ``(energy, cid)`` for converged conformers and
    ``(energy, cid, True)`` for unconverged ones (sorted last).
    Raises :class:`~pmeff26_plugin.parameters.ParameterError` immediately if
    the molecule is outside the fitted parameter set, or :class:`ValueError`
    for multi-fragment molecules or failed embedding.
    """
    from rdkit import Chem  # pylint: disable=import-outside-toplevel
    from rdkit.Chem import AllChem  # pylint: disable=import-outside-toplevel
    from rdkit.Geometry import Point3D  # pylint: disable=import-outside-toplevel,no-name-in-module

    if len(Chem.GetMolFrags(mol)) > 1:  # pylint: disable=no-member
        raise ValueError(
            "The molecule consists of separate fragments (a salt, complex or "
            "dimer). Run the search on one fragment at a time."
        )

    mol_calc = copy.deepcopy(mol)
    # Parameterize once upfront so unsupported molecules fail immediately.
    system = parameterize(mol_calc, params).system

    # Re-perceive stereochemistry from the current 3D geometry before ETKDG
    # embedding so chiral centres keep their displayed configuration.
    try:
        Chem.AssignStereochemistryFrom3D(mol_calc)  # pylint: disable=no-member
    except (ValueError, RuntimeError):
        pass

    embed_params = AllChem.ETKDGv3()  # pylint: disable=no-member
    embed_params.useSmallRingTorsions = True
    embed_params.clearConfs = False

    def _stopped() -> bool:
        return bool(cancel_callback and cancel_callback())

    def _report(done: int, total: int, message: str) -> None:
        if progress_callback is not None:
            progress_callback(done, total, message)

    cids: List[int] = []
    while len(cids) < num_confs and not _stopped():
        batch = min(EMBED_BATCH, num_confs - len(cids))
        new_cids = list(
            AllChem.EmbedMultipleConfs(mol_calc, numConfs=batch, params=embed_params)  # pylint: disable=no-member
        )
        if not new_cids:
            break
        cids.extend(new_cids)
        _report(0, num_confs, f"Embedding {len(cids)}/{num_confs}...")

    if not cids:
        if _stopped():
            return mol_calc, [], True
        raise ValueError("Failed to generate conformers.")

    converged_list: List[Tuple[Any, ...]] = []
    unconverged_list: List[Tuple[Any, ...]] = []
    total = len(cids)

    for idx, cid in enumerate(cids):
        if _stopped():
            break
        conf = mol_calc.GetConformer(cid)
        coords = np.array(conf.GetPositions(), dtype=float)
        try:
            new_coords, result = optimize(
                coords,
                system,
                max_iter=max_iter,
                f_tol=f_tol,
                cancel_callback=cancel_callback,
            )
        except OptimizationCancelled:
            break
        if np.all(np.isfinite(new_coords)) and math.isfinite(result.energy):
            for atom_i, (x, y, z) in enumerate(new_coords):
                conf.SetAtomPosition(atom_i, Point3D(float(x), float(y), float(z)))
            if result.converged:
                converged_list.append((float(result.energy), cid))
            else:
                unconverged_list.append((float(result.energy), cid, True))
        _report(idx + 1, total, f"Optimizing {idx + 1}/{total} (PMEFF26)...")

    converged_list.sort(key=lambda item: item[0])
    unconverged_list.sort(key=lambda item: item[0])
    return mol_calc, converged_list + unconverged_list, _stopped()
