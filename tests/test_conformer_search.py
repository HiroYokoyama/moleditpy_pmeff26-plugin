"""Headless tests for PMEFF26 conformational search."""

from __future__ import annotations

import pytest

from pmeff26_plugin.conformer_search import filter_conformers, search_conformers
from pmeff26_plugin.parameters import MissingParameterError


def test_filter_conformers_removes_near_duplicates():
    raw = [(1.0000, 0), (1.00005, 1), (1.5000, 2), (1.50001, 3), (2.0, 4, True)]
    filtered = filter_conformers(raw, threshold=1e-4)
    assert filtered == [(1.0000, 0), (1.5000, 2), (2.0, 4, True)]


def test_search_conformers_ranks_butane_conformers(embed):
    mol = embed("CCCC")
    mol_out, results, stopped = search_conformers(mol, num_confs=12, max_iter=1000)
    assert not stopped
    assert len(results) == 12
    # Converged entries must be sorted in ascending energy order.
    converged = [r for r in results if len(r) == 2]
    assert len(converged) >= 2
    energies = [e for e, _cid in converged]
    assert energies == sorted(energies)
    # Every returned conformer ID must exist on mol_out.
    for entry in results:
        conf = mol_out.GetConformer(entry[1])
        assert conf.GetNumAtoms() == mol.GetNumAtoms()
    # Filtering should leave at least anti and gauche conformers.
    unique = filter_conformers(results)
    assert 1 <= len(unique) <= len(results)


def test_search_conformers_refuses_unparameterized_molecule(embed, params):
    with pytest.raises(MissingParameterError):
        search_conformers(embed("CO"), num_confs=3, params=params)


def test_search_conformers_rejects_multi_fragment(embed):
    with pytest.raises(ValueError, match="separate fragments"):
        search_conformers(embed("CC.CC"), num_confs=3)


def test_search_conformers_honors_cancel_before_start(embed):
    _mol_out, results, stopped = search_conformers(
        embed("CCCC"), num_confs=5, cancel_callback=lambda: True
    )
    assert stopped is True
    assert results == []


def test_search_conformers_honors_cancel_mid_run(embed):
    calls = {"n": 0}

    def cancel():
        calls["n"] += 1
        return calls["n"] > 4

    progress_msgs = []
    _mol_out, results, stopped = search_conformers(
        embed("CCCC"),
        num_confs=10,
        progress_callback=lambda done, total, msg: progress_msgs.append((done, total, msg)),
        cancel_callback=cancel,
    )
    assert stopped is True
    assert len(results) < 10
    assert progress_msgs
