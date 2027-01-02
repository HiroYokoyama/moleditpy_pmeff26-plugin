"""End-to-end check of the fit: recover known parameters from synthetic data.

A ground-truth parameter set plays the role of DFT: molecules are optimized
with it, their Hessians, dipoles and energies become the "reference data",
and the fit must recover the parameters starting from the bare skeleton.
"""

from __future__ import annotations

import copy

import numpy as np
import pytest

pytest.importorskip("scipy")

from fitting import fit as fitmod  # noqa: E402
from fitting.init_parameters import skeleton  # noqa: E402
from pmeff26_plugin.assign import assign  # noqa: E402
from pmeff26_plugin.core import energy_and_gradient, hessian, optimize  # noqa: E402
from pmeff26_plugin.parameters import ParameterSet  # noqa: E402

TRUTH = {
    "bci": {"c3-h": -0.05, "hx-ow": 0.40},
    "bonds": {"c3-c3": [1.53, 620.0], "c3-h": [1.093, 680.0], "hx-ow": [0.96, 1100.0]},
    "angles": {"h|c3|h": [107.8, 70.0], "c3|c3|h": [110.7, 90.0],
               "c3|c3|c3": [112.0, 110.0], "hx|ow|hx": [104.5, 100.0]},
    "torsions": {"*|c3-c3|*": [[3, 2.9, 0.0]]},
}


@pytest.fixture(scope="module")
def synthetic():
    from rdkit import Chem
    from rdkit.Chem import AllChem

    data = skeleton()
    data.update(copy.deepcopy(TRUTH))
    truth = ParameterSet(data)
    records, hessians = [], {}
    for n, smiles in enumerate(["CC", "CCC", "CCCC", "CC(C)C", "CCCCC", "O"]):
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        AllChem.EmbedMolecule(mol, randomSeed=11)
        a = assign(mol, truth)
        x, result = optimize(mol.GetConformer().GetPositions(), a.system, max_iter=8000, f_tol=1e-5)
        assert result.converged
        centred = x - x.mean(axis=0)
        job = f"tr_{n:03d}"
        records.append({
            "id": job, "kind": "validate" if smiles == "CCCCC" else "train",
            "smiles": smiles, "molblock": Chem.MolToMolBlock(mol), "n_atoms": len(x),
            "coords": x.tolist(), "energy": -40.0 * n + result.energy / 627.5095,
            "dipole": (4.80321 * centred.T @ a.charges).tolist(), "lowdin": None,
            "usable": True, "reason": "",
        })
        hessians[job] = hessian(x, a.system)
    return records, hessians


def test_fit_recovers_the_generating_parameters(synthetic):
    records, hessians = synthetic
    data, report = fitmod.fit(records, hessians, skeleton())
    for key, (r0, k) in TRUTH["bonds"].items():
        assert data["bonds"][key][0] == pytest.approx(r0, abs=2e-3), key
        assert data["bonds"][key][1] == pytest.approx(k, rel=0.03), key
    for key, (theta, k) in TRUTH["angles"].items():
        assert data["angles"][key][0] == pytest.approx(theta, abs=0.5), key
        assert data["angles"][key][1] == pytest.approx(k, rel=0.10), key
    three_fold = [t for t in data["torsions"]["*|c3-c3|*"] if t[0] == 3][0]
    assert three_fold[1] == pytest.approx(2.9, rel=0.15) and three_fold[2] == 0.0
    assert data["bci"]["c3-h"] == pytest.approx(-0.05, abs=5e-3)
    assert data["bci"]["hx-ow"] == pytest.approx(0.40, abs=5e-3)
    stats = data["fit_statistics"]
    assert stats["train"]["bond_rmsd"] < 2e-3 and stats["train"]["angle_rmsd"] < 0.3
    # The held-out molecule (pentane) was not fitted and must still be accurate.
    assert stats["validate"]["covered"] == 1
    assert stats["validate"]["bond_rmsd"] < 3e-3
    assert "validation" in report


def test_fitted_file_refuses_what_the_data_did_not_cover(synthetic):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from pmeff26_plugin.parameters import MissingParameterError

    records, hessians = synthetic
    data, _ = fitmod.fit(records, hessians, skeleton())
    mol = Chem.AddHs(Chem.MolFromSmiles("CO"))
    AllChem.EmbedMolecule(mol, randomSeed=1)
    with pytest.raises(MissingParameterError):
        assign(mol, ParameterSet(data))
    assert energy_and_gradient  # imported for parity with the engine tests


def test_vdw_fit_recovers_lennard_jones_from_dimer_curves():
    """Dimer curves generated with known LJ values must be recovered from UFF starts."""
    from rdkit import Chem

    from fitting import dimers

    true = {"C": [2.05, 0.070], "H": [1.30, 0.020]}
    truth = skeleton()
    for t, info in ((e["type"], e) for e in truth["atom_types"]):
        if info["element"] in true and t != "hx":
            truth["vdw"][t] = true[info["element"]]
    truth_params = ParameterSet(truth)
    from fitting.make_pack import build_mol

    records = []
    for n, (sa, sb) in enumerate((("C", "C"), ("CC", "C"), ("CC", "CC")), 1):
        ma, mb = build_mol(sa), build_mol(sb)
        points, combo = [], None
        for _o, d, xa, xb in dimers.dimer_geometries(ma, mb, n):
            combo = dimers.combined_mol(ma, mb, xa, xb)
            a = assign(combo, truth_params, allow_missing=True)
            x = combo.GetConformer().GetPositions()
            sys_ab = a.system
            inter = (sys_ab.pair_idx[:, 0] < ma.GetNumAtoms()) & (
                sys_ab.pair_idx[:, 1] >= ma.GetNumAtoms()
            )
            r = np.linalg.norm(x[sys_ab.pair_idx[inter, 0]] - x[sys_ab.pair_idx[inter, 1]], axis=1)
            s6 = (sys_ab.pair_rmin[inter] / r) ** 6
            e_int = float(np.sum(sys_ab.pair_eps[inter] * (s6 * s6 - 2 * s6)))
            points.append({"scale": dimers.SCALES[d], "coords": x.tolist(), "e_int": e_int})
        records.append({"id": f"dm_{n:03d}", "kind": "dimer", "smiles": f"{sa}.{sb}",
                        "molblock": Chem.MolToMolBlock(combo), "n_a": ma.GetNumAtoms(),
                        "points": points, "usable": True, "reason": ""})
    data = skeleton()
    stats = fitmod.fit_vdw(records, data)
    assert stats["after"] < 0.02 < stats["before"]
    assert data["vdw"]["c3"][0] == pytest.approx(2.05, abs=0.05)
    assert data["vdw"]["h"][0] == pytest.approx(1.30, abs=0.05)
    assert data["vdw"]["o"] == skeleton()["vdw"]["o"]  # no data: UFF value kept



def test_bounded_solver_matches_scipy():
    from scipy import sparse
    from scipy.optimize import lsq_linear

    rng = np.random.default_rng(3)
    a = rng.normal(size=(60, 20)) * np.logspace(-2, 2, 20)
    b = rng.normal(size=60)
    lower = np.where(np.arange(20) % 2, 0.0, -np.inf)
    ours = fitmod.solve_bonded(sparse.csr_matrix(a), b, lower)
    exact = lsq_linear(a, b, bounds=(lower, np.inf), method="bvls", tol=1e-14).x
    assert np.any(ours == 0.0)  # the bounds are active
    np.testing.assert_allclose(a @ ours, a @ exact, atol=1e-6)


def test_methyl_scan_leaves_the_invisible_barriers_small():
    """The nine paths of ethane cancel for n = 1 and 2; noise must not set them."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem import rdMolTransforms as transforms

    data = skeleton()
    data.update(copy.deepcopy(TRUTH))
    mol = Chem.AddHs(Chem.MolFromSmiles("CC"))
    AllChem.EmbedMolecule(mol, randomSeed=5)
    AllChem.UFFOptimizeMolecule(mol)
    truth = assign(mol, ParameterSet(data)).system
    rng = np.random.default_rng(0)
    points = []
    for angle in range(0, 130, 10):
        transforms.SetDihedralDeg(mol.GetConformer(), 2, 0, 1, 5, float(angle))
        x = mol.GetConformer().GetPositions()
        energy = energy_and_gradient(x, truth)[0] + rng.normal(0.0, 0.05)
        points.append({"coords": x.tolist(), "energy": energy / fitmod.HARTREE_KCAL})
    data["torsions"]["*|c3-c3|*"] = [[1, 0.2, 0.0], [2, 0.1, 180.0], [3, 2.0, 0.0]]
    fitmod.fit_scans([{"id": "sc", "molblock": Chem.MolToMolBlock(mol),
                       "dihedral": [2, 0, 1, 5], "points": points}], data)
    v1, v2, v3 = data["torsions"]["*|c3-c3|*"]
    assert v1[1] < 1.0 and v2[1] < 1.0
    assert v3[1] == pytest.approx(2.9, abs=0.15)


def test_scan_fit_recovers_specific_torsion_barriers():
    """Specific 4-atom torsions distinguish substituents sharing one central bond."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem import rdMolTransforms as transforms

    truth_data = skeleton()
    truth_data.update(copy.deepcopy(TRUTH))
    truth_data["torsions"]["c3|c3-c3|c3"] = [
        [1, 1.4, 0.0], [2, 0.7, 180.0], [3, 2.9 / 9.0, 0.0],
    ]
    truth_params = ParameterSet(truth_data)

    scans = []
    for sid, smiles, dih in (("sc_cc", "CC", (2, 0, 1, 5)), ("sc_c4", "CCCC", (0, 1, 2, 3))):
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        AllChem.EmbedMolecule(mol, randomSeed=5)
        AllChem.UFFOptimizeMolecule(mol)
        sys_t = assign(mol, truth_params).system
        pts = []
        for angle in range(-180, 180, 30):
            transforms.SetDihedralDeg(mol.GetConformer(), *dih, float(angle))
            x = mol.GetConformer().GetPositions()
            e = energy_and_gradient(x, sys_t)[0]
            pts.append({"coords": x.tolist(), "energy": e / fitmod.HARTREE_KCAL})
        scans.append({
            "id": sid, "molblock": Chem.MolToMolBlock(mol),
            "dihedral": list(dih), "points": pts,
        })

    data = skeleton()
    data.update(copy.deepcopy(TRUTH))
    # Bogus large Hessian-derived V1/V2 must be discarded, not preserved as a prior.
    data["torsions"]["*|c3-c3|*"] = [[1, 20.0, 180.0], [2, 15.0, 180.0], [3, 1.0, 0.0]]
    rmse = fitmod.fit_scans(scans, data)
    assert rmse["*|c3-c3|*"] < 0.1
    assert "c3|c3-c3|c3" in data["torsions"]
    v1, v2, _v3 = data["torsions"]["*|c3-c3|*"]
    assert v1[1] < 2.0 and v2[1] < 2.0

    fitted = ParameterSet(data)
    for rec in scans:
        mol = Chem.MolFromMolBlock(rec["molblock"], removeHs=False)
        sys_f = assign(mol, fitted).system
        e_ref = np.array([p["energy"] for p in rec["points"]]) * fitmod.HARTREE_KCAL
        e_got = np.array([energy_and_gradient(np.array(p["coords"]), sys_f)[0] for p in rec["points"]])
        diff = e_got - e_ref
        assert float(np.sqrt(np.mean((diff - diff.mean()) ** 2))) < 0.1


def test_fit_charges_ignores_lowdin_populations(synthetic):
    """Basis-set-sensitive Lowdin charges must not bias dipole-fitted BCIs."""
    records, _hessians = synthetic
    train = []
    for rec in records:
        if rec["kind"] != "train":
            continue
        poisoned = copy.deepcopy(rec)
        poisoned["lowdin"] = [-1.0 if i == 0 else 1.0 / max(rec["n_atoms"] - 1, 1)
                              for i in range(rec["n_atoms"])]
        train.append((poisoned, fitmod.mol_of(poisoned)))
    prov = fitmod.provisional(skeleton(), [m for _r, m in train], use_pi=False)
    bci = fitmod.fit_charges(train, prov)
    assert bci["c3-h"] == pytest.approx(-0.05, abs=5e-3)
    assert bci["hx-ow"] == pytest.approx(0.40, abs=5e-3)


@pytest.mark.parametrize("smiles", ["CC=CC(=O)N", "c1ccccc1O"])
def test_batched_hessian_equals_the_engine_hessian(smiles):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from fitting.fast import grad_hess

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=2)
    params = fitmod.provisional(skeleton(), [mol], use_pi=True)
    for entry in params.data["pi"]["bonds"].values():
        entry[0] = 45.0
    system = assign(mol, ParameterSet(params.data), allow_missing=True).system
    assert len(system.pi_atoms)
    x = mol.GetConformer().GetPositions()
    gradient, hess = grad_hess(x, system)
    np.testing.assert_allclose(gradient, energy_and_gradient(x, system)[1].ravel())
    np.testing.assert_allclose(hess, hessian(x, system), atol=1e-6)
