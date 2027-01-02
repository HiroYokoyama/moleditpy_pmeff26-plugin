"""The comparison must treat the RDKit force fields fairly."""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("scipy")

from fitting import compare  # noqa: E402


@pytest.mark.parametrize("method", ["MMFF94", "UFF"])
def test_rdkit_hessian_matches_second_differences_of_the_energy(method):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles("CO"))
    AllChem.EmbedMolecule(mol, randomSeed=4)
    converged, x, hess = compare.minimum(mol, method, None, None)
    assert converged
    field, _owner = compare.rdkit_field(mol, method)
    field.Initialize()
    step = 1e-3 * np.eye(x.size)

    def energy(shift):
        return field.CalcEnergy((x.ravel() + shift).tolist())

    for i in range(x.size):
        for j in range(i, x.size):
            second = (energy(step[i] + step[j]) - energy(step[i] - step[j])
                      - energy(step[j] - step[i]) + energy(-step[i] - step[j])) / 4e-6
            assert hess[i, j] == pytest.approx(second, abs=0.5)
