"""
Test Module for the Hartree Fock procedure with a CGTO basis_set set in the py_esm module


"""

from pathlib import Path

import pytest

from py_esm.models.basis_set.CgtoBasisSet import CgtoBasisSet, PreComputedCgtoBasisSet
from py_esm.models.methods.hartree_fock import hf_mol
from py_esm.models.Molecule import Molecule


def test_scf_procedure():
    mol = Molecule("O")
    mol.set_atom_positions(
        [0, 1, 2],
        [
            [0.000000, -0.075791844, 0.000000],
            [0.866811829, 0.601435779, 0.000000],
            [-0.866811829, 0.601435779, 0.000000],
        ],
    )

    data_dir = Path(__file__).parent / "data"

    basis = PreComputedCgtoBasisSet(
        str(data_dir / "s.dat"),
        str(data_dir / "t.dat"),
        str(data_dir / "v.dat"),
        str(data_dir / "eri.dat"),
    )

    evals, evecs, energy = hf_mol(mol, basis)

    assert energy == pytest.approx(-74.965901, abs=5e-2)


def test_hartree_fock_procedure():
    mol = Molecule("O")
    mol.set_atom_positions(
        [0, 1, 2],
        [
            [0.000000, -0.075791844, 0.000000],
            [0.866811829, 0.601435779, 0.000000],
            [-0.866811829, 0.601435779, 0.000000],
        ],
    )

    basis = CgtoBasisSet(mol)

    evals, evecs, energy = hf_mol(mol, basis)

    assert energy == pytest.approx(-74.965901, abs=5e-2)


# TODO: write test for DIIS scf procedure
