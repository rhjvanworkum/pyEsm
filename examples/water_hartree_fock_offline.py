"""Restricted Hartree-Fock on water, fully offline.

Runs an SCF calculation using pre-computed one- and two-electron integrals bundled
in ``examples/data/`` (water, STO-3G, 7 basis functions), so it needs no network
access and is deterministic.

Run with:

    uv run examples/water_hartree_fock_offline.py
"""

from pathlib import Path

from py_esm.models.basis_set.CgtoBasisSet import PreComputedCgtoBasisSet
from py_esm.models.methods.hartree_fock import hf_mol
from py_esm.models.Molecule import Molecule

DATA = Path(__file__).parent / "data"


def main() -> None:
    # Water at its experimental geometry (Angstrom); set_atom_positions converts to Bohr.
    mol = Molecule("O")
    mol.set_atom_positions(
        [0, 1, 2],
        [
            [0.000000, -0.075791844, 0.000000],
            [0.866811829, 0.601435779, 0.000000],
            [-0.866811829, 0.601435779, 0.000000],
        ],
    )

    basis = PreComputedCgtoBasisSet(
        str(DATA / "s.dat"),
        str(DATA / "t.dat"),
        str(DATA / "v.dat"),
        str(DATA / "eri.dat"),
    )

    energies, coefficients, total_energy = hf_mol(mol, basis)

    print(f"Molecule:            {mol.mol_formula}")
    print(f"Basis functions:     {basis.n_basis}")
    print(f"HF total energy:     {total_energy:.6f} Hartree")
    print(f"Orbital energies:    {[round(float(e), 4) for e in energies]}")


if __name__ == "__main__":
    main()
