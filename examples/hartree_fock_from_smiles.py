"""End-to-end workflow: SMILES string -> molecule -> energy.

Demonstrates the primary user-facing API: build a molecule from a SMILES string
(OpenBabel generates 3-D coordinates), fetch a basis set, and run HF, MP2 and CCSD.

NOTE: constructing ``CgtoBasisSet`` downloads basis-set definitions from
basissetexchange.org, so this example REQUIRES network access. For an offline
calculation see ``water_hartree_fock_offline.py``.

Run with:

    uv run examples/hartree_fock_from_smiles.py

Computing the two-electron integrals scales steeply with basis size, so this uses
H2 (a tiny system) to stay fast.
"""

from py_esm.models.basis_set.CgtoBasisSet import CgtoBasisSet
from py_esm.models.methods.ccsd import ccsd_mol
from py_esm.models.methods.hartree_fock import hf_mol
from py_esm.models.methods.mp2 import mp2_mol
from py_esm.models.Molecule import Molecule


def main() -> None:
    # Molecular hydrogen at a 0.746 A bond length.
    mol = Molecule("[HH]")
    mol.set_atom_positions(
        [0, 1],
        [
            [0.000000, 0.000000, 0.373],
            [0.000000, 0.000000, -0.373],
        ],
    )

    print("Fetching basis set (STO-3G) from basissetexchange.org ...")
    basis = CgtoBasisSet(mol, basis_set="sto-3g")

    _, _, e_hf = hf_mol(mol, basis)
    _, _, e_mp2 = mp2_mol(mol, basis)
    _, _, e_ccsd = ccsd_mol(mol, basis)

    print(f"Molecule:        {mol.mol_formula}")
    print(f"Basis functions: {basis.n_basis}")
    print(f"HF energy:       {e_hf:.6f} Hartree")
    print(f"MP2 energy:      {e_mp2:.6f} Hartree  (correlation {e_mp2 - e_hf:+.6f})")
    print(f"CCSD energy:     {e_ccsd:.6f} Hartree  (correlation {e_ccsd - e_hf:+.6f})")


if __name__ == "__main__":
    main()
