import numpy as np

from py_esm.models.methods.scf.HartreeFockProcedure import HartreeFockProcedure


def hf_mol(mol, basis) -> tuple[np.ndarray, np.ndarray, float]:
    """
    Hartree Fock calculation on a molecule
    :param mol: Molecule Object
    :param basis: basis set providing the one- and two-electron integrals
    :return: orbital energies, MO coefficients and total energy (Hartree)
    """

    scf = HartreeFockProcedure(mol, basis)
    scf.run_hf(1e-12, DIIS=True)

    return scf.E, scf.C, scf.energy


def hf_mol_iterated(mol, basis) -> tuple[list, list]:
    """
    Hartree Fock calculation on a molecule, recording every SCF iteration.
    :param mol: Molecule Object
    :param basis: basis set providing the one- and two-electron integrals
    :return: per-iteration lists of orbital energies and MO coefficients
    """

    scf = HartreeFockProcedure(mol, basis)
    scf.run_hf(1e-12, DIIS=True, report_iterations=True)

    return scf.MO_list, scf.C_list
