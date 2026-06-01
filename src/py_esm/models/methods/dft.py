"""Density Functional Theory (LSDA) single-point energy."""

import numpy as np

from py_esm.models.methods.scf.KohnShamProcedure import KohnShamProcedure


def dft_mol(mol, basis) -> tuple[np.ndarray, np.ndarray, float]:
    """Run a restricted Kohn-Sham (LSDA) calculation on a molecule.

    :param mol: Molecule object
    :param basis: basis set providing the one- and two-electron integrals
    :return: orbital energies, MO coefficients and total energy (Hartree)
    """
    scf = KohnShamProcedure(mol, basis)
    scf.run_hf(1e-6)

    return scf.E, scf.C, scf.energy
