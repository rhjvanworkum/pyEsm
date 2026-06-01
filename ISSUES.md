# Known issues

These are pre-existing behaviours that the modernization deliberately **left
unchanged** to preserve numerical results. They are documented here rather than
fixed, since fixing them would change observable output and warrants a dedicated,
separately-reviewed change. Listed roughly by impact.

## Correctness

- **d/f orbitals are incomplete/incorrect.**
  [`src/py_esm/utils/orbitals.py`](src/py_esm/utils/orbitals.py) maps angular-momentum
  components to Cartesian `(i, j, k)` tuples. Several d entries are duplicated
  (`m_l = +2` reuses the `yz` tuple, marked `# todo fix this one`) and the f-orbital
  entries for `m_l = ±3` are empty tuples `()`. As a result only **s and p** basis
  functions are reliable; basis sets that include d/f shells (anything beyond ~Ne in
  a polarized basis) will give wrong integrals or crash on tuple-unpacking.

- **Symmetric eigenproblems use `np.linalg.eig` instead of `eigh`.**
  Both SCF procedures
  ([`HartreeFockProcedure`](src/py_esm/models/methods/scf/HartreeFockProcedure.py),
  [`KohnShamProcedure`](src/py_esm/models/methods/scf/KohnShamProcedure.py)) diagonalize
  the symmetric overlap and Fock matrices with the general `eig`, then sort eigenvalues
  manually. `eigh` would be faster, numerically safer, and return real eigenvectors by
  construction. The current code works for the tested cases but is fragile.

- **`PESConstructor.get_element_from_array` looks incorrect.**
  [`src/py_esm/models/PES.py`](src/py_esm/models/PES.py) — the loop overwrites `element`
  each iteration and indexes a 1-D array with multi-dimensional indices. It is not
  exercised by any endpoint or test and may be dead code.

## Tooling / robustness

- **Geometry depends on OpenBabel's non-deterministic `make3D()`.**
  `Molecule` builds 3-D coordinates via OpenBabel's force-field embedding, whose output
  varies across OpenBabel versions. The bend-angle and torsion assertions in
  `tests/test_molecule.py` are therefore `xfail`'d (see that file) — they encode the
  original author's specific OpenBabel build, not a property of this code.

- **`CgtoBasisSet` fetches basis data over the network.**
  Construction issues a live HTTP request to basissetexchange.org. The offline
  `PreComputedCgtoBasisSet` path (with bundled `tests/data/*.dat`) is used by the tests
  and examples to stay deterministic and network-free.

## Fixed during modernization (for reference)

- `scipy.special.factorial2(-1)` changed from `1.0` to `0.0` in scipy ≥ 1.11, which
  divided the s-orbital normalization by zero and broke all SCF methods. Replaced with
  a local double-factorial using the legacy convention. See
  [`src/py_esm/models/basis_set/Cgto.py`](src/py_esm/models/basis_set/Cgto.py).
- A hardcoded Windows path in `tests/test_hartree_fock.py` was replaced with a
  `pathlib`-relative lookup of `tests/data/`.
