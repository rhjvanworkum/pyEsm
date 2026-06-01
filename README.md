# pyEsm

A from-scratch quantum-chemistry package in Python — electronic-structure energies
(Hartree-Fock, MP2, CCSD, DFT) from a SMILES string.

pyEsm is a learning-focused project: the goal is clear, readable implementations of
the core electronic-structure methods, not raw performance. Molecular Gaussian
integrals are evaluated with the McMurchie-Davidson scheme (Helgaker, Jørgensen &
Olsen, *Molecular Electronic-Structure Theory*, ch. 9).

## Methods

| Method   | Description                                            |
|----------|--------------------------------------------------------|
| HF       | Restricted Hartree-Fock (with DIIS)                    |
| MP2      | Møller-Plesset 2nd-order perturbation theory           |
| CCSD     | Coupled cluster, singles and doubles                   |
| DFT-LSDA | Density functional theory, local spin-density approx.  |

Basis sets are fetched on demand from the [Basis Set Exchange](https://www.basissetexchange.org/);
most basis sets available there work here. See [ISSUES.md](ISSUES.md) for known
limitations (notably: only s/p shells are reliable).

## Install

pyEsm uses [uv](https://docs.astral.sh/uv/) for environment and dependency management.

```bash
git clone https://github.com/rhjvanworkum/pyEsm.git
cd pyEsm
uv sync                 # creates .venv and installs everything (incl. OpenBabel)
```

OpenBabel is installed automatically via the `openbabel-wheel` package — no conda
required. To also install the optional web backend dependencies:

```bash
uv sync --extra web
```

## Quickstart

```python
from py_esm.models.Molecule import Molecule
from py_esm.models.basis_set.CgtoBasisSet import CgtoBasisSet
from py_esm.models.methods.hartree_fock import hf_mol

mol = Molecule("[HH]")              # H2 from SMILES (OpenBabel builds 3-D coords)
basis = CgtoBasisSet(mol, "sto-3g") # fetches STO-3G from basissetexchange.org
energies, coeffs, total = hf_mol(mol, basis)
print(total)                        # total HF energy in Hartree
```

Run it without writing any code:

```bash
uv run examples/water_hartree_fock_offline.py   # offline, bundled integrals
uv run examples/hartree_fock_from_smiles.py      # full SMILES->energy (needs network)
```

## Usage

See the [`examples/`](examples/) directory for runnable, self-contained scripts:

- **`water_hartree_fock_offline.py`** — restricted HF on water using bundled
  pre-computed integrals; fully offline and deterministic.
- **`hartree_fock_from_smiles.py`** — the full SMILES → molecule → HF/MP2/CCSD
  workflow on H2 (fetches a basis set over the network).

The four method entry points share the same signature, `method_mol(mol, basis)`,
returning `(orbital_energies, mo_coefficients, total_energy)`:
`hf_mol`, `mp2_mol`, `ccsd_mol`, `dft_mol`.

### Web backend

A small Flask API (used by the CodingChemistry.com front-end) lives in
[`backend.py`](backend.py):

```bash
uv sync --extra web
uv run python backend.py            # http://localhost:5000 (set FLASK_DEBUG=1 for debug)
```

## Project structure

```
src/py_esm/
├── models/
│   ├── Molecule.py            # SMILES -> 3-D molecule, bonds/angles/torsions, geometry
│   ├── Atom.py
│   ├── PES.py                 # potential-energy-surface scans
│   ├── basis_set/             # contracted Gaussians + McMurchie-Davidson integrals
│   ├── methods/               # hf, mp2, ccsd, dft entry points
│   │   └── scf/               # Hartree-Fock & Kohn-Sham SCF procedures
│   └── grid/                  # DFT integration grids (Lebedev + Gauss-Legendre)
├── helpers/                   # DFT exchange-correlation, geometry helpers
└── utils/                     # elements, linear algebra, quadrature data
backend.py                     # Flask API (optional `web` extra)
examples/                      # runnable examples + bundled sample data
tests/                         # pytest suite (offline; cached basis data)
```

## Development

See [CONTRIBUTING.md](CONTRIBUTING.md). In short:

```bash
uv sync --extra web
uv run pytest          # tests (offline & deterministic)
uv run ruff check      # lint
uv run ruff format     # format
uv run mypy            # type check
```

## License

[MIT](LICENSE).
