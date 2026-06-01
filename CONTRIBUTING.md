# Contributing to pyEsm

Thanks for your interest in improving pyEsm!

## Development environment

pyEsm uses [uv](https://docs.astral.sh/uv/). From a clean checkout:

```bash
uv sync --extra web    # install runtime + dev + web-backend dependencies
```

This creates a `.venv` with everything needed, including OpenBabel (via
`openbabel-wheel`). The pinned interpreter is in `.python-version` (3.11).

## Day-to-day commands

```bash
uv run pytest                 # run the test suite (offline & deterministic)
uv run pytest --cov=py_esm    # with coverage
uv run ruff check             # lint
uv run ruff format            # auto-format
uv run mypy                   # type check
```

All four — `ruff check`, `ruff format --check`, `mypy`, and `pytest` — must pass.
CI runs them on Python 3.11 and 3.12.

## Conventions

- **Tests are offline.** `tests/conftest.py` intercepts the basis-set-exchange
  HTTP call and serves a cached response, so tests never touch the network. If you
  add a test that needs a new element's basis data, extend `tests/data/bse_sto-3g.json`.
- **Preserve numerical behavior.** This is a learning-oriented reference
  implementation; changes that alter computed energies should be intentional and
  covered by a test. Single-letter math variables (`l`, `m`, `n`, `S`, `T`, `V`)
  are conventional here and are allowed by the ruff config.
- **Known issues** that are deliberately left unchanged are tracked in
  [ISSUES.md](ISSUES.md) — please add to it rather than silently working around them.

## Submitting changes

1. Branch off `master`.
2. Make focused commits with clear messages.
3. Ensure the full quality gate passes locally.
4. Open a pull request describing what changed and what reviewers should check.
