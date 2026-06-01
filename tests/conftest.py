"""Shared test fixtures.

The package's ``CgtoBasisSet`` normally fetches basis-set definitions over HTTP
from basissetexchange.org. To keep the suite deterministic and network-free, the
autouse ``mock_bse`` fixture intercepts that call and serves a cached response
(``tests/data/bse_sto-3g.json``, covering H and O — enough for water and H2).
"""

from pathlib import Path

import pytest

import py_esm.models.basis_set.CgtoBasisSet as cgto_basis_set

DATA_DIR = Path(__file__).parent / "data"


class _FakeResponse:
    def __init__(self, text: str):
        self.status_code = 200
        self.text = text


@pytest.fixture(autouse=True)
def mock_bse(monkeypatch):
    """Serve the cached basis-set-exchange response instead of hitting the network."""
    cached = (DATA_DIR / "bse_sto-3g.json").read_text()

    def fake_get(url, params=None, headers=None):  # signature matches requests.get usage
        return _FakeResponse(cached)

    monkeypatch.setattr(cgto_basis_set.requests, "get", fake_get)
