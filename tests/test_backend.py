"""Smoke tests for the Flask backend.

These exercise the request/response wiring and the shared session state without
hitting the network (no basis set is constructed). They require the optional
``web`` dependencies; the module is skipped if Flask is not installed.
"""

import pytest

pytest.importorskip("flask")

import backend  # noqa: E402  (imported after importorskip)


@pytest.fixture
def client():
    backend.app.config["TESTING"] = True
    with backend.app.test_client() as c:
        yield c


def test_set_molecule_returns_atoms_and_bonds(client):
    resp = client.get("/api/set_molecule?smiles=O")

    assert resp.status_code == 200
    body = resp.get_json()
    assert set(body) == {"atoms", "bonds", "bond_orders", "dofs"}
    assert len(body["atoms"]) == 3  # water: O + 2 H
    # the molecule is now held in the shared session state
    assert backend.state.molecule is not None
    assert backend.state.molecule.mol_formula == "H2O"


def test_endpoints_registered():
    rules = {r.rule for r in backend.app.url_map.iter_rules()}
    assert {
        "/api/set_molecule",
        "/api/set_geometry",
        "/api/view_orbitals",
        "/api/run_job",
        "/api/get_slice",
    } <= rules
