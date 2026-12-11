from __future__ import annotations

import pytest
from fastapi.testclient import TestClient

RANK_BODY = {"omic_type": "protein", "ids": ["P1", "P2"], "n": 2}


def test_health(client: TestClient) -> None:
    response = client.get("/health")
    assert response.status_code == 200
    body = response.json()
    assert body["status"] == "ok"
    assert body["network"]["lipids"] == 3
    assert "X-Request-ID" in response.headers


def test_request_id_is_propagated(client: TestClient) -> None:
    response = client.get("/health", headers={"X-Request-ID": "abc123"})
    assert response.headers["X-Request-ID"] == "abc123"


def test_tissues(client: TestClient) -> None:
    assert client.get("/v1/tissues").json() == ["brain", "heart muscle", "liver"]


def test_lookup(client: TestClient) -> None:
    response = client.post("/v1/entities/lookup", json={"category": "lipid", "ids": ["L1", "X"]})
    assert response.json() == {"category": "lipid", "found": ["L1"], "not_found": ["X"]}


def test_rank(client: TestClient) -> None:
    response = client.post("/v1/rank", json=RANK_BODY)
    assert response.status_code == 200
    body = response.json()
    assert body["n_used"] == 2
    assert [r["label"] for r in body["results"]] == ["Lipids (Proteins)", "Metabolites (Proteins)"]
    top = body["results"][0]["items"][0]
    assert top["entity"] == "L2"
    assert top["evidence"][0]["entity"] == "P1"
    assert top["evidence"][0]["distance"] == pytest.approx(0.5)


def test_rank_validation_error(client: TestClient) -> None:
    response = client.post("/v1/rank", json={"omic_type": "gene", "ids": []})
    assert response.status_code == 422


def test_rank_unknown_tissue(client: TestClient) -> None:
    response = client.post("/v1/rank", json={**RANK_BODY, "tissues": ["moon"]})
    assert response.status_code == 422
    assert response.json()["unknown_tissues"] == ["moon"]


def test_rank_csv(client: TestClient) -> None:
    response = client.post("/v1/rank/lipid/csv", json=RANK_BODY)
    assert response.status_code == 200
    assert response.headers["content-type"].startswith("text/csv")
    assert "attachment" in response.headers["content-disposition"]
    assert response.text.splitlines()[1] == '1,L2,4.000e-01,"P1:0.5, P2:2.0"'


def test_rank_csv_rejects_input_category(client: TestClient) -> None:
    response = client.post("/v1/rank/protein/csv", json=RANK_BODY)
    assert response.status_code == 422


def test_index_page(client: TestClient) -> None:
    response = client.get("/")
    assert response.status_code == 200
    assert "Omint" in response.text


def test_openapi_schema(client: TestClient) -> None:
    paths = client.get("/openapi.json").json()["paths"]
    assert {"/v1/rank", "/v1/tissues", "/v1/entities/lookup", "/health"} <= set(paths)
