"""Shared fixtures.

``tiny`` network: every node sits on the ray theta = 0, so the hyperbolic distance between
two nodes is simply |r1 - r2| and expected rankings can be worked out by hand.

    lipids      L1=1.0  L2=2.0  L3=5.0
    proteins    P1=1.5  P2=4.0  P3=10.0     liver: P1, P2   heart muscle: P3
    metabolites M1=3.0  M2=6.0
"""

from __future__ import annotations

from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from omint.api.app import create_app
from omint.config import Settings
from omint.data import Network, load_network
from omint.service import OmintService

FIXTURES = Path(__file__).parent / "fixtures"
REPO_DATA = Path(__file__).parents[1] / "data"


@pytest.fixture(scope="session")
def tiny_network() -> Network:
    return load_network(FIXTURES / "tiny")


@pytest.fixture(scope="session")
def tiny_service(tiny_network: Network) -> OmintService:
    return OmintService(tiny_network)


@pytest.fixture(scope="session")
def full_service() -> OmintService:
    return OmintService(load_network(REPO_DATA))


@pytest.fixture
def client(tiny_service: OmintService) -> TestClient:
    app = create_app(Settings(data_dir=FIXTURES / "tiny"), service=tiny_service)
    with TestClient(app) as test_client:
        yield test_client
