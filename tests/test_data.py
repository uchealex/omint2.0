from __future__ import annotations

from pathlib import Path

import pytest

from omint.data import NODES_FILE, TISSUES_FILE, Network, load_network
from omint.exceptions import DataValidationError, UnknownTissueError
from omint.models import OmicCategory

GOOD_TISSUES = "protein,tissue_location\nP1,liver\n"


def write_dataset(tmp_path: Path, nodes: str, tissues: str = GOOD_TISSUES) -> Path:
    (tmp_path / NODES_FILE).write_text(nodes)
    (tmp_path / TISSUES_FILE).write_text(tissues)
    return tmp_path


def test_tiny_network_loads(tiny_network: Network) -> None:
    assert tiny_network.summary() == {
        "lipids": 3,
        "proteins": 3,
        "metabolites": 2,
        "tissues": 3,
    }
    assert "L1" in tiny_network.nodes[OmicCategory.LIPID]
    assert "P1" not in tiny_network.nodes[OmicCategory.LIPID]


def test_subset_preserves_file_order(tiny_network: Network) -> None:
    subset = tiny_network.nodes[OmicCategory.LIPID].subset(["L3", "L1", "missing"])
    assert subset.ids == ("L1", "L3")
    assert subset.r.tolist() == [1.0, 5.0]


def test_proteins_in_tissues(tiny_network: Network) -> None:
    assert tiny_network.proteins_in_tissues(["liver"]) == {"P1", "P2"}
    with pytest.raises(UnknownTissueError):
        tiny_network.proteins_in_tissues(["liver", "moon"])


def test_missing_file(tmp_path: Path) -> None:
    with pytest.raises(DataValidationError, match="not found"):
        load_network(tmp_path)


@pytest.mark.parametrize(
    ("nodes", "message"),
    [
        ("id,category,r\nA,lipid,1\n", "missing columns"),
        ("id,category,r,theta\nA,lipid,1,0\nA,lipid,2,0\n", "duplicate ids"),
        ("id,category,r,theta\nA,lipid,,0\n", "non-finite"),
        ("id,category,r,theta\nA,lipid,-1,0\n", "negative"),
        ("id,category,r,theta\nA,gene,1,0\n", "unknown categories"),
    ],
)
def test_invalid_nodes(tmp_path: Path, nodes: str, message: str) -> None:
    with pytest.raises(DataValidationError, match=message):
        load_network(write_dataset(tmp_path, nodes))


def test_invalid_tissue_file(tmp_path: Path) -> None:
    path = write_dataset(tmp_path, "id,category,r,theta\nA,lipid,1,0\n", "protein,tissue\n")
    with pytest.raises(DataValidationError, match="missing columns"):
        load_network(path)


@pytest.mark.integration
def test_bundled_dataset(full_service) -> None:  # type: ignore[no-untyped-def]
    assert full_service.network.summary() == {
        "lipids": 940,
        "proteins": 15412,
        "metabolites": 273,
        "tissues": 50,
    }
