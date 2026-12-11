"""Loading and validation of the network embedding and the protein–tissue map."""

from __future__ import annotations

import logging
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from omint.exceptions import DataValidationError, UnknownTissueError
from omint.geometry import FloatArray
from omint.models import OmicCategory

logger = logging.getLogger(__name__)

NODES_FILE = "nodes_multi_omics_category2.csv"
TISSUES_FILE = "protein_tissueLocation_clean.csv"


@dataclass(frozen=True)
class NodeSet:
    """Embedded coordinates of every node of one omic category (in file order)."""

    ids: tuple[str, ...]
    r: FloatArray
    theta: FloatArray
    _index: dict[str, int] = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        object.__setattr__(self, "_index", {id_: i for i, id_ in enumerate(self.ids)})

    def __len__(self) -> int:
        return len(self.ids)

    def __contains__(self, entity_id: object) -> bool:
        return entity_id in self._index

    def subset(self, keep: Iterable[str]) -> NodeSet:
        """Nodes whose id is in ``keep``, preserving this set's order."""
        keep_set = set(keep)
        mask = np.fromiter((i in keep_set for i in self.ids), dtype=bool, count=len(self.ids))
        return NodeSet(
            ids=tuple(i for i, m in zip(self.ids, mask, strict=True) if m),
            r=self.r[mask],
            theta=self.theta[mask],
        )


@dataclass(frozen=True)
class Network:
    """In-memory, read-only view of the Omint network."""

    nodes: dict[OmicCategory, NodeSet]
    tissue_proteins: dict[str, frozenset[str]]

    @property
    def tissues(self) -> list[str]:
        return sorted(self.tissue_proteins)

    def proteins_in_tissues(self, tissues: Iterable[str]) -> frozenset[str]:
        tissues = list(tissues)
        unknown = [t for t in tissues if t not in self.tissue_proteins]
        if unknown:
            raise UnknownTissueError(unknown)
        return frozenset().union(*(self.tissue_proteins[t] for t in tissues))

    def summary(self) -> dict[str, int]:
        return {c.plural: len(ns) for c, ns in self.nodes.items()} | {
            "tissues": len(self.tissue_proteins)
        }


def _require_columns(df: pd.DataFrame, columns: set[str], source: Path) -> None:
    missing = columns - set(df.columns)
    if missing:
        raise DataValidationError(f"{source.name}: missing columns {sorted(missing)}")


def load_nodes(path: Path) -> dict[OmicCategory, NodeSet]:
    df = pd.read_csv(path, dtype={"id": str, "category": str})
    _require_columns(df, {"id", "category", "r", "theta"}, path)

    if df["id"].duplicated().any():
        dupes = df.loc[df["id"].duplicated(), "id"].head(5).tolist()
        raise DataValidationError(f"{path.name}: duplicate ids, e.g. {dupes}")
    coords = df[["r", "theta"]].to_numpy(dtype=np.float64)
    if not np.isfinite(coords).all():
        raise DataValidationError(f"{path.name}: non-finite r/theta values")
    if (coords[:, 0] < 0).any():
        raise DataValidationError(f"{path.name}: negative radial coordinates")
    unknown = set(df["category"]) - {c.value for c in OmicCategory}
    if unknown:
        raise DataValidationError(f"{path.name}: unknown categories {sorted(unknown)}")

    nodes: dict[OmicCategory, NodeSet] = {}
    for category in OmicCategory:
        part = df[df["category"] == category.value]
        nodes[category] = NodeSet(
            ids=tuple(part["id"]),
            r=part["r"].to_numpy(dtype=np.float64),
            theta=part["theta"].to_numpy(dtype=np.float64),
        )
    return nodes


def load_tissue_map(path: Path) -> dict[str, frozenset[str]]:
    df = pd.read_csv(path, dtype=str)
    _require_columns(df, {"protein", "tissue_location"}, path)
    df = df.dropna()
    return {
        str(tissue): frozenset(group["protein"])
        for tissue, group in df.groupby("tissue_location", sort=True)
    }


def load_network(data_dir: Path) -> Network:
    data_dir = Path(data_dir)
    nodes_path, tissues_path = data_dir / NODES_FILE, data_dir / TISSUES_FILE
    for path in (nodes_path, tissues_path):
        if not path.is_file():
            raise DataValidationError(f"Data file not found: {path}")
    network = Network(nodes=load_nodes(nodes_path), tissue_proteins=load_tissue_map(tissues_path))
    logger.info("Loaded network from %s: %s", data_dir, network.summary())
    return network
