"""Core ranking algorithm, independent of any I/O or transport.

Given a set of *input* nodes and a set of *target* nodes, every target is scored by the
``n`` input nodes closest to it in hyperbolic space::

    score(target) = 1 / Σ (n smallest distances from target to the inputs)

Higher scores mean the target sits closer to the input set in the network embedding.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

from omint.data import NodeSet
from omint.geometry import DistanceFormula, FloatArray, pairwise_distances


@dataclass(frozen=True)
class Ranking:
    """Targets ordered best-first. ``evidence_idx[k]`` indexes into the input ids."""

    target_ids: tuple[str, ...]
    input_ids: tuple[str, ...]
    distance_sum: FloatArray
    evidence_idx: npt.NDArray[np.intp]
    evidence_dist: FloatArray

    def __len__(self) -> int:
        return len(self.target_ids)

    @property
    def scores(self) -> FloatArray:
        with np.errstate(divide="ignore"):
            return np.asarray(1.0 / self.distance_sum, dtype=np.float64)


def rank_targets(
    inputs: NodeSet,
    targets: NodeSet,
    n: int,
    formula: DistanceFormula = DistanceFormula.STABLE,
) -> Ranking:
    """Rank ``targets`` by proximity to ``inputs`` using the ``n`` nearest inputs each.

    ``n`` is clamped to ``len(inputs)``. Ties keep the targets' original order, as in the
    original R implementation (stable sorts throughout).
    """
    if n < 1:
        raise ValueError("n must be >= 1")
    k = min(n, len(inputs))
    if k == 0 or len(targets) == 0:
        return Ranking(
            target_ids=(),
            input_ids=inputs.ids,
            distance_sum=np.empty(0),
            evidence_idx=np.empty((0, k), dtype=np.intp),
            evidence_dist=np.empty((0, k)),
        )

    # Shape (targets, inputs).
    dist = pairwise_distances(targets.r, targets.theta, inputs.r, inputs.theta, formula)
    nearest = np.argsort(dist, axis=1, kind="stable")[:, :k]
    nearest_dist = np.take_along_axis(dist, nearest, axis=1)
    sums = nearest_dist.sum(axis=1)

    order = np.argsort(sums, kind="stable")
    return Ranking(
        target_ids=tuple(targets.ids[i] for i in order),
        input_ids=inputs.ids,
        distance_sum=sums[order],
        evidence_idx=nearest[order],
        evidence_dist=nearest_dist[order],
    )
