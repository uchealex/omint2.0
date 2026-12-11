from __future__ import annotations

import numpy as np
import pytest

from omint.data import Network
from omint.models import OmicCategory
from omint.ranking import rank_targets

LIPID, PROTEIN = OmicCategory.LIPID, OmicCategory.PROTEIN


def test_rank_n1_ties_keep_file_order(tiny_network: Network) -> None:
    inputs = tiny_network.nodes[PROTEIN].subset({"P1", "P2"})
    ranking = rank_targets(inputs, tiny_network.nodes[LIPID], n=1)
    # L1 and L2 are both 0.5 from P1 -> tie broken by file order; L3 is 1.0 from P2.
    assert ranking.target_ids == ("L1", "L2", "L3")
    np.testing.assert_allclose(ranking.distance_sum, [0.5, 0.5, 1.0], atol=1e-9)
    np.testing.assert_allclose(ranking.scores, [2.0, 2.0, 1.0], atol=1e-9)


def test_rank_n2_sums_two_nearest(tiny_network: Network) -> None:
    inputs = tiny_network.nodes[PROTEIN].subset({"P1", "P2"})
    ranking = rank_targets(inputs, tiny_network.nodes[LIPID], n=2)
    # L1: 0.5 + 3.0, L2: 0.5 + 2.0, L3: 1.0 + 3.5
    assert ranking.target_ids == ("L2", "L1", "L3")
    np.testing.assert_allclose(ranking.distance_sum, [2.5, 3.5, 4.5], atol=1e-9)


def test_evidence_lists_nearest_inputs_in_order(tiny_network: Network) -> None:
    inputs = tiny_network.nodes[PROTEIN].subset({"P1", "P2", "P3"})
    ranking = rank_targets(inputs, tiny_network.nodes[LIPID], n=2)
    top = ranking.target_ids.index("L3")
    names = [ranking.input_ids[i] for i in ranking.evidence_idx[top]]
    assert names == ["P2", "P1"]
    np.testing.assert_allclose(ranking.evidence_dist[top], [1.0, 3.5], atol=1e-9)


def test_n_is_clamped_to_number_of_inputs(tiny_network: Network) -> None:
    inputs = tiny_network.nodes[PROTEIN].subset({"P1"})
    ranking = rank_targets(inputs, tiny_network.nodes[LIPID], n=10)
    assert ranking.evidence_idx.shape == (3, 1)


def test_zero_distance_gives_infinite_score(tiny_network: Network) -> None:
    lipids = tiny_network.nodes[LIPID]
    ranking = rank_targets(lipids.subset({"L1"}), lipids, n=1)
    assert ranking.target_ids[0] == "L1"
    assert np.isinf(ranking.scores[0])


def test_empty_inputs_give_empty_ranking(tiny_network: Network) -> None:
    inputs = tiny_network.nodes[PROTEIN].subset(set())
    ranking = rank_targets(inputs, tiny_network.nodes[LIPID], n=3)
    assert len(ranking) == 0


def test_invalid_n(tiny_network: Network) -> None:
    with pytest.raises(ValueError, match="n must be"):
        rank_targets(tiny_network.nodes[PROTEIN], tiny_network.nodes[LIPID], n=0)
