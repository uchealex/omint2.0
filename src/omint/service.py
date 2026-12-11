"""Application service: turns an AnalysisRequest into an AnalysisResult."""

from __future__ import annotations

import csv
import io
import logging
import math
import time
from collections.abc import Iterable
from functools import lru_cache

from omint.config import get_settings
from omint.data import Network, NodeSet, load_network
from omint.models import (
    TARGETS,
    AnalysisRequest,
    AnalysisResult,
    EntityLookup,
    Evidence,
    OmicCategory,
    RankedEntity,
    RankingResult,
)
from omint.ranking import Ranking, rank_targets

logger = logging.getLogger(__name__)


class OmintService:
    def __init__(self, network: Network) -> None:
        self.network = network

    def list_tissues(self) -> list[str]:
        return self.network.tissues

    def lookup(self, category: OmicCategory, ids: Iterable[str]) -> EntityLookup:
        nodes = self.network.nodes[category]
        ids = list(dict.fromkeys(ids))
        return EntityLookup(
            category=category,
            found=[i for i in ids if i in nodes],
            not_found=[i for i in ids if i not in nodes],
        )

    def _nodes(self, category: OmicCategory, protein_filter: frozenset[str] | None) -> NodeSet:
        nodes = self.network.nodes[category]
        if category is OmicCategory.PROTEIN and protein_filter is not None:
            return nodes.subset(protein_filter)
        return nodes

    def analyze(self, request: AnalysisRequest) -> AnalysisResult:
        started = time.perf_counter()
        protein_filter = (
            self.network.proteins_in_tissues(request.tissues) if request.tissues else None
        )

        all_inputs = self.network.nodes[request.omic_type]
        not_in_network = [i for i in request.ids if i not in all_inputs]
        inputs = self._nodes(request.omic_type, protein_filter).subset(request.ids)
        excluded_by_tissue = [i for i in request.ids if i in all_inputs and i not in inputs]

        n_used = min(request.n, len(inputs))
        warnings: list[str] = []
        if not inputs:
            warnings.append("None of the input IDs are usable; all rankings are empty.")
        elif n_used < request.n:
            warnings.append(
                f"n={request.n} exceeds the {len(inputs)} valid input(s); using n={n_used}."
            )

        results = []
        for target in TARGETS[request.omic_type]:
            targets = self._nodes(target, protein_filter)
            ranking = rank_targets(inputs, targets, request.n, request.formula)
            results.append(_to_result(ranking, request.omic_type, target, request.limit))

        logger.info(
            "analyze omic_type=%s inputs=%d valid=%d tissues=%d n=%d took=%.1fms",
            request.omic_type.value,
            len(request.ids),
            len(inputs),
            len(request.tissues),
            n_used,
            (time.perf_counter() - started) * 1000,
        )
        return AnalysisResult(
            omic_type=request.omic_type,
            tissues=request.tissues,
            n_requested=request.n,
            n_used=n_used,
            formula=request.formula,
            not_in_network=not_in_network,
            excluded_by_tissue=excluded_by_tissue,
            results=results,
            warnings=warnings,
        )


def _label(target: OmicCategory, source: OmicCategory) -> str:
    return f"{target.plural.capitalize()} ({source.plural.capitalize()})"


def _to_result(
    ranking: Ranking, source: OmicCategory, target: OmicCategory, limit: int | None
) -> RankingResult:
    count = len(ranking) if limit is None else min(limit, len(ranking))
    scores = ranking.scores
    items = [
        RankedEntity(
            rank=pos + 1,
            entity=ranking.target_ids[pos],
            score=float(scores[pos]) if math.isfinite(scores[pos]) else None,
            distance_sum=float(ranking.distance_sum[pos]),
            evidence=[
                Evidence(entity=ranking.input_ids[idx], distance=float(dist))
                for idx, dist in zip(
                    ranking.evidence_idx[pos], ranking.evidence_dist[pos], strict=True
                )
            ],
        )
        for pos in range(count)
    ]
    return RankingResult(
        label=_label(target, source),
        target_category=target,
        valid_inputs=list(ranking.input_ids),
        total=len(ranking),
        items=items,
    )


def ranking_to_csv(result: RankingResult) -> str:
    """CSV in the same layout the original app downloaded: entity, score, evidence."""
    buffer = io.StringIO()
    writer = csv.writer(buffer)
    writer.writerow(["rank", result.target_category.value.capitalize(), "score", "evidence"])
    for item in result.items:
        score = "Inf" if item.score is None else f"{item.score:.3e}"
        evidence = ", ".join(f"{e.entity}:{round(e.distance, 5)}" for e in item.evidence)
        writer.writerow([item.rank, item.entity, score, evidence])
    return buffer.getvalue()


@lru_cache
def get_service() -> OmintService:
    """Process-wide service backed by the dataset in ``OMINT_DATA_DIR`` (loaded once)."""
    return OmintService(load_network(get_settings().data_dir))
