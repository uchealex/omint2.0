"""Parity with the original R/Shiny implementation (legacy/app.R).

Golden files come from ``scripts/generate_r_golden.R``, which runs the R ranking code
verbatim on the bundled dataset. With ``formula="legacy"`` the Python port must reproduce
every score and evidence distance (within R's 5-decimal rounding and the legacy formula's
own floating-point error), every evidence entity, and the ranking order.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from omint.geometry import DistanceFormula
from omint.models import AnalysisRequest, OmicCategory
from omint.service import OmintService

GOLDEN = Path(__file__).parent / "fixtures" / "r_golden"

SCENARIOS = {
    "protein_heart_muscle": dict(
        omic_type="protein",
        ids=[
            "P51569",
            "Q60612",
            "P35951",
            "Q61009",
            "P08226",
            "O14649",
            "Q9QUK6",
            "P06804",
            "P16671",
            "P14901",
        ],
        tissues=["heart muscle"],
        n=2,
    ),
    "lipid_liver": dict(
        omic_type="lipid",
        ids=["SLM:000000347", "SLM:000000505", "SLM:000000795"],
        tissues=["liver"],
        n=2,
    ),
    "metabolite_kidney_lung": dict(
        omic_type="metabolite",
        ids=["pubchem:863", "pubchem:87642", "pubchem:171548"],
        tissues=["kidney", "lung"],
        n=3,
    ),
}

CASES = [
    (scenario, target)
    for scenario, params in SCENARIOS.items()
    for target in OmicCategory
    if target.value != params["omic_type"]
]


def parse_evidence(text: str) -> list[tuple[str, float]]:
    pairs = []
    for chunk in text.split(", "):
        entity, _, distance = chunk.rpartition(":")
        pairs.append((entity, float(distance)))
    return pairs


@pytest.mark.integration
@pytest.mark.parametrize(("scenario", "target"), CASES, ids=[f"{s}->{t}" for s, t in CASES])
def test_legacy_formula_matches_r(
    full_service: OmintService, scenario: str, target: OmicCategory
) -> None:
    expected = pd.read_csv(GOLDEN / f"{scenario}__{target.value}.csv")
    request = AnalysisRequest(**SCENARIOS[scenario], limit=None, formula=DistanceFormula.LEGACY)
    result = next(r for r in full_service.analyze(request).results if r.target_category is target)
    assert result.total == len(expected)

    # R prints values rounded to 5 decimals, and the legacy formula itself is only accurate to
    # ~2.6e-4 on this data (catastrophic cancellation; see test_geometry), so different math
    # libraries (CPU/OS/SIMD path) legitimately disagree at that level. Tolerances cover both;
    # scores = 1/sum are ~2,500x less sensitive than the summed distances.
    dist_tol = 5e-4
    score_tol = 0.5e-5 + 1e-6

    ours = {item.entity: item for item in result.items}
    assert set(ours) == set(expected["entity"])
    for row in expected.itertuples():
        item = ours[row.entity]
        assert item.score is not None
        assert item.score == pytest.approx(row.score, abs=score_tol), row.entity
        want = parse_evidence(row.evidence)
        assert [e.entity for e in item.evidence] == [w[0] for w in want], row.entity
        assert [e.distance for e in item.evidence] == pytest.approx(
            [w[1] for w in want], abs=dist_tol
        ), row.entity

    # R sorts by the rounded score, ours by the exact one: position by position the scores
    # must agree with R's sorted column, and ours must be non-increasing.
    scores = [item.score or float("inf") for item in result.items]
    assert scores == sorted(scores, reverse=True)
    assert scores == pytest.approx(expected["score"].tolist(), abs=score_tol)


@pytest.mark.integration
def test_stable_formula_close_to_legacy_on_real_data(full_service: OmintService) -> None:
    """On the real embedding the two formulas give near-identical top hits."""
    params = SCENARIOS["lipid_liver"]
    legacy, stable = (
        full_service.analyze(AnalysisRequest(**params, limit=20, formula=f))
        for f in DistanceFormula
    )
    for a, b in zip(legacy.results, stable.results, strict=True):
        overlap = {i.entity for i in a.items} & {i.entity for i in b.items}
        assert len(overlap) >= 18
