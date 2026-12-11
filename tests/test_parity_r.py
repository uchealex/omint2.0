"""Parity with the original R/Shiny implementation (legacy/app.R).

Golden files come from ``scripts/generate_r_golden.R``, which runs the R ranking code
verbatim on the bundled dataset. With ``formula="legacy"`` the Python port must reproduce
every score (R rounds to 5 decimals), every evidence entry, and the ranking order.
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

    ours = {item.entity: item for item in result.items}
    assert set(ours) == set(expected["entity"])
    for row in expected.itertuples():
        item = ours[row.entity]
        assert item.score is not None
        assert round(item.score, 5) == pytest.approx(row.score, abs=1e-12), row.entity
        got = [(e.entity, round(e.distance, 5)) for e in item.evidence]
        want = parse_evidence(row.evidence)
        assert [g[0] for g in got] == [w[0] for w in want], row.entity
        assert [g[1] for g in got] == pytest.approx([w[1] for w in want], abs=1e-9)

    # R sorts by the score rounded to 5 decimals; ours sorts by the exact value, so the
    # rounded scores must be non-increasing and agree with R position by position.
    rounded = [round(item.score or float("inf"), 5) for item in result.items]
    assert rounded == sorted(rounded, reverse=True)
    assert rounded == pytest.approx(expected["score"].tolist(), abs=1e-12)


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
