from __future__ import annotations

import csv
import io

import numpy as np
import pytest
from pydantic import ValidationError

from omint.data import Network, NodeSet
from omint.exceptions import UnknownTissueError
from omint.models import AnalysisRequest, OmicCategory, parse_ids
from omint.service import OmintService, ranking_to_csv


def test_parse_ids_trims_and_dedupes() -> None:
    assert parse_ids(" A, B ,A,,C ") == ["A", "B", "C"]


def test_request_dedupes_ids() -> None:
    req = AnalysisRequest(omic_type="protein", ids=["P1", " P1", "P2", ""])
    assert req.ids == ["P1", "P2"]


def test_request_rejects_bad_n() -> None:
    with pytest.raises(ValidationError):
        AnalysisRequest(omic_type="protein", ids=["P1"], n=0)


def test_protein_input_targets_lipids_then_metabolites(tiny_service: OmintService) -> None:
    result = tiny_service.analyze(AnalysisRequest(omic_type="protein", ids=["P1", "P2"], n=2))
    assert [r.target_category for r in result.results] == [
        OmicCategory.LIPID,
        OmicCategory.METABOLITE,
    ]
    assert [r.label for r in result.results] == ["Lipids (Proteins)", "Metabolites (Proteins)"]
    lipids = result.results[0]
    assert [i.entity for i in lipids.items] == ["L2", "L1", "L3"]
    assert lipids.items[0].rank == 1
    assert lipids.items[0].score == pytest.approx(1 / 2.5)
    assert [e.entity for e in lipids.items[0].evidence] == ["P1", "P2"]
    assert result.warnings == []


def test_tissue_filter_applies_to_input_proteins(tiny_service: OmintService) -> None:
    result = tiny_service.analyze(
        AnalysisRequest(omic_type="protein", ids=["P1", "P3", "NOPE"], tissues=["liver"])
    )
    assert result.not_in_network == ["NOPE"]
    assert result.excluded_by_tissue == ["P3"]
    assert result.results[0].valid_inputs == ["P1"]
    assert result.n_used == 1
    assert "exceeds" in result.warnings[0]


def test_tissue_filter_applies_to_target_proteins(tiny_service: OmintService) -> None:
    result = tiny_service.analyze(
        AnalysisRequest(omic_type="lipid", ids=["L1"], tissues=["heart muscle"], n=1)
    )
    proteins = result.results[0]
    assert proteins.target_category is OmicCategory.PROTEIN
    assert [i.entity for i in proteins.items] == ["P3"]
    assert proteins.total == 1


def test_multiple_tissues_are_a_union(tiny_service: OmintService) -> None:
    result = tiny_service.analyze(
        AnalysisRequest(omic_type="metabolite", ids=["M1"], tissues=["liver", "heart muscle"])
    )
    assert {i.entity for i in result.results[0].items} == {"P1", "P2", "P3"}


def test_unknown_tissue_raises(tiny_service: OmintService) -> None:
    with pytest.raises(UnknownTissueError, match="atlantis"):
        tiny_service.analyze(AnalysisRequest(omic_type="lipid", ids=["L1"], tissues=["atlantis"]))


def test_no_valid_inputs_warns(tiny_service: OmintService) -> None:
    result = tiny_service.analyze(AnalysisRequest(omic_type="lipid", ids=["X"]))
    assert all(r.total == 0 for r in result.results)
    assert "None of the input IDs" in result.warnings[0]


def test_limit_truncates_but_reports_total(tiny_service: OmintService) -> None:
    result = tiny_service.analyze(AnalysisRequest(omic_type="protein", ids=["P1"], limit=1))
    assert len(result.results[0].items) == 1
    assert result.results[0].total == 3


def test_infinite_score_serialises_as_null() -> None:
    def nodes(ids: tuple[str, ...], r: float) -> NodeSet:
        return NodeSet(ids=ids, r=np.full(len(ids), r), theta=np.zeros(len(ids)))

    network = Network(
        nodes={
            OmicCategory.LIPID: nodes(("L",), 2.0),
            OmicCategory.PROTEIN: nodes(("P",), 2.0),  # same point as L
            OmicCategory.METABOLITE: nodes(("M",), 3.0),
        },
        tissue_proteins={},
    )
    result = OmintService(network).analyze(AnalysisRequest(omic_type="lipid", ids=["L"]))
    item = result.results[0].items[0]
    assert item.entity == "P"
    assert item.score is None
    assert item.distance_sum == 0.0
    assert '"score":null' in result.model_dump_json()


def test_lookup(tiny_service: OmintService) -> None:
    found = tiny_service.lookup(OmicCategory.LIPID, ["L1", "P1", "L1"])
    assert found.found == ["L1"]
    assert found.not_found == ["P1"]


def test_csv_export(tiny_service: OmintService) -> None:
    result = tiny_service.analyze(AnalysisRequest(omic_type="protein", ids=["P1", "P2"], n=2))
    rows = list(csv.reader(io.StringIO(ranking_to_csv(result.results[0]))))
    assert rows[0] == ["rank", "Lipid", "score", "evidence"]
    assert rows[1] == ["1", "L2", "4.000e-01", "P1:0.5, P2:2.0"]


def test_tissues_sorted(tiny_service: OmintService) -> None:
    assert tiny_service.list_tissues() == ["brain", "heart muscle", "liver"]
