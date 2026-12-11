from __future__ import annotations

from pathlib import Path

import pytest
from typer.testing import CliRunner

from omint import cli
from omint.service import OmintService

runner = CliRunner()


@pytest.fixture(autouse=True)
def _use_tiny_service(monkeypatch: pytest.MonkeyPatch, tiny_service: OmintService) -> None:
    monkeypatch.setattr(cli, "get_service", lambda: tiny_service)


def test_tissues() -> None:
    result = runner.invoke(cli.app, ["tissues"])
    assert result.exit_code == 0
    assert result.stdout.split("\n")[:3] == ["brain", "heart muscle", "liver"]


def test_rank_prints_rankings() -> None:
    result = runner.invoke(cli.app, ["rank", "protein", "P1, P2, ZZZ", "--n", "2"])
    assert result.exit_code == 0, result.output
    assert "Lipids (Proteins)" in result.stdout
    assert "Metabolites (Proteins)" in result.stdout
    assert "not in network: ZZZ" in result.output


def test_rank_writes_csv(tmp_path: Path) -> None:
    result = runner.invoke(
        cli.app, ["rank", "lipid", "L1", "--tissue", "liver", "--out-dir", str(tmp_path)]
    )
    assert result.exit_code == 0, result.output
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "metabolites_from_lipids.csv",
        "proteins_from_lipids.csv",
    ]
    assert "warning: n=3 exceeds" in result.output


def test_rejects_unknown_omic_type() -> None:
    result = runner.invoke(cli.app, ["rank", "gene", "X"])
    assert result.exit_code != 0
