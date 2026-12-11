"""Command line interface: ``omint serve | mcp | rank | tissues``."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated

import typer

from omint.geometry import DistanceFormula
from omint.models import AnalysisRequest, OmicCategory, parse_ids
from omint.service import get_service, ranking_to_csv

app = typer.Typer(help="Omint: multi-omics integration via hyperbolic network distances.")


@app.command()
def serve(
    host: Annotated[str, typer.Option(envvar="OMINT_HOST")] = "127.0.0.1",
    # PORT is set by hosting platforms such as Render.
    port: Annotated[int, typer.Option(envvar=["OMINT_PORT", "PORT"])] = 8000,
    workers: int = 1,
    reload: bool = False,
) -> None:
    """Run the REST API (with the MCP endpoint mounted at /mcp/)."""
    import uvicorn

    uvicorn.run(
        "omint.api.app:create_app",
        factory=True,
        host=host,
        port=port,
        workers=workers,
        reload=reload,
        log_config=None,
        access_log=False,  # requests are logged by the app's middleware
    )


@app.command()
def mcp() -> None:
    """Run the MCP server over stdio (for Claude Desktop / Claude Code)."""
    from omint.logging_config import configure_logging
    from omint.mcp_server import main

    configure_logging("WARNING")
    main()


@app.command()
def tissues() -> None:
    """Print the available tissue locations."""
    for tissue in get_service().list_tissues():
        typer.echo(tissue)


@app.command()
def rank(
    omic_type: Annotated[OmicCategory, typer.Argument(help="Omic type of the input IDs.")],
    ids: Annotated[str, typer.Argument(help="Comma-separated input IDs.")],
    tissue: Annotated[
        list[str] | None, typer.Option("--tissue", "-t", help="Repeat for several tissues.")
    ] = None,
    n: Annotated[int, typer.Option(min=1)] = 3,
    limit: Annotated[int, typer.Option(min=1)] = 10,
    formula: DistanceFormula = DistanceFormula.STABLE,
    out_dir: Annotated[
        Path | None, typer.Option(help="Write full rankings as CSV files to this directory.")
    ] = None,
) -> None:
    """Rank the other two omic layers by proximity to the input IDs."""
    request = AnalysisRequest(
        omic_type=omic_type,
        ids=parse_ids(ids),
        tissues=tissue or [],
        n=n,
        limit=None if out_dir else limit,
        formula=formula,
    )
    result = get_service().analyze(request)

    for warning in result.warnings:
        typer.secho(f"warning: {warning}", fg=typer.colors.YELLOW, err=True)
    if result.not_in_network:
        typer.secho(f"not in network: {', '.join(result.not_in_network)}", err=True)
    if result.excluded_by_tissue:
        typer.secho(f"excluded by tissue: {', '.join(result.excluded_by_tissue)}", err=True)

    for ranking in result.results:
        typer.secho(
            f"\n{ranking.label} — {ranking.total} ranked, {len(ranking.valid_inputs)} valid inputs",
            bold=True,
        )
        for item in ranking.items[:limit]:
            score = "inf" if item.score is None else f"{item.score:.3e}"
            typer.echo(f"{item.rank:>4}  {item.entity:<20} {score}")
        if out_dir:
            out_dir.mkdir(parents=True, exist_ok=True)
            path = out_dir / f"{ranking.target_category.plural}_from_{omic_type.plural}.csv"
            path.write_text(ranking_to_csv(ranking))
            typer.echo(f"wrote {path}")
