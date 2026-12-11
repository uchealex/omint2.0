"""Model Context Protocol server exposing Omint to LLM agents (Claude Desktop, Claude Code, …).

Run over stdio with ``omint mcp`` or reach it over Streamable HTTP at ``/mcp`` on the API.
"""

from __future__ import annotations

from collections.abc import Callable
from importlib.metadata import version
from typing import Annotated

from mcp.server.mcpserver import MCPServer
from mcp.server.mcpserver.exceptions import ToolError
from pydantic import Field

from omint.exceptions import OmintError
from omint.geometry import DistanceFormula
from omint.models import AnalysisRequest, AnalysisResult, EntityLookup, OmicCategory
from omint.service import OmintService, get_service

INSTRUCTIONS = """\
Omint ranks lipids, proteins and metabolites by their proximity to a user-supplied list of
one omic type in a hyperbolic embedding of the lipid–metabolite–protein network
(Anyaegbunam et al., Biomolecules 2025, doi:10.3390/biom15040484).

Typical workflow: optionally call `list_tissues` to pick valid tissue names, call
`lookup_entities` to check which IDs exist in the network, then call `rank_omics`.
ID formats: proteins = UniProt accessions (P51569), lipids = SwissLipids (SLM:000000347),
metabolites = PubChem with prefix (pubchem:863). Higher score = closer to the input set.
"""


def build_mcp(service_provider: Callable[[], OmintService] = get_service) -> MCPServer:
    mcp = MCPServer("omint", instructions=INSTRUCTIONS, version=version("omint"))

    @mcp.tool()
    def list_tissues() -> list[str]:
        """List tissue locations that can be used to restrict proteins in `rank_omics`."""
        return service_provider().list_tissues()

    @mcp.tool()
    def lookup_entities(
        category: Annotated[OmicCategory, Field(description="Omic type of the IDs.")],
        ids: Annotated[list[str], Field(description="IDs to check.", min_length=1)],
    ) -> EntityLookup:
        """Check which IDs are present in the Omint network."""
        return service_provider().lookup(category, ids)

    @mcp.tool()
    def rank_omics(
        omic_type: Annotated[OmicCategory, Field(description="Omic type of the input IDs.")],
        ids: Annotated[list[str], Field(description="Input entity IDs.", min_length=1)],
        tissues: Annotated[
            list[str] | None,
            Field(description="Restrict proteins to these tissues (see list_tissues)."),
        ] = None,
        n: Annotated[int, Field(ge=1, description="Nearest input entities summed per target.")] = 3,
        limit: Annotated[
            int, Field(ge=1, le=500, description="Top entities returned per target.")
        ] = 25,
        formula: DistanceFormula = DistanceFormula.STABLE,
    ) -> AnalysisResult:
        """Rank the two other omic layers by proximity to the input entities.

        Returns one ranking per target omic type, each with the evidence (closest input
        entities and their hyperbolic distances) behind every score.
        """
        request = AnalysisRequest(
            omic_type=omic_type,
            ids=ids,
            tissues=tissues or [],
            n=n,
            limit=limit,
            formula=formula,
        )
        try:
            return service_provider().analyze(request)
        except OmintError as exc:
            # Expected, user-correctable errors go back to the model verbatim.
            raise ToolError(str(exc)) from exc

    @mcp.resource("omint://network/summary", mime_type="application/json")
    def network_summary() -> dict[str, int]:
        """Number of nodes per omic type and number of tissues in the network."""
        return service_provider().network.summary()

    @mcp.prompt()
    def interpret_ranking(omic_type: str, ids: str, tissue: str = "") -> str:
        """Prompt template: run Omint for a list of IDs and interpret the top hits."""
        where = f" restricted to the tissue '{tissue}'" if tissue else ""
        return (
            f"Use the rank_omics tool with omic_type='{omic_type}' and ids={ids}{where}. "
            "Summarise the top 10 entities of each ranking, which input entities drive "
            "them (evidence), and any biologically plausible links worth validating. "
            "Mention input IDs that were not found in the network."
        )

    return mcp


def main() -> None:
    build_mcp().run(transport="stdio")
