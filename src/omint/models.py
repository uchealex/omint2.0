"""Domain and transport models shared by the service, REST API, MCP server and CLI."""

from __future__ import annotations

from enum import StrEnum

from pydantic import BaseModel, ConfigDict, Field, field_validator

from omint.geometry import DistanceFormula


class OmicCategory(StrEnum):
    LIPID = "lipid"
    PROTEIN = "protein"
    METABOLITE = "metabolite"

    @property
    def plural(self) -> str:
        return f"{self.value}s"

    @property
    def id_namespace(self) -> str:
        return _ID_NAMESPACES[self]


_ID_NAMESPACES = {
    OmicCategory.LIPID: "SwissLipids ID, e.g. SLM:000000347",
    OmicCategory.PROTEIN: "UniProt accession, e.g. P51569",
    OmicCategory.METABOLITE: "PubChem CID with prefix, e.g. pubchem:863",
}

# Order of target categories for each input category (same order as the original app).
TARGETS: dict[OmicCategory, tuple[OmicCategory, OmicCategory]] = {
    OmicCategory.PROTEIN: (OmicCategory.LIPID, OmicCategory.METABOLITE),
    OmicCategory.LIPID: (OmicCategory.PROTEIN, OmicCategory.METABOLITE),
    OmicCategory.METABOLITE: (OmicCategory.PROTEIN, OmicCategory.LIPID),
}


def parse_ids(raw: str) -> list[str]:
    """Split a comma-separated string into trimmed, de-duplicated IDs (order preserved)."""
    return list(dict.fromkeys(part.strip() for part in raw.split(",") if part.strip()))


class AnalysisRequest(BaseModel):
    """Rank the two other omic layers by their proximity to a list of input entities."""

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "omic_type": "protein",
                    "ids": [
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
                    "tissues": ["heart muscle"],
                    "n": 3,
                    "limit": 20,
                }
            ]
        }
    )

    omic_type: OmicCategory = Field(description="Category of the input IDs.")
    ids: list[str] = Field(min_length=1, max_length=5000, description="Input entity IDs.")
    tissues: list[str] = Field(
        default_factory=list,
        description="Restrict proteins (input or target) to those found in any of these tissues. "
        "Empty means no tissue filter.",
    )
    n: int = Field(
        default=3,
        ge=1,
        description="Number of smallest input distances summed per target entity. "
        "Clamped to the number of valid inputs.",
    )
    limit: int | None = Field(
        default=100, ge=1, description="Maximum ranked entities returned per target; null for all."
    )
    formula: DistanceFormula = Field(
        default=DistanceFormula.STABLE,
        description="'stable' (recommended) or 'legacy' (bit-for-bit the original R app).",
    )

    @field_validator("ids", "tissues")
    @classmethod
    def _dedupe(cls, values: list[str]) -> list[str]:
        return list(dict.fromkeys(v.strip() for v in values if v.strip()))


class Evidence(BaseModel):
    entity: str
    distance: float


class RankedEntity(BaseModel):
    rank: int = Field(description="1-based position in the ranking.")
    entity: str
    score: float | None = Field(
        description="1 / distance_sum. Null when distance_sum is 0 (an exact coincidence)."
    )
    distance_sum: float
    evidence: list[Evidence] = Field(description="The n closest input entities and distances.")


class RankingResult(BaseModel):
    label: str = Field(description="Human readable name, e.g. 'Lipids (Proteins)'.")
    target_category: OmicCategory
    valid_inputs: list[str] = Field(description="Input IDs that took part in the ranking.")
    total: int = Field(description="Number of ranked target entities before applying limit.")
    items: list[RankedEntity]


class AnalysisResult(BaseModel):
    omic_type: OmicCategory
    tissues: list[str]
    n_requested: int
    n_used: int
    formula: DistanceFormula
    not_in_network: list[str] = Field(description="Input IDs absent from the network.")
    excluded_by_tissue: list[str] = Field(
        description="Input protein IDs removed because they are not in the selected tissues."
    )
    results: list[RankingResult]
    warnings: list[str] = Field(default_factory=list)


class EntityLookup(BaseModel):
    category: OmicCategory
    found: list[str]
    not_found: list[str]
