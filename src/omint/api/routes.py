"""REST endpoints (v1)."""

from __future__ import annotations

from datetime import date
from importlib.metadata import version
from typing import Annotated, Any

from fastapi import APIRouter, Depends, HTTPException, Request
from fastapi.responses import PlainTextResponse
from pydantic import BaseModel, Field

from omint.models import AnalysisRequest, AnalysisResult, EntityLookup, OmicCategory
from omint.service import OmintService, ranking_to_csv

router = APIRouter()


def service_dep(request: Request) -> OmintService:
    service: OmintService = request.app.state.service
    return service


ServiceDep = Annotated[OmintService, Depends(service_dep)]


class LookupRequest(BaseModel):
    category: OmicCategory
    ids: list[str] = Field(min_length=1, max_length=5000)


@router.get("/health", tags=["ops"])
def health(service: ServiceDep) -> dict[str, Any]:
    return {"status": "ok", "version": version("omint"), "network": service.network.summary()}


@router.get("/v1/tissues", tags=["network"])
def list_tissues(service: ServiceDep) -> list[str]:
    """Tissue locations available for filtering proteins."""
    return service.list_tissues()


@router.post("/v1/entities/lookup", tags=["network"])
def lookup_entities(body: LookupRequest, service: ServiceDep) -> EntityLookup:
    """Report which IDs of a category exist in the network."""
    return service.lookup(body.category, body.ids)


@router.post("/v1/rank", tags=["ranking"])
def rank(body: AnalysisRequest, service: ServiceDep) -> AnalysisResult:
    """Rank the two other omic layers by hyperbolic proximity to the input IDs."""
    return service.analyze(body)


@router.post(
    "/v1/rank/{target}/csv",
    tags=["ranking"],
    response_class=PlainTextResponse,
    responses={200: {"content": {"text/csv": {}}}},
)
def rank_csv(target: OmicCategory, body: AnalysisRequest, service: ServiceDep) -> PlainTextResponse:
    """Same as `/v1/rank`, returning one target ranking as a CSV download."""
    result = service.analyze(body)
    match = next((r for r in result.results if r.target_category is target), None)
    if match is None:
        raise HTTPException(
            status_code=422,
            detail=f"'{target.value}' is the input omic type; choose one of the other two.",
        )
    filename = f"omint_{match.target_category.plural}_from_{body.omic_type.plural}_{date.today()}"
    return PlainTextResponse(
        ranking_to_csv(match),
        media_type="text/csv",
        headers={"Content-Disposition": f'attachment; filename="{filename}.csv"'},
    )
