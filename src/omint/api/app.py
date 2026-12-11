"""FastAPI application factory."""

from __future__ import annotations

import logging
import time
import uuid
from collections.abc import AsyncIterator, Awaitable, Callable
from contextlib import AsyncExitStack, asynccontextmanager
from importlib.metadata import version
from pathlib import Path

from fastapi import FastAPI, Request, Response
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse, JSONResponse
from mcp.server.transport_security import TransportSecuritySettings

from omint.api.routes import router
from omint.config import Settings, get_settings
from omint.exceptions import OmintError, UnknownTissueError
from omint.logging_config import configure_logging
from omint.mcp_server import build_mcp
from omint.service import OmintService, get_service

logger = logging.getLogger(__name__)

STATIC_DIR = Path(__file__).resolve().parent.parent / "static"


def create_app(settings: Settings | None = None, service: OmintService | None = None) -> FastAPI:
    settings = settings or get_settings()
    configure_logging(settings.log_level, json_logs=settings.log_json)

    def provide_service() -> OmintService:
        return service or get_service()

    mcp = build_mcp(provide_service) if settings.mount_mcp else None
    mcp_app = (
        mcp.streamable_http_app(
            streamable_http_path="/",
            stateless_http=True,
            json_response=True,
            transport_security=TransportSecuritySettings(
                enable_dns_rebinding_protection=bool(settings.mcp_allowed_hosts),
                allowed_hosts=settings.mcp_allowed_hosts,
                allowed_origins=settings.mcp_allowed_origins,
            ),
        )
        if mcp
        else None
    )

    @asynccontextmanager
    async def lifespan(app: FastAPI) -> AsyncIterator[None]:
        # Load (and validate) the dataset at startup so a bad deployment fails fast.
        app.state.service = provide_service()
        logger.info("Omint ready: %s", app.state.service.network.summary())
        async with AsyncExitStack() as stack:
            if mcp is not None:
                await stack.enter_async_context(mcp.session_manager.run())
            yield

    app = FastAPI(
        title="Omint API",
        version=version("omint"),
        summary="Multi-omics integration on the lipid–metabolite–protein network.",
        description=(
            "Rank lipids, proteins and metabolites by their hyperbolic distance to an input "
            "list of one omic type. An MCP endpoint for LLM agents is served at `/mcp/`."
        ),
        lifespan=lifespan,
    )
    app.add_middleware(
        CORSMiddleware,
        allow_origins=settings.cors_origins,
        allow_methods=["GET", "POST"],
        allow_headers=["*"],
        expose_headers=["X-Request-ID", "Mcp-Session-Id"],
    )

    @app.middleware("http")
    async def request_context(
        request: Request, call_next: Callable[[Request], Awaitable[Response]]
    ) -> Response:
        request_id = request.headers.get("X-Request-ID") or uuid.uuid4().hex
        started = time.perf_counter()
        response = await call_next(request)
        elapsed_ms = (time.perf_counter() - started) * 1000
        response.headers["X-Request-ID"] = request_id
        response.headers["Server-Timing"] = f"app;dur={elapsed_ms:.1f}"
        logger.info(
            "%s %s -> %d (%.1fms) rid=%s",
            request.method,
            request.url.path,
            response.status_code,
            elapsed_ms,
            request_id,
        )
        return response

    @app.exception_handler(UnknownTissueError)
    async def unknown_tissue(_: Request, exc: UnknownTissueError) -> JSONResponse:
        return JSONResponse(
            status_code=422, content={"detail": str(exc), "unknown_tissues": exc.tissues}
        )

    @app.exception_handler(OmintError)
    async def omint_error(_: Request, exc: OmintError) -> JSONResponse:
        return JSONResponse(status_code=400, content={"detail": str(exc)})

    app.include_router(router)

    @app.get("/", include_in_schema=False)
    async def index() -> FileResponse:
        return FileResponse(STATIC_DIR / "index.html")

    if mcp_app is not None:
        app.mount("/mcp", mcp_app)

    return app
