# ---- build: resolve and install dependencies with uv into a virtualenv ----
FROM python:3.12-slim AS builder
COPY --from=ghcr.io/astral-sh/uv:0.13 /uv /bin/uv
ENV UV_COMPILE_BYTECODE=1 UV_LINK_MODE=copy UV_PYTHON_DOWNLOADS=never UV_NO_CACHE=1 \
    UV_HTTP_TIMEOUT=300
WORKDIR /app

# Dependencies first (cached layer), then the project itself.
COPY pyproject.toml uv.lock README.md ./
RUN uv sync --frozen --no-dev --no-install-project
COPY src ./src
RUN uv sync --frozen --no-dev --no-editable

# ---- runtime: slim image, non-root, only the venv and data ----
FROM python:3.12-slim AS runtime
LABEL org.opencontainers.image.title="omint" \
      org.opencontainers.image.description="Omint multi-omics integration: REST API + MCP server"

RUN groupadd --system omint && useradd --system --gid omint --home /app omint
WORKDIR /app
COPY --from=builder /app/.venv /app/.venv
COPY data ./data

ENV PATH="/app/.venv/bin:$PATH" \
    PYTHONUNBUFFERED=1 \
    OMINT_DATA_DIR=/app/data \
    OMINT_LOG_JSON=true \
    OMINT_HOST=0.0.0.0

USER omint
# Listens on $PORT when set (Render, Heroku-style platforms), otherwise 8000.
EXPOSE 8000
HEALTHCHECK --interval=30s --timeout=5s --start-period=20s --retries=3 \
    CMD python -c "import os,sys,urllib.request; port = os.environ.get('PORT', '8000'); sys.exit(urllib.request.urlopen(f'http://127.0.0.1:{port}/health').status != 200)"

ENTRYPOINT ["omint"]
CMD ["serve"]
