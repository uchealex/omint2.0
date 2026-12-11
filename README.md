# Omint 2.0: multi-omics integration as an API and MCP server

[![CI](https://github.com/uchealex/omint2.0/actions/workflows/ci.yml/badge.svg)](https://github.com/uchealex/omint2.0/actions/workflows/ci.yml)
![Python](https://img.shields.io/badge/python-3.11%E2%80%933.13-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)
![Tests](https://img.shields.io/badge/tests-80%20passing-brightgreen)
![Coverage](https://img.shields.io/badge/coverage-97%25-brightgreen)

Omint ranks **lipids, proteins and metabolites** by how close they sit to a list of entities
of one omic type. It measures closeness in a **hyperbolic embedding** of the
lipid–metabolite–protein network that I built and published in
[Anyaegbunam *et al.*, *Biomolecules* 2025](https://doi.org/10.3390/biom15040484).

[![Live demo](https://img.shields.io/badge/Live%20demo-Open%20Omint-46E3B7?style=for-the-badge&logo=render&logoColor=white)](https://omint2-0.onrender.com)
[![API docs](https://img.shields.io/badge/API%20docs-Swagger-85EA2D?style=for-the-badge&logo=swagger&logoColor=black)](https://omint2-0.onrender.com/docs)

Try it at **[omint2-0.onrender.com](https://omint2-0.onrender.com)**. AI assistants can connect
to the MCP endpoint at `https://omint2-0.onrender.com/mcp/`.
<br><sub>Hosted on Render's free plan: after a period without visits, the first request takes
about a minute while the service wakes up.</sub>

I first released Omint as an R/Shiny app alongside the paper. Omint 2.0 is my rewrite of it
as a production-grade Python service. Researchers can still use it through a web page, and
now also from scripts, pipelines and AI assistants such as Claude. The original R code is
kept in [`legacy/app.R`](legacy/app.R) for reference.

## What's new in Omint 2.0

| | Omint 1 (R/Shiny) | Omint 2.0 |
|---|---|---|
| **Interfaces** | Shiny web page only | REST API with OpenAPI docs, MCP server for AI agents, command-line tool, and a lightweight web UI |
| **AI integration** | none | Claude (or any MCP client) can rank omics, look up IDs and list tissues as tools |
| **Speed** | nested `for` loops in R | vectorised NumPy over the whole distance matrix: about 10 ms for a typical request |
| **Accuracy** | law of cosines loses precision for close nodes | numerically stable distance formula, accurate to about 1e-15 |
| **Input feedback** | unknown IDs dropped silently; `n` too large gives `NA` scores | reports IDs not in the network or removed by the tissue filter; caps `n` and warns |
| **Results** | table and CSV download | structured JSON with per-hit evidence, CSV export, and an optional result limit |
| **Data handling** | hard-coded absolute paths, CSV re-read on every click | validated once at startup; location set by environment variable |
| **Quality** | no tests | 80 tests (97% coverage), strict type checking, linting, and parity tests against the R code |
| **Deployment** | open RStudio and click "Run App" | Docker image (non-root, health-checked), docker-compose, GitHub Actions CI |

### New features in detail

- **REST API.** Five versioned endpoints (`/v1/...`) with request validation, clear error
  messages, request IDs and timing headers. Interactive documentation lives at `/docs`.
- **MCP server.** Omint is a [Model Context Protocol](https://modelcontextprotocol.io) server,
  so I can ask Claude something like *"Which lipids are closest to O14649 and P16671 in heart
  muscle, and why?"* and it calls Omint directly. It runs over stdio for Claude Desktop, or
  over HTTP at `/mcp/` from the same container as the API.
- **Command-line tool.** `omint rank`, `omint tissues`, `omint serve` and `omint mcp` make
  Omint usable in shell scripts and batch pipelines, including full CSV export.
- **Evidence for every hit.** Each ranked entity lists the input entities that produced its
  score and their distances, so every result can be traced back.
- **Stable distance formula.** I found that the original formula subtracts two numbers around
  10¹⁶ at the radii used in my network, which wipes out precision for nearby nodes: two nodes
  0.87 apart could come out at distance 0. Omint 2.0 uses an algebraically identical form
  that avoids this. The original formula is still available (`formula="legacy"`) to
  reproduce the published results exactly.
- **Input diagnostics.** The response lists IDs that are not in the network
  (`not_in_network`) and proteins removed by the tissue filter (`excluded_by_tissue`). When
  `n` exceeds the number of usable inputs, Omint caps it and returns a warning instead of
  `NA` scores.
- **Multiple tissues.** Selecting several tissues keeps proteins found in any of them, for
  both input and ranked proteins.
- **Verified against the original.** An R script runs my original ranking code on three
  scenarios. The test suite checks that Omint 2.0 matches every score, every evidence entry and
  the ranking order across about 18,000 rows.
- **Production setup.** Configuration through environment variables, structured JSON logs,
  a small non-root Docker image with a health check, and CI that lints, type-checks, tests
  on Python 3.11 to 3.13 and smoke-tests the container.

---

## Contents
- [Quick start](#quick-start)
- [How the ranking works](#how-the-ranking-works)
- [REST API](#rest-api)
- [MCP server (use Omint from Claude)](#mcp-server-use-omint-from-claude)
- [CLI](#cli)
- [Architecture](#architecture)
- [Testing and R parity](#testing-and-r-parity)
- [Fixes to the R version](#fixes-to-the-r-version)
- [Configuration](#configuration)
- [License](#license)
- [Citation](#citation)

## Quick start

**Docker** (no local Python needed):

```bash
docker compose up --build
# Web UI:     http://localhost:8000
# API docs:   http://localhost:8000/docs
# MCP:        http://localhost:8000/mcp/
```

**Deploy your own** on Render's free plan. This is how I host the live demo:

1. In the [Render dashboard](https://dashboard.render.com), choose **New + → Web Service**.
2. Connect your GitHub fork, or paste `https://github.com/uchealex/omint2.0` under
   **Public Git Repository**.
3. Set **Language** to **Docker**, **Branch** to `main`, and **Instance Type** to **Free**.
   Leave Root Directory empty and keep the default Dockerfile path.
4. Under **Advanced**, set **Health Check Path** to `/health`. Optionally add
   `OMINT_LOG_JSON=true` for structured logs.
5. Click **Deploy Web Service**. The first build takes a few minutes.

No other configuration is needed: Omint listens on the port Render assigns (`PORT`) and
allows its `*.onrender.com` address on the MCP endpoint automatically.

**Local development** with [uv](https://docs.astral.sh/uv/):

```bash
uv sync                 # create .venv with runtime + dev dependencies
make test               # run the test suite
make serve              # API with auto-reload on http://127.0.0.1:8000
```

## How the ranking works

Every node of the network has polar coordinates `(r, θ)` in the hyperbolic plane. For an
input list of one omic type (for example proteins), Omint scores every entity of the two
other types (lipids and metabolites):

1. **Filter.** Keep the input IDs that exist in the network. If tissues are selected, keep only
   proteins (input *or* target) expressed in at least one of those tissues.
2. **Distance.** Compute the hyperbolic distance from each target to each valid input:

   `sinh²(d/2) = sinh²((r₁ − r₂)/2) + sinh r₁ sinh r₂ sin²(Δθ/2)`

   This is the hyperbolic law of cosines rewritten so it stays accurate in floating point (see [below](#fixes-to-the-r-version)).

3. **Score.** Sum the `n` smallest distances for each target: `score = 1 / Σ`. A higher score
   means the target sits closer to the input set.
4. **Evidence.** Each target lists the `n` input entities that produced its score, with their
   distances, so every hit can be traced back.

| Input type | Ranked outputs | ID format |
|---|---|---|
| `protein` | lipids, metabolites | UniProt accession, e.g. `O14649` |
| `lipid` | proteins, metabolites | SwissLipids, e.g. `SLM:000000347` |
| `metabolite` | proteins, lipids | PubChem with prefix, e.g. `pubchem:863` |

## REST API

Interactive OpenAPI docs are served at `/docs`. The endpoints:

| Method | Path | Purpose |
|---|---|---|
| `GET` | `/health` | Liveness, version and network size |
| `GET` | `/v1/tissues` | Tissue locations available for filtering |
| `POST` | `/v1/entities/lookup` | Check which IDs exist in the network |
| `POST` | `/v1/rank` | Rank the other two omic layers (JSON) |
| `POST` | `/v1/rank/{target}/csv` | One target ranking as a CSV download |

```bash
curl -s localhost:8000/v1/rank -H 'Content-Type: application/json' -d '{
  "omic_type": "lipid",
  "ids": ["SLM:000000347", "SLM:000000505", "SLM:000000795"],
  "tissues": ["liver"],
  "n": 2,
  "limit": 3
}'
```

```jsonc
{
  "omic_type": "lipid",
  "n_requested": 2, "n_used": 2,
  "formula": "stable",
  "not_in_network": [],
  "excluded_by_tissue": [],
  "results": [
    {
      "label": "Proteins (Lipids)",
      "target_category": "protein",
      "valid_inputs": ["SLM:000000347", "SLM:000000505", "SLM:000000795"],
      "total": 7517,
      "items": [
        {
          "rank": 1, "entity": "P08910", "score": 0.02285, "distance_sum": 43.755,
          "evidence": [
            {"entity": "SLM:000000505", "distance": 21.514},
            {"entity": "SLM:000000795", "distance": 22.241}
          ]
        }
      ]
    },
    { "label": "Metabolites (Lipids)", "...": "..." }
  ],
  "warnings": []
}
```

Errors use standard status codes: `422` for an invalid body or an unknown tissue
(`{"detail": ..., "unknown_tissues": [...]}`). Every response carries `X-Request-ID` and
`Server-Timing` headers.

## MCP server (use Omint from Claude)

Omint is a [Model Context Protocol](https://modelcontextprotocol.io) server, so LLM agents
can call it as a tool.

| Kind | Name | What it does |
|---|---|---|
| tool | `rank_omics` | The ranking above, with evidence, as structured output |
| tool | `lookup_entities` | Check which IDs exist in the network |
| tool | `list_tissues` | Valid tissue names |
| resource | `omint://network/summary` | Node counts per omic type |
| prompt | `interpret_ranking` | Template: run a ranking and interpret the top hits |

**Claude Code**, over HTTP, using my hosted instance:

```bash
claude mcp add --transport http omint https://omint2-0.onrender.com/mcp/
```

or a local container: `claude mcp add --transport http omint http://localhost:8000/mcp/`.

**Claude Desktop** (`claude_desktop_config.json`), over stdio:

```json
{
  "mcpServers": {
    "omint": {
      "command": "docker",
      "args": ["run", "-i", "--rm", "omint:latest", "mcp"]
    }
  }
}
```

Without Docker, use `"command": "uv", "args": ["--directory", "/path/to/omint", "run", "omint", "mcp"]`.

Then ask, for example: *"Using Omint, which lipids are closest to the proteins O14649 and
P16671 in heart muscle? Explain the evidence for the top five."*

## CLI

```bash
uv run omint tissues
uv run omint rank protein "O14649,P16671" --tissue "heart muscle" --n 2 --limit 5
uv run omint rank lipid "SLM:000000505,SLM:000000795" --out-dir out/   # full CSVs
uv run omint serve --host 0.0.0.0 --port 8000
uv run omint mcp                                                       # stdio MCP server
```

## Architecture

```mermaid
flowchart LR
    subgraph Interfaces
        UI[Web UI] --> API
        API[FastAPI<br/>/v1/*]
        MCPH[MCP over HTTP<br/>/mcp/]
        MCPS[MCP over stdio<br/>omint mcp]
        CLI[Typer CLI]
    end
    API --> S
    MCPH --> S
    MCPS --> S
    CLI --> S
    S[OmintService<br/>filtering, validation, results] --> R[ranking.py<br/>top-n and scores]
    R --> G[geometry.py<br/>vectorised hyperbolic distance]
    S --> D[data.py<br/>validated, in-memory network]
    D --> CSV[(data/*.csv)]
```

Each layer only depends on the one below it. The core (`geometry`, `ranking`) is pure NumPy
with no I/O. All interfaces share one service and one set of Pydantic models, so the REST
schema, the MCP tool schema and the CLI always agree.

```
src/omint/
├── geometry.py       hyperbolic distance (stable + legacy), broadcasting
├── ranking.py        rank targets by the n nearest inputs (pure function)
├── data.py           CSV loading + validation → immutable Network
├── service.py        OmintService: tissue filtering, warnings, CSV export
├── models.py         Pydantic request/response models shared by all interfaces
├── exceptions.py     domain errors, mapped to HTTP / MCP errors at the edges
├── config.py         pydantic-settings (OMINT_* env vars)
├── logging_config.py text or JSON logs on stderr
├── api/              FastAPI app factory, routes, middleware, MCP mount
├── mcp_server.py     MCP tools, resource and prompt
├── cli.py            Typer CLI
└── static/           single-page web UI
tests/                unit, API, MCP-client, CLI and R-parity tests
scripts/              generate_r_golden.R: reference outputs from the original R code
legacy/app.R          the original R/Shiny implementation (v1)
```

## Testing and R parity

```bash
make lint typecheck test    # ruff, mypy --strict, pytest
make cov                    # coverage report (CI requires ≥ 90%)
pytest -m "not integration" # skip the tests that load the full dataset
```

- **Unit tests** use a tiny network where every node lies on one ray, so distances reduce
  to `|r₁ − r₂|` and expected rankings can be checked by hand.
- **Geometry tests** check symmetry, the triangle inequality, closed-form cases, and a
  cancellation regression.
- **API and MCP tests** drive the real FastAPI app and a real MCP client session
  (in-memory and over Streamable HTTP).
- **Parity tests**: [`scripts/generate_r_golden.R`](scripts/generate_r_golden.R) runs the
  ranking functions copied verbatim from [`legacy/app.R`](legacy/app.R) on three scenarios (protein, lipid and
  metabolite inputs with tissue filters). With `formula="legacy"`, Python matches every
  score, every evidence entry and the ranking order of the ~18,000 R output rows (within R's 5-decimal rounding and the
  floating-point error of the original formula).

## Fixes to the R version

Omint 2.0 reproduces my original R results with `formula="legacy"`. By default it
also fixes three problems I found while porting:

1. **Numerical stability.** `cosh r₁ cosh r₂ − sinh r₁ sinh r₂ cos Δθ` subtracts two
   numbers around 10¹⁶ when r ≈ 19, the typical radius in this embedding. Double precision
   then loses whole units of `cosh d`. That hurts most for the *closest* pairs, which are the
   ones that dominate the score. For example, two nodes at r = 19 that are 0.87 apart come out
   at distance **0** with the original formula. The angle term `π − |π − Δθ|` also rounds small
   angles. The default `stable` formula uses the algebraically identical half-distance form
   and an exact angle, and stays accurate to about 1e-15. Regression tests in
   [`tests/test_geometry.py`](tests/test_geometry.py) pin both effects. On the bundled data the
   top-ranked hits barely change (a test checks this), but close pairs are now scored correctly.
2. **`n` larger than the valid inputs.** In R, `order(x)[1:n]` pads with `NA`, so every
   score becomes `NA`. This happened with the example in my original README: only 2 of its 10
   UniProt IDs are in the network, and `n = 3`. Omint 2.0 caps `n` at the number of valid inputs and
   returns a warning.
3. **Transparency.** The response reports which input IDs were not found
   (`not_in_network`) and which were dropped by the tissue filter (`excluded_by_tissue`).
   The R version reported neither.

## Configuration

Environment variables (or a `.env` file, see [`.env.example`](.env.example)):

| Variable | Default | Description |
|---|---|---|
| `OMINT_DATA_DIR` | `./data` | Folder containing the two network CSV files |
| `OMINT_LOG_LEVEL` | `INFO` | `DEBUG` / `INFO` / `WARNING` / `ERROR` |
| `OMINT_LOG_JSON` | `false` (`true` in Docker) | One JSON object per log line |
| `OMINT_CORS_ORIGINS` | `["*"]` | Allowed browser origins |
| `OMINT_MOUNT_MCP` | `true` | Serve MCP over HTTP at `/mcp/` |
| `OMINT_MCP_ALLOWED_HOSTS` | localhost variants | Host headers accepted by `/mcp/` (DNS-rebinding protection). Add your domain when deploying, e.g. `["omint.example.org"]`; `[]` disables the check |
| `OMINT_MCP_ALLOWED_ORIGINS` | localhost variants | Browser origins accepted by `/mcp/` |
| `OMINT_HOST` / `OMINT_PORT` | `127.0.0.1` / `8000` | Bind address for `omint serve`; `PORT` is also honoured (Render) |
| `OMINT_PUBLIC_HOSTNAME` | unset | Public hostname added to the MCP allow-lists; on Render it is read from `RENDER_EXTERNAL_HOSTNAME` automatically |

## License

Omint is released under the [MIT License](LICENSE).

## Citation

If you use Omint in your research, please cite:

Anyaegbunam, U. A., Vagiona, A.-C., ten Cate, V., Bauer, K., Schmidlin, T., Distler, U.,
Tenzer, S., Araldi, E., Bindila, L., Wild, P., & Andrade-Navarro, M. A. (2025).
A Map of the Lipid–Metabolite–Protein Network to Aid Multi-Omics Integration.
*Biomolecules*, 15(4), 484. https://doi.org/10.3390/biom15040484
