.PHONY: install lint format typecheck test cov serve mcp docker docker-run golden

install:      ## Install runtime + dev dependencies
	uv sync

lint:         ## Lint and check formatting
	uv run ruff check src tests
	uv run ruff format --check src tests

format:       ## Auto-format
	uv run ruff check --fix src tests
	uv run ruff format src tests

typecheck:    ## Static type checking
	uv run mypy src

test:         ## Run the test suite
	uv run pytest

cov:          ## Tests with coverage report
	uv run pytest --cov --cov-report=term-missing

serve:        ## Run the API locally with auto-reload
	uv run omint serve --reload

mcp:          ## Run the MCP server over stdio
	uv run omint mcp

docker:       ## Build the Docker image
	docker build -t omint:latest .

docker-run:   ## Run the Docker image
	docker run --rm -p 8000:8000 omint:latest

golden:       ## Regenerate R reference outputs (needs R + dplyr)
	Rscript scripts/generate_r_golden.R
