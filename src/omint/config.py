"""Runtime configuration, read from environment variables prefixed with ``OMINT_``."""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path
from typing import Literal

from pydantic import AliasChoices, Field, model_validator
from pydantic_settings import BaseSettings, SettingsConfigDict

_REPO_DATA_DIR = Path(__file__).resolve().parents[2] / "data"


class Settings(BaseSettings):
    model_config = SettingsConfigDict(env_prefix="OMINT_", env_file=".env", extra="ignore")

    data_dir: Path = _REPO_DATA_DIR
    log_level: Literal["DEBUG", "INFO", "WARNING", "ERROR"] = "INFO"
    log_json: bool = False
    cors_origins: list[str] = ["*"]
    mount_mcp: bool = True
    # DNS-rebinding protection for the HTTP MCP endpoint: accepted Host / Origin headers.
    # An empty host list disables the check (only do that behind a trusted proxy).
    mcp_allowed_hosts: list[str] = ["127.0.0.1:*", "localhost:*", "[::1]:*"]
    mcp_allowed_origins: list[str] = ["http://127.0.0.1:*", "http://localhost:*", "http://[::1]:*"]
    # Public hostname of a deployment (e.g. omint.onrender.com), added to the MCP allow-lists.
    # Render provides it automatically as RENDER_EXTERNAL_HOSTNAME.
    public_hostname: str | None = Field(
        default=None,
        validation_alias=AliasChoices("OMINT_PUBLIC_HOSTNAME", "RENDER_EXTERNAL_HOSTNAME"),
    )

    @model_validator(mode="after")
    def _allow_public_hostname(self) -> Settings:
        host = self.public_hostname
        if host and self.mcp_allowed_hosts:
            self.mcp_allowed_hosts = [*self.mcp_allowed_hosts, host]
            self.mcp_allowed_origins = [*self.mcp_allowed_origins, f"https://{host}"]
        return self


@lru_cache
def get_settings() -> Settings:
    return Settings()
