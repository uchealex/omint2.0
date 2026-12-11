"""Domain exceptions. Transport layers (API, MCP, CLI) map these to their own error formats."""

from __future__ import annotations


class OmintError(Exception):
    """Base class for all expected, user-facing Omint errors."""


class DataValidationError(OmintError):
    """The network data files are missing or malformed."""


class UnknownTissueError(OmintError):
    def __init__(self, tissues: list[str]) -> None:
        self.tissues = tissues
        super().__init__(f"Unknown tissue location(s): {', '.join(tissues)}")
