from __future__ import annotations

import pytest

from omint.config import Settings


def test_render_hostname_is_allowed_for_mcp(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("RENDER_EXTERNAL_HOSTNAME", "omint.onrender.com")
    settings = Settings()
    assert settings.mcp_allowed_hosts[-1] == "omint.onrender.com"
    assert settings.mcp_allowed_origins[-1] == "https://omint.onrender.com"
    assert "localhost:*" in settings.mcp_allowed_hosts


def test_public_hostname_does_not_reenable_disabled_check(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setenv("OMINT_PUBLIC_HOSTNAME", "omint.example.org")
    monkeypatch.setenv("OMINT_MCP_ALLOWED_HOSTS", "[]")
    assert Settings().mcp_allowed_hosts == []


def test_defaults_without_hostname(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("RENDER_EXTERNAL_HOSTNAME", raising=False)
    monkeypatch.delenv("OMINT_PUBLIC_HOSTNAME", raising=False)
    assert Settings().mcp_allowed_hosts == ["127.0.0.1:*", "localhost:*", "[::1]:*"]
