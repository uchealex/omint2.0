"""Exercise the MCP server through the official MCP client, in-process and over HTTP."""

from __future__ import annotations

import json
import socket
import threading
import time
from collections.abc import Iterator

import pytest
import uvicorn
from mcp import Client
from mcp.server.mcpserver import MCPServer

from omint.api.app import create_app
from omint.config import Settings
from omint.mcp_server import build_mcp
from omint.service import OmintService
from tests.conftest import FIXTURES


@pytest.fixture
def mcp_server(tiny_service: OmintService) -> MCPServer:
    return build_mcp(lambda: tiny_service)


async def test_lists_tools_resources_and_prompts(mcp_server: MCPServer) -> None:
    async with Client(mcp_server) as client:
        tools = {t.name: t for t in (await client.list_tools()).tools}
        assert set(tools) == {"list_tissues", "lookup_entities", "rank_omics"}
        assert "omic_type" in tools["rank_omics"].input_schema["properties"]

        resources = (await client.list_resources()).resources
        assert [str(r.uri) for r in resources] == ["omint://network/summary"]

        prompts = (await client.list_prompts()).prompts
        assert [p.name for p in prompts] == ["interpret_ranking"]


async def test_rank_omics_tool(mcp_server: MCPServer) -> None:
    async with Client(mcp_server) as client:
        result = await client.call_tool(
            "rank_omics", {"omic_type": "protein", "ids": ["P1", "P2"], "n": 2, "limit": 2}
        )
        assert not result.is_error
        payload = result.structured_content
        assert payload is not None
        lipids = payload["results"][0]
        assert [i["entity"] for i in lipids["items"]] == ["L2", "L1"]
        assert lipids["total"] == 3


async def test_list_tissues_and_lookup(mcp_server: MCPServer) -> None:
    async with Client(mcp_server) as client:
        tissues = await client.call_tool("list_tissues", {})
        assert tissues.structured_content == {"result": ["brain", "heart muscle", "liver"]}

        lookup = await client.call_tool(
            "lookup_entities", {"category": "metabolite", "ids": ["M1", "nope"]}
        )
        assert lookup.structured_content == {
            "category": "metabolite",
            "found": ["M1"],
            "not_found": ["nope"],
        }


async def test_tool_errors_are_reported_not_raised(mcp_server: MCPServer) -> None:
    async with Client(mcp_server) as client:
        result = await client.call_tool(
            "rank_omics", {"omic_type": "lipid", "ids": ["L1"], "tissues": ["moon"]}
        )
        assert result.is_error
        assert "moon" in result.content[0].text  # type: ignore[union-attr]


async def test_summary_resource_and_prompt(mcp_server: MCPServer) -> None:
    async with Client(mcp_server) as client:
        contents = (await client.read_resource("omint://network/summary")).contents
        assert json.loads(contents[0].text)["lipids"] == 3  # type: ignore[union-attr]

        prompt = await client.get_prompt(
            "interpret_ranking", {"omic_type": "protein", "ids": "P1", "tissue": "liver"}
        )
        assert "rank_omics" in prompt.messages[0].content.text  # type: ignore[union-attr]


@pytest.fixture
def live_server(tiny_service: OmintService) -> Iterator[str]:
    """Run the full API (with MCP mounted) in a real uvicorn server on a free port."""
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        port = sock.getsockname()[1]
    app = create_app(Settings(data_dir=FIXTURES / "tiny"), service=tiny_service)
    server = uvicorn.Server(uvicorn.Config(app, host="127.0.0.1", port=port, log_config=None))
    thread = threading.Thread(target=server.run, daemon=True)
    thread.start()
    deadline = time.monotonic() + 10
    while not server.started:
        if time.monotonic() > deadline:
            raise RuntimeError("uvicorn did not start")
        time.sleep(0.05)
    yield f"http://127.0.0.1:{port}"
    server.should_exit = True
    thread.join(timeout=10)


async def test_mcp_over_streamable_http(live_server: str) -> None:
    async with Client(f"{live_server}/mcp/") as client:
        names = {t.name for t in (await client.list_tools()).tools}
        assert names == {"list_tissues", "lookup_entities", "rank_omics"}
        result = await client.call_tool("rank_omics", {"omic_type": "lipid", "ids": ["L1"]})
        assert not result.is_error
        assert result.structured_content["n_used"] == 1  # type: ignore[index]
