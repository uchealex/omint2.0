from __future__ import annotations

import json
import logging

import pytest

from omint.logging_config import configure_logging


@pytest.mark.parametrize("json_logs", [True, False])
def test_logs_go_to_stderr(capsys: pytest.CaptureFixture[str], json_logs: bool) -> None:
    configure_logging("INFO", json_logs=json_logs)
    logging.getLogger("omint.test").info("hello %s", "world")
    captured = capsys.readouterr()
    assert captured.out == ""  # stdout is reserved for the MCP stdio transport
    line = captured.err.strip().splitlines()[-1]
    if json_logs:
        assert json.loads(line) | {"ts": None} == {
            "ts": None,
            "level": "INFO",
            "logger": "omint.test",
            "msg": "hello world",
        }
    else:
        assert line.endswith("omint.test: hello world")
