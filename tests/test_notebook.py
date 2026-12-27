import asyncio
import json
from unittest.mock import MagicMock

import pytest
from mcp.server.fastmcp.exceptions import ToolError
from mcp.server.fastmcp.utilities.types import Image

from materials_project_mcp import notebook
from materials_project_mcp.app import functions
from materials_project_mcp.server import mcp
from materials_project_mcp.tools import export


def make(monkeypatch, **step):
    fake = MagicMock()
    fake.__enter__.return_value = fake
    fake.db_version = "2026.01.01"
    monkeypatch.setattr(export, "connect", lambda: fake)
    result = asyncio.run(mcp.call_tool("export_notebook", {"title": "My study", "steps": [step]}))
    return json.loads((result[0] if isinstance(result, tuple) else result)[0].text)


def test_notebook_repeats_the_same_call(monkeypatch):
    """Run the exported code for real, with only the tool and the display replaced."""
    arguments = {"ranges": {"band_gap": [1.0, None]}, "elements": ["O"], "as_csv": True}
    book = make(monkeypatch, tool="screen_materials", arguments=arguments, note="Why: it's \"wide\"")
    code = ["".join(cell["source"]) for cell in book["cells"] if cell["cell_type"] == "code"]
    assert code[0].startswith("%pip")

    calls, shown = [], []
    monkeypatch.setitem(functions, "screen_materials", lambda **kw: calls.append(kw) or ["text", Image(data=b"png")])
    display = MagicMock(display=shown.append)
    monkeypatch.setitem(__import__("sys").modules, "IPython", MagicMock())
    monkeypatch.setitem(__import__("sys").modules, "IPython.display", display)
    scope = {}
    for source in code[1:]:
        exec(source, scope)
    assert calls == [arguments]
    assert len(shown) == 2
    assert "2026.01.01" in "".join(book["cells"][0]["source"])


def test_arguments_cannot_break_out_of_the_call(monkeypatch):
    nasty = "'); import os; os.abort(); ('"
    book = make(monkeypatch, tool="get_synthesis_recipes", arguments={"formula": nasty})
    source = "".join(book["cells"][-1]["source"])
    calls = []
    exec(source, {"run": lambda tool, **kw: calls.append(kw)})
    assert calls == [{"formula": nasty}]


@pytest.mark.parametrize(
    "tool, arguments, message",
    [("nope", {}, "no tool called"), ("get_doi", {"formula": "Si"}, "do not fit get_doi"), ("get_doi", {}, "material_id")],
)
def test_wrong_steps_are_refused(tool, arguments, message):
    with pytest.raises(ToolError, match=message):
        notebook.check_step(tool, arguments)
