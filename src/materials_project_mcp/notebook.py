"""Repeat tool calls in a Jupyter notebook, without an AI assistant."""

import inspect
import json

from mcp.server.fastmcp.exceptions import ToolError

from materials_project_mcp import server  # noqa: F401  (registers the tools)
from materials_project_mcp.app import functions

REPOSITORY = "https://github.com/benedictdebrah/materials-project-mcp"


def run(tool: str, **arguments) -> None:
    """Call a tool and show its text and plots in the notebook."""
    from IPython.display import Image, Markdown, display

    result = functions[tool](**arguments)
    for item in result if isinstance(result, list) else [result]:
        display(Markdown(item) if isinstance(item, str) else Image(data=item.data))


def check_step(tool: str, arguments: dict) -> None:
    """Raise a ToolError unless this tool exists and accepts these arguments."""
    if tool not in functions:
        raise ToolError(f"There is no tool called '{tool}'.")
    try:
        inspect.signature(functions[tool]).bind(**arguments)
    except TypeError as error:
        raise ToolError(f"These arguments do not fit {tool}: {error}.") from error


def build(title: str, steps: list[tuple[str, dict, str]], version: str, database: str) -> str:
    """The notebook file for a list of (tool, arguments, note)."""
    cells = []

    def add(kind: str, source: str) -> None:
        cell = {"cell_type": kind, "id": f"cell-{len(cells)}", "metadata": {}, "source": source.splitlines(keepends=True)}
        cells.append(cell | ({"execution_count": None, "outputs": []} if kind == "code" else {}))

    add(
        "markdown",
        f"# {title}\n\nMade with materials-project-mcp {version} and Materials Project database {database}.\n"
        "Results can change if either is updated since.\n\n"
        "Set the environment variable `MP_API_KEY` before you start Jupyter. Do not write your key in this notebook.",
    )
    add("code", f'%pip install -q "materials-project-mcp @ git+{REPOSITORY}"')
    add("code", "from materials_project_mcp.notebook import run")
    for tool, arguments, note in steps:
        if note:
            add("markdown", note)
        lines = "".join(f"    {name}={value!r},\n" for name, value in arguments.items())
        add("code", f"run(\n    {tool!r},\n{lines})")
    kernel = {"display_name": "Python 3", "language": "python", "name": "python3"}
    return json.dumps(
        {"cells": cells, "metadata": {"kernelspec": kernel}, "nbformat": 4, "nbformat_minor": 5},
        ensure_ascii=False,
        indent=1,
    )
