from importlib.metadata import version
from typing import Annotated, Any

from pydantic import BaseModel, Field

from materials_project_mcp.app import tool
from materials_project_mcp.client import connect


class Step(BaseModel):
    tool: str = Field(description="Name of a tool of this server, e.g. 'screen_materials'.")
    arguments: dict[str, Any] = Field(default={}, description="The arguments it was called with.")
    note: str = Field(default="", description="Markdown shown above the step: why it was done, or what it showed.")


@tool
def export_notebook(
    title: Annotated[str, Field(max_length=200, description="Title of the notebook.")],
    steps: Annotated[
        list[Step], Field(min_length=1, max_length=50, description="The tool calls to repeat, in order.")
    ],
) -> str:
    """
    Turn an analysis into a Jupyter notebook that repeats it without an AI assistant.

    Returns the content of an .ipynb file. Save it unchanged, or give it to the user to save.
    """
    from materials_project_mcp.notebook import build, check_step

    for step in steps:
        check_step(step.tool, step.arguments)
    with connect() as mpr:
        database = mpr.db_version
    return build(title, [(s.tool, s.arguments, s.note) for s in steps], version("materials-project-mcp"), str(database))
