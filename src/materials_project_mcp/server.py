"""Entry point: registers the tools and serves them over stdio."""

import logging

from materials_project_mcp import resources  # noqa: F401  (importing registers them)
from materials_project_mcp.app import mcp
from materials_project_mcp.tools import (  # noqa: F401  (importing registers the tools)
    diagrams,
    electrodes,
    electronic,
    phonon,
    properties,
    references,
    samples,
    screening,
    search,
    spectra,
    stability,
    structure,
    surfaces,
)


def main() -> None:
    logging.basicConfig(level=logging.INFO)  # to stderr: stdout carries the MCP protocol
    mcp.run(transport="stdio")


if __name__ == "__main__":
    main()
