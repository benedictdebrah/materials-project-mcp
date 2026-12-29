"""Entry point: registers the tools and serves them over stdio."""

import argparse
import logging
import sys

from materials_project_mcp import resources  # noqa: F401  (importing registers them)
from materials_project_mcp.app import mcp
from materials_project_mcp.tools import (  # noqa: F401  (importing registers the tools)
    diagrams,
    electrodes,
    electronic,
    export,
    phases,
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
    parser = argparse.ArgumentParser(
        prog="materials-project-mcp",
        description="MCP server for Materials Project data. Your MCP client starts it; there is no need to run it yourself.",
    )
    parser.add_argument("command", nargs="?", choices=["doctor"], help="check the API key and the connection")
    if parser.parse_args().command == "doctor":
        from materials_project_mcp.doctor import run

        sys.exit(run())
    if sys.stdin.isatty():
        print("Waiting for an MCP client. Press Ctrl+C to stop, or run with 'doctor' to test your setup.", file=sys.stderr)
    logging.basicConfig(level=logging.INFO)  # to stderr: stdout carries the MCP protocol
    mcp.run(transport="stdio")


if __name__ == "__main__":
    main()
