"""`materials-project-mcp doctor`: find out why the server does not work."""

import os
import sys
import time
from importlib.metadata import version

from mcp.server.fastmcp.exceptions import ToolError

from materials_project_mcp.client import connect, explain_error


def run() -> int:
    """Check Python, the API key, the network and one query. Return 0 if all is well."""
    print(f"materials-project-mcp {version('materials-project-mcp')}, Python {sys.version.split()[0]}")

    key = os.environ.get("MP_API_KEY", "").strip()
    if key and len(key) != 32:
        print(f"[warning] MP_API_KEY has {len(key)} characters, but Materials Project keys have 32. Was it cut off?")

    started = time.monotonic()
    try:
        with connect() as mpr:
            docs = mpr.materials.summary.search(material_ids=["mp-149"], fields=["formula_pretty"])
            database = mpr.db_version
    except Exception as error:
        print(f"[failed]  {error if isinstance(error, ToolError) else explain_error(error)}")
        return 1
    if not docs or docs[0].formula_pretty != "Si":
        print("[failed]  Materials Project answered, but not with silicon for mp-149.")
        return 1
    print(f"[ok]      Materials Project answered in {time.monotonic() - started:.1f} s (database {database})")
    print("Everything works. If your MCP client still shows no tools, check its settings and restart it.")
    return 0
