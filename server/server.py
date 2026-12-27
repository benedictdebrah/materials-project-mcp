"""Kept so that existing client settings pointing at this file still work."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from materials_project_mcp.server import main  # noqa: E402

if __name__ == "__main__":
    main()
