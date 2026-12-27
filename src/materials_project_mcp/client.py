"""Connection to the Materials Project, ID checking and error messages."""

import os
import re
from typing import Annotated

from dotenv import load_dotenv
from mcp.server.fastmcp.exceptions import ToolError
from pydantic import Field

load_dotenv()

KEY_HELP = "Get a free key at https://materialsproject.org/api and set it as MP_API_KEY in your MCP client's settings."

MaterialId = Annotated[str, Field(description="Materials Project ID, e.g. 'mp-149'. Use search_materials to find it.")]
MaterialIds = Annotated[
    list[str], Field(min_length=1, max_length=50, description="Materials Project IDs, e.g. ['mp-149', 'mp-13'].")
]

# mp-149 is the classic format; mp-aaaaaaft is the same material in the newer one.
_ID = re.compile(r"(mp|mvc)-(\d+|[a-z]{8})")


def check_id(material_id: str) -> str:
    """
    Return a tidy material ID, or raise an error if it is not one.

    The MP client decodes almost any text as an ID: "foo" returns the data of mp-3758.
    Checking first avoids answering about the wrong material.
    """
    cleaned = material_id.strip().lower()
    if not _ID.fullmatch(cleaned):
        raise ToolError(
            f"'{material_id}' is not a Materials Project ID. IDs look like mp-149. "
            "Use search_materials to find the ID from a formula or elements."
        )
    return cleaned


def show_id(material_id) -> str:
    """Return the classic spelling of an ID (mp-149) where one exists."""
    from emmet.core.mpid import AlphaID

    try:
        return AlphaID(str(material_id)).string
    except Exception:
        return str(material_id)


def connect():
    """Open a Materials Project session. Use it in a `with` block."""
    from mp_api.client import MPRester  # imported here because it takes seconds to load

    key = os.environ.get("MP_API_KEY", "").strip()
    if not key:
        raise ToolError(f"No Materials Project API key is set. {KEY_HELP}")
    return MPRester(key, mute_progress_bars=True)


def explain_error(error: Exception) -> str:
    """Turn an exception into a message that says what went wrong and what to do."""
    import requests

    text = str(error)
    if "valid API key" in text or "status code 401" in text or "status code 403" in text:
        return f"Materials Project rejected the API key. {KEY_HELP}"
    if isinstance(error, requests.ConnectionError | requests.Timeout):
        return "Could not reach the Materials Project. Check the internet connection and try again."
    if "status code 429" in text:
        return "Materials Project is limiting requests. Wait a minute and try again."
    if re.search(r"status code 5\d\d", text):
        return "Materials Project had a server problem. Try again in a few minutes."
    return f"{type(error).__name__}: {text[:500]}"
