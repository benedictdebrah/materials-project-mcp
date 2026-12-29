"""The MCP server object, and the decorator every tool is registered with."""

import functools
import logging
import time
from collections import OrderedDict
from threading import Lock

import anyio.to_thread
from mcp.server.fastmcp import FastMCP
from mcp.server.fastmcp.exceptions import ToolError

from materials_project_mcp.client import explain_error

logger = logging.getLogger("materials_project_mcp")

INSTRUCTIONS = """
Tools for materials science research, using the Materials Project (MP) database.

- Most tools need a Materials Project ID such as mp-149. If you only know the formula or
  the elements, call search_materials first. Never guess an ID.
- One formula often has several polymorphs. The most stable one is listed first, but check
  the space group matches what the user means.
- To choose a material for a purpose use screen_materials, then compare_materials. If the user
  has their own CIF, start with identify_structure. If they have a measured XRD pattern, use identify_phases.
- The resource materials://guide/accuracy says how far each kind of value can be trusted.
- Values are computed with density functional theory (DFT), usually at 0 K, unless a tool
  says otherwise. Repeat the notes a tool gives when they affect the user's conclusion.
- Quote the material ID and the unit with every value.
"""

mcp = FastMCP("Materials Project", instructions=INSTRUCTIONS)

CACHE_SECONDS = 3600
CACHE_ENTRIES = 128


class _Cache:
    """Remember recent answers, so follow-up questions do not download the data again."""

    def __init__(self):
        self._entries: OrderedDict = OrderedDict()
        self._lock = Lock()

    def get(self, key):
        with self._lock:
            expires, value = self._entries.get(key, (0, None))
            return value if expires > time.monotonic() else None

    def put(self, key, value):
        with self._lock:
            self._entries[key] = (time.monotonic() + CACHE_SECONDS, value)
            self._entries.move_to_end(key)
            while len(self._entries) > CACHE_ENTRIES:
                self._entries.popitem(last=False)

    def clear(self):
        with self._lock:
            self._entries.clear()


cache = _Cache()
functions = {}  # tool name -> the plain function, for use outside MCP


def tool(fn=None, *, cached=True):
    """
    Register a blocking function as an MCP tool.

    The function runs in a thread, so a slow download does not hold up other requests.
    Errors are turned into messages that say what to do next.
    Use `@tool(cached=False)` if the same question can get a different answer a moment later.
    """
    if fn is None:
        return functools.partial(tool, cached=cached)

    @functools.wraps(fn)
    async def wrapper(**kwargs):
        key = (fn.__name__, repr(sorted(kwargs.items())))
        if cached and (answer := cache.get(key)) is not None:
            return answer
        started = time.monotonic()
        try:
            result = await anyio.to_thread.run_sync(functools.partial(fn, **kwargs))
        except ToolError:
            raise
        except Exception as error:
            logger.exception("%s failed", fn.__name__)
            raise ToolError(explain_error(error)) from error
        logger.info("%s took %.1f s", fn.__name__, time.monotonic() - started)
        if cached:
            cache.put(key, result)
        return result

    functions[fn.__name__] = fn
    # Answers are text and images, so there is no structured output to describe.
    mcp.add_tool(wrapper, structured_output=False)
    return fn
