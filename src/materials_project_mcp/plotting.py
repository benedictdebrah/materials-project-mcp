"""Matplotlib helpers. Figures leave here as PNG images."""

import io
from contextlib import contextmanager
from threading import RLock

from mcp.server.fastmcp import Image

# pyplot keeps global state, and tools run in threads.
_lock = RLock()


@contextmanager
def plotting():
    """Yield pyplot for exclusive use, and close every figure afterwards."""
    import matplotlib

    with _lock:
        matplotlib.use("Agg")  # no display is available when running as a server
        import matplotlib.pyplot as plt

        try:
            yield plt
        finally:
            plt.close("all")


def to_image(plot, dpi: int = 110) -> Image:
    """Convert a matplotlib Figure or Axes to an MCP image."""
    fig = plot if hasattr(plot, "savefig") else plot.get_figure()
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=dpi, bbox_inches="tight")
    return Image(data=buffer.getvalue(), format="png")
