"""Run every tool against recorded Materials Project responses."""

import asyncio

import pytest

from scripts.live_check import CHECKS, check
from server.server import mcp

pytestmark = pytest.mark.vcr


# Only the live check covers these two: charge densities are several MB, and the ion
# reference data is requested in a random order that cannot be replayed.
LIVE_ONLY = {"get_charge_density_by_id", "get_ion_reference_data_for_chemsys"}


@pytest.mark.parametrize("tool", sorted(set(CHECKS) - LIVE_ONLY))
def test_tool(tool):
    assert asyncio.run(check(tool)) is None


def test_new_material_id_format():
    """mp-aaaaaaft is the new spelling of mp-149; both must work."""
    result = asyncio.run(mcp.call_tool("get_structure_by_id", {"material_id": "mp-aaaaaaft"}))
    assert "**Formula**: Si" in str(result)


def test_unknown_material():
    result = asyncio.run(mcp.call_tool("get_insertion_electrodes", {"material_id": "mp-999999999"}))
    assert "No material found" in str(result)


def test_metal_has_no_band_gap():
    result = asyncio.run(mcp.call_tool("search_materials", {"formula": "Fe", "is_stable": True}))
    assert "Band gap: 0.000 eV" in str(result)
