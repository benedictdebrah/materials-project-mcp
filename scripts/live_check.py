"""Call every tool against the live Materials Project API and check the answers.

Needs MP_API_KEY. Run with: uv run python scripts/live_check.py [tool ...]
"""

import asyncio
import logging
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from mcp.types import ImageContent, TextContent  # noqa: E402

from server.server import mcp  # noqa: E402

IMAGE = object()  # the answer must contain a PNG image

# tool name -> (arguments, things the answer must contain)
CHECKS = {
    "search_materials": ({"elements": ["Li", "Fe", "P", "O"]}, ["LiFePO4", "0.000 eV/atom"]),
    "get_structure_by_id": ({"material_id": "mp-149"}, ["Si", "Lattice"]),
    "get_electronic_bandstructure": ({"material_id": "mp-149"}, [IMAGE]),
    "get_electronic_dos_by_id": ({"material_id": "mp-149"}, ["Energy"]),
    "get_phonon_bandstructure": ({"material_id": "mp-149"}, [IMAGE]),
    "get_phonon_dos_by_id": ({"material_id": "mp-149"}, ["Frequency"]),
    "get_ion_reference_data_for_chemsys": ({"chemsys": "Fe-O"}, ["Fe[3+]"]),
    "get_cohesive_energy": ({"material_ids": ["mp-149"]}, ["eV/atom"]),
    "get_atom_reference_data": ({}, ["| PBE | **Si** |"]),
    "get_magnetic_data_by_id": ({"material_ids": ["mp-20664"]}, ["ordering"]),
    "get_charge_density_by_id": ({"material_ids": "mp-149"}, ["Charge Density"]),
    "get_dielectric_data_by_id": ({"material_id": "mp-149"}, ["e_electronic"]),
    "get_diffraction_patterns": ({"material_id": "mp-149"}, ["Intensity"]),
    "get_xRay_absorption_spectra": ({"material_ids": ["mp-149"]}, ["spectrum"]),
    "get_elastic_constants": ({"material_ids": ["mp-149"]}, ["bulk_modulus"]),
    "get_suggested_substrates": ({"material_id": "mp-149"}, ["Substrate Formula"]),
    "get_thermo_stability": ({"material_ids": ["mp-149"]}, ["is_stable : True"]),
    "get_surface_properties": ({"material_id": "mp-149"}, ["Surface Energy"]),
    "get_grain_boundaries": ({"material_id": "mp-13"}, ["GB plane"]),
    "get_insertion_electrodes": ({"material_id": "mp-19017"}, ["Average Voltage", "FePO4"]),
    "get_oxidation_states": ({"material_id": "mp-5020"}, ["Ti4+"]),
    "construct_wulff_shape": ({"material_id": "mp-149"}, [IMAGE, "J/m²"]),
    "get_doi": ({"material_id": "mp-149"}, ["10.17188/1190959", "@article"]),
}


async def check(name: str) -> str | None:
    """Return None if the tool answers as expected, otherwise the problem."""
    args, expected = CHECKS[name]
    try:
        result = await mcp.call_tool(name, args)
    except Exception as e:
        return f"{type(e).__name__}: {str(e)[:300]}"
    content = result[0] if isinstance(result, tuple) else result
    text = "\n".join(c.text for c in content if isinstance(c, TextContent))
    has_image = any(isinstance(c, ImageContent) for c in content)
    for item in expected:
        if item is IMAGE and not has_image:
            return f"no image; got: {text[:200]}"
        if item is not IMAGE and item not in text:
            return f"{item!r} missing; got: {text[:200]}"
    return None


async def main() -> int:
    registered = {tool.name for tool in await mcp.list_tools()}
    if registered != set(CHECKS):
        print(f"FAIL  tools and checks differ: {sorted(registered ^ set(CHECKS))}")
        return 1
    names = sys.argv[1:] or list(CHECKS)
    failures = 0
    for name in names:
        problem = await check(name)
        failures += problem is not None
        print(f"{'ok  ' if problem is None else 'FAIL'}  {name}" + (f": {problem}" if problem else ""), flush=True)
    print(f"\n{len(names) - failures} of {len(names)} tools passed")
    return 1 if failures else 0


if __name__ == "__main__":
    logging.disable(logging.WARNING)
    sys.exit(asyncio.run(main()))
