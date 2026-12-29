"""Call every tool against the live Materials Project API and check the answers.

Needs MP_API_KEY and the xrd extra (uv sync --extra xrd). Run with: uv run python scripts/live_check.py [--save FOLDER] [tool ...]
"""

import asyncio
import base64
import logging
import sys
import time
from pathlib import Path

from mcp.types import ImageContent, TextContent

from materials_project_mcp.server import mcp

save_to: Path | None = None  # folder for the answers, set with --save
IMAGE = object()  # the answer must contain a PNG image

# A measured NaCl structure, as a user would paste it.
ROCK_SALT = """data_NaCl
_symmetry_space_group_name_H-M 'F m -3 m'
_cell_length_a 5.6402
_cell_length_b 5.6402
_cell_length_c 5.6402
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Na1 Na 0 0 0 1
Cl1 Cl 0.5 0.5 0.5 1
"""

# A measured pattern of a powder made from ZnO and In2O3.
PATTERN = Path(__file__).parent.parent / "tests" / "data" / "zno-in2o3.xrdml"

# tool name -> (arguments, things the answer must contain)
CHECKS = {
    "search_materials": ({"elements": ["Li", "Fe", "P", "O"]}, ["LiFePO4", "of 780 matches", "| 0.000 |"]),
    "get_structure_by_id": ({"material_id": "mp-149"}, ["Fd-3m", "| Conventional | 5.4", "_cell_length_a"]),
    "get_electronic_bandstructure": ({"material_id": "mp-149"}, [IMAGE, "0.61", "indirect"]),
    "get_electronic_dos_by_id": ({"material_id": "mp-149"}, [IMAGE, "eV"]),
    "get_phonon_bandstructure": ({"material_id": "mp-149"}, [IMAGE, "THz", "dynamically stable"]),
    "get_phonon_dos_by_id": ({"material_id": "mp-149"}, [IMAGE, "J/mol/K", "kJ/mol"]),
    "get_ion_reference_data_for_chemsys": ({"chemsys": "Fe-O"}, ["Fe[3+]", "kJ/mol"]),
    "get_cohesive_energy": ({"material_ids": ["mp-149"]}, ["eV/atom", "| mp-149 | -4."]),
    "get_atom_reference_data": ({}, ["| Si |", "eV/atom"]),
    "get_magnetic_data_by_id": ({"material_ids": ["mp-13"]}, ["ferromagnetic", "μB"]),
    "get_charge_density_by_id": ({"material_ids": "mp-149"}, [IMAGE, "| 8.00 |", "e/Å³"]),
    "get_dielectric_data_by_id": ({"material_id": "mp-149"}, ["Refractive index", "13.0"]),
    "get_diffraction_patterns": ({"material_id": "mp-149"}, [IMAGE, "(1 1 1)", "| 100.0 |"]),
    "get_xRay_absorption_spectra": ({"material_ids": ["mp-149"]}, [IMAGE, "Si K-edge XANES", "eV"]),
    "get_elastic_constants": ({"material_ids": ["mp-149"]}, ["88.9 GPa", "Young's modulus"]),
    "get_suggested_substrates": ({"material_id": "mp-149"}, ["CeO2", "mp-20194", "| 29.9 |"]),
    "get_thermo_stability": ({"material_ids": ["mp-1575286"]}, ["Li2FeP2O7", "→", "LiFePO4"]),
    "get_surface_properties": ({"material_id": "mp-149"}, ["(1 1 1)", "J/m²", "eV"]),
    "get_grain_boundaries": ({"material_id": "mp-13"}, ["Σ9", "J/m²"]),
    "get_insertion_electrodes": ({"material_id": "mp-19017"}, ["FePO4", "3.50", "mAh/g"]),
    "get_oxidation_states": ({"material_id": "mp-5020"}, ["Ti4+", "| Ti | +4.00 |"]),
    "construct_wulff_shape": ({"material_id": "mp-149"}, [IMAGE, "J/m²"]),
    "get_doi": ({"material_id": "mp-149"}, ["10.17188/1190959", "@article"]),
    "export_notebook": (
        {"title": "Silicon", "steps": [{"tool": "get_structure_by_id", "arguments": {"material_id": "mp-149"}}]},
        ['"nbformat": 4', "material_id='mp-149'", "database 20"],
    ),
    "screen_materials": (
        {"ranges": {"bulk_modulus": [300, None]}, "rank_by": "bulk_modulus", "highest_first": True},
        ["mp-49", "WC", "Left out"],
    ),
    "find_alternatives": ({"material_id": "mp-567629", "exclude_elements": ["Pb"]}, ["CsSnBr3", "original", "Similar structure"]),
    "compare_materials": ({"material_ids": ["mp-149", "mp-19017"]}, ["| ID | mp-149 | mp-19017 |", "different methods"]),
    "get_phase_diagram": ({"chemsys": "Li-Fe-O"}, [IMAGE, "Li2O", "mp-19770", "eV/atom"]),
    "get_pourbaix_diagram": ({"elements": ["Fe"], "ph": 2, "potential": 0}, [IMAGE, "Fe[+2]", "V vs SHE"]),
    "get_piezoelectric_data": ({"material_id": "mp-5020"}, ["4.54 C/m²"]),
    "identify_structure": ({"structure": ROCK_SALT}, ["Match found", "mp-22862", "Fm-3m"]),
    "identify_phases": ({"pattern_file": str(PATTERN), "elements": ["Zn", "In", "O"]}, [IMAGE, "In2O3 + ZnO**", "mp-2133"]),
    "describe_structure": ({"material_id": "mp-19017"}, ["octahedra", "Å"]),
    "get_synthesis_recipes": ({"formula": "LiFePO4"}, ["Fe", "°C", "https://doi.org/"]),
}


def save(name: str, content) -> None:
    for item in content:
        if isinstance(item, ImageContent):
            (save_to / f"{name}.png").write_bytes(base64.b64decode(item.data))
        elif isinstance(item, TextContent):
            (save_to / f"{name}.md").write_text(item.text)


async def call(name: str, args: dict):
    result = await mcp.call_tool(name, args)
    return result[0] if isinstance(result, tuple) else result


async def check(name: str) -> str | None:
    """Return None if the tool answers as expected, otherwise the problem."""
    args, expected = CHECKS[name]
    try:
        content = await call(name, args)
        while "Still running" in getattr(content[0], "text", ""):
            content = await call(name, args)
    except Exception as e:
        return f"{type(e).__name__}: {str(e)[:300]}"
    if save_to:
        save(name, content)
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
    names = sys.argv[1:]
    if names[:1] == ["--save"]:
        global save_to
        save_to = Path(names[1])
        save_to.mkdir(parents=True, exist_ok=True)
        names = names[2:]
    names = names or list(CHECKS)
    failures = 0
    for name in names:
        started = time.monotonic()
        problem = await check(name)
        failures += problem is not None
        status = "ok  " if problem is None else "FAIL"
        print(f"{status}  {time.monotonic() - started:4.1f} s  {name}" + (f": {problem}" if problem else ""), flush=True)
    print(f"\n{len(names) - failures} of {len(names)} tools passed")
    return 1 if failures else 0


if __name__ == "__main__":
    logging.disable(logging.WARNING)
    sys.exit(asyncio.run(main()))
