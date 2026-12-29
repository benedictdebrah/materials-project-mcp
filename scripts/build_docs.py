"""Write docs/tools.md and docs/accuracy.md from the code, so they cannot go out of date.

Run with: uv run python scripts/build_docs.py
"""

import asyncio
import re
from pathlib import Path

from materials_project_mcp.resources import ACCURACY
from materials_project_mcp.server import mcp

DOCS = Path(__file__).parent.parent / "docs"
GENERATED = "<!-- Made by scripts/build_docs.py. Do not edit by hand. -->\n\n"

GROUPS = {
    "Start from a question": [
        "identify_structure", "identify_phases", "screen_materials", "find_alternatives", "compare_materials",
        "get_synthesis_recipes", "export_notebook",
    ],
    "Find and describe": [
        "search_materials", "get_structure_by_id", "describe_structure", "get_phase_diagram", "get_pourbaix_diagram",
        "get_thermo_stability", "get_doi",
    ],
    "Electrons and phonons": [
        "get_electronic_bandstructure", "get_electronic_dos_by_id", "get_charge_density_by_id",
        "get_phonon_bandstructure", "get_phonon_dos_by_id",
    ],
    "Properties": [
        "get_elastic_constants", "get_magnetic_data_by_id", "get_dielectric_data_by_id", "get_piezoelectric_data",
        "get_oxidation_states", "get_cohesive_energy",
    ],
    "Compare with experiments": ["get_diffraction_patterns", "get_xRay_absorption_spectra"],
    "Surfaces, films and batteries": [
        "get_surface_properties", "construct_wulff_shape", "get_grain_boundaries", "get_suggested_substrates",
        "get_insertion_electrodes",
    ],
    "Reference data": ["get_atom_reference_data", "get_ion_reference_data_for_chemsys"],
}  # fmt: skip


def cell(text: str) -> str:
    return re.sub(r"\s+", " ", text).replace("|", "\\|").strip()


def type_name(schema: dict, definitions: dict) -> str:
    """A JSON schema type in words a scientist can read."""
    if "$ref" in schema:
        return type_name(definitions[schema["$ref"].split("/")[-1]], definitions)
    if "anyOf" in schema:
        return " or ".join(type_name(s, definitions) for s in schema["anyOf"] if s.get("type") != "null")
    if "enum" in schema:
        return " or ".join(f"`{v}`" for v in schema["enum"])
    if schema.get("type") == "array":
        if "prefixItems" in schema:
            return "[minimum, maximum]"
        return "list of " + type_name(schema.get("items", {}), definitions)
    names = {"string": "text", "integer": "whole number", "number": "number", "boolean": "yes/no", "object": "object"}
    return names.get(schema.get("type"), "any")


def limits(schema: dict) -> str:
    options = [schema, *(s for s in schema.get("anyOf", []))]
    low = next((s[k] for s in options for k in ("minimum", "exclusiveMinimum") if k in s), None)
    high = next((s[k] for s in options for k in ("maximum", "exclusiveMaximum") if k in s), None)
    if low is not None and high is not None:
        return f" Between {low:g} and {high:g}."
    return "" if low is None else f" At least {low:g}."


def default(name: str, schema: dict, required: list[str]) -> str:
    if name in required:
        return "**required**"
    value = schema.get("default")
    if value is None or value == "":
        return "none"
    if isinstance(value, bool):
        return "yes" if value else "no"
    return f"`{', '.join(value) if isinstance(value, list) else value}`"


async def tool_reference() -> str:
    tools = {tool.name: tool for tool in await mcp.list_tools()}
    listed = [name for names in GROUPS.values() for name in names]
    if sorted(listed) != sorted(tools):
        raise SystemExit(f"GROUPS and the tools differ: {sorted(set(listed) ^ set(tools))}")
    lines = [
        GENERATED + "# Tool reference\n",
        f"All {len(tools)} tools. You do not need to know their names: ask your question, and the assistant picks the tools. "
        "This page is for checking what is possible.\n",
    ]
    lines += [f"- [{group}](#{re.sub('[^a-z ]', '', group.lower()).replace(' ', '-')})" for group in GROUPS]
    for group, names in GROUPS.items():
        lines.append(f"\n## {group}")
        for name in names:
            tool, schema = tools[name], tools[name].inputSchema
            lines += [f"\n### {name}\n", re.sub(r"\n[ \t]+", "\n", tool.description.strip()), ""]
            lines += ["| Input | Type | Default | Meaning |", "|---|---|---|---|"]
            for key, value in schema.get("properties", {}).items():
                lines.append(
                    f"| `{key}` | {cell(type_name(value, schema.get('$defs', {})))} "
                    f"| {default(key, value, schema.get('required', []))} "
                    f"| {cell(value.get('description', '') + limits(value))} |"
                )
    return "\n".join(lines) + "\n"


def pages() -> dict[str, str]:
    return {"tools.md": asyncio.run(tool_reference()), "accuracy.md": GENERATED + ACCURACY}


if __name__ == "__main__":
    for filename, text in pages().items():
        (DOCS / filename).write_text(text, encoding="utf-8")
        print(f"wrote docs/{filename}")
