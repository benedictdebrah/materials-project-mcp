"""Tools that start from the user's own sample: matching, describing and making it."""

from typing import Annotated, Literal

from mcp.server.fastmcp.exceptions import ToolError
from pydantic import Field

from materials_project_mcp.app import tool
from materials_project_mcp.client import MaterialId, check_id, connect, show_id
from materials_project_mcp.formatting import join, notes, num, properties, table, yes_no

FIELDS = ["material_id", "formula_pretty", "symmetry", "volume", "nsites", "energy_above_hull", "theoretical"]


@tool
def identify_structure(
    structure: Annotated[str, Field(max_length=500_000, description="The full text of a CIF or POSCAR file.")],
    file_format: Annotated[Literal["cif", "poscar"], Field(description="Format of the text.")] = "cif",
) -> str:
    """Match your own crystal structure, from a CIF or POSCAR, to materials in the database."""
    from pymatgen.core import Structure
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    try:
        own = Structure.from_str(structure, fmt=file_format, primitive=True)
    except Exception as error:
        raise ToolError(f"This text could not be read as {file_format.upper()}: {str(error)[:200]}") from error
    if not own.is_ordered:
        raise ToolError(
            "This structure has partly occupied sites, which cannot be matched to the ordered structures in the "
            "database. Try search_materials with the formula of the ordered parent compound."
        )
    own.remove_oxidation_states()
    formula, per_atom = own.composition.reduced_formula, own.volume / len(own)
    with connect() as mpr:
        found = mpr.find_structure(own, allow_multiple_results=True)
        ids = [found] if isinstance(found, str) else list(found or [])
        summary = mpr.materials.summary
        docs = summary.search(material_ids=ids, fields=FIELDS) if ids else summary.search(formula=formula, fields=FIELDS)

    docs = sorted(docs, key=lambda d: d.energy_above_hull if d.energy_above_hull is not None else 99)[:15]
    rows = [
        [
            show_id(d.material_id),
            d.formula_pretty,
            d.symmetry.symbol if d.symmetry else None,
            f"{(per_atom / (d.volume / d.nsites) - 1):+.1%}" if d.volume and d.nsites else None,
            num(d.energy_above_hull),
            None if d.theoretical is None else yes_no(not d.theoretical),
        ]
        for d in docs
    ]
    headers = ["ID", "Formula", "Space group", "Your volume compared", "Energy above hull (eV/atom)", "Seen experimentally"]
    if ids:
        verdict = "**Match found.** The atoms are arranged the same way in:"
    elif rows:
        verdict = f"**No match for this structure.** The database has these other structures of {formula}:"
    else:
        verdict = f"**No match**, and the database has no material with the formula {formula}."
    return join(
        f"## Identification of {formula}",
        properties(
            [
                ("Your space group", SpacegroupAnalyzer(own, symprec=0.1).get_space_group_symbol()),
                ("Your volume per atom", num(per_atom, 2, "Å³")),
            ]
        ),
        verdict,
        table(headers, rows) if rows else "",
        notes(
            "Computed volumes usually differ from measured ones by a few percent. A larger difference can mean doping, "
            "strain or another composition."
        )
        if rows
        else "",
    )


@tool
def describe_structure(material_id: MaterialId) -> str:
    """Describe a crystal structure in words: how each atom is surrounded, with bond lengths."""
    material_id = check_id(material_id)
    with connect() as mpr:
        texts = mpr.materials.robocrys.search_docs(material_ids=[material_id], fields=["description"])
        bonds = mpr.materials.bonds.search(material_ids=[material_id], fields=["formula_pretty", "bond_types"])
    if not texts and not bonds:
        return f"No structure description found for {material_id}."
    text = texts[0].description if texts else ""
    for wrong, right in (("an edgeedge", "an edge"), ("a cornercorner", "a corner"), ("a faceface", "a face")):
        text = text.replace(wrong, right)
    lengths = (bonds[0].bond_types if bonds else None) or {}
    return join(
        f"## Structure of {bonds[0].formula_pretty if bonds else material_id} ({material_id})",
        " ".join(text.split()),
        table(
            ["Bond", "Shortest (Å)", "Average (Å)", "Longest (Å)"],
            [[pair, num(min(v), 3), num(sum(v) / len(v), 3), num(max(v), 3)] for pair, v in lengths.items() if v],
        )
        if lengths
        else "",
        notes("Generated automatically from the computed structure. Which atoms count as bonded is a judgement."),
    )


def _amount(values) -> str:
    """'850 °C' or '500-900 °C' from text-mined conditions."""
    shown = []
    for v in values or []:
        low, high = v.min_value, v.max_value
        if low is None and high is None:
            continue
        low, high = (high if low is None else low), (low if high is None else high)
        shown.append(f"{low:g} {v.units}" if low == high else f"{low:g}-{high:g} {v.units}")
    return ", ".join(shown)


@tool
def get_synthesis_recipes(
    formula: Annotated[str, Field(description="Formula of the material to make, e.g. 'LiFePO4'.")],
    max_results: Annotated[int, Field(ge=1, le=20, description="Maximum number of recipes.")] = 5,
) -> str:
    """Find published ways to make a material: precursors, heating steps and the source paper."""
    with connect() as mpr:
        docs = mpr.materials.synthesis.search(target_formula=formula, num_chunks=1, chunk_size=100)
    if not docs:
        return f"No published recipes found for {formula}. The collection covers only part of the literature."

    def steps(doc):
        lines = []
        for operation in doc.operations or []:
            conditions = operation.conditions
            temperature, hours = _amount(conditions.heating_temperature), _amount(conditions.heating_time)
            atmosphere = ", ".join(dict.fromkeys(conditions.heating_atmosphere or []))
            detail = ", ".join(
                part
                for part in (
                    temperature and f"at {temperature}",
                    hours and f"for {hours}",
                    atmosphere and f"in {atmosphere}",
                    conditions.mixing_media and f"with {conditions.mixing_media}",
                )
                if part
            )
            if detail:
                lines.append(f"- {operation.token} {detail}")
        return lines

    # Recipes with the most usable conditions first.
    recipes = sorted(((doc, steps(doc)) for doc in docs), key=lambda pair: -len(pair[1]))
    complete = sum(1 for _, lines in recipes if lines)
    count = f"{len(docs)}" if len(docs) < 100 else "at least 100"
    return join(
        f"## Published recipes for {formula}",
        f"**Showing {min(max_results, len(recipes))} of {count}, most detailed first** ({complete} give conditions)",
        *(
            join(
                f"### {number}. {getattr(doc.synthesis_type, 'value', doc.synthesis_type)}",
                f"Reaction: {doc.reaction_string}",
                "\n".join(lines) if lines else "No temperatures or times were extracted.",
                f"Source: https://doi.org/{doc.doi}" if doc.doi else "",
            )
            for number, (doc, lines) in enumerate(recipes[:max_results], 1)
        ),
        notes(
            "Extracted from papers by software, so steps can be wrong or missing. Read the paper before using a recipe.",
            "This is not safety advice. Check the hazards of every precursor and by-product.",
        ),
    )
