from typing import Annotated, Literal

from pydantic import Field

from materials_project_mcp.app import mcp, tool
from materials_project_mcp.client import MaterialId, check_id, connect
from materials_project_mcp.formatting import join, notes, num, table

FUNCTIONALS = {
    "PBE": "Perdew-Burke-Ernzerhof GGA",
    "SCAN": "strongly constrained and appropriately normed meta-GGA",
    "r2SCAN": "regularised-restored SCAN meta-GGA",
}


@tool
def get_atom_reference_data(
    funcs: Annotated[list[Literal["PBE", "SCAN", "r2SCAN"]], Field(min_length=1, description="Functionals to list.")] = [  # noqa: B006
        "PBE"
    ],
    elements: Annotated[list[str] | None, Field(description="Show only these elements, e.g. ['Li', 'O'].")] = None,
) -> str:
    """Get the computed energy of isolated neutral atoms, used as the zero for cohesive energies."""
    with connect() as mpr:
        data = mpr.get_atom_reference_data(funcs=tuple(funcs))
    symbols = sorted({el for energies in data.values() for el in energies if elements is None or el in elements})
    if not symbols:
        return "No reference data found for those elements."
    return join(
        "## Energies of isolated atoms",
        table(["Element", *(f"{f} (eV/atom)" for f in funcs)],
              [[el, *(num(data[f].get(el), 4) for f in funcs)] for el in symbols]),
        "\n".join(f"- {f}: {FUNCTIONALS[f]}" for f in funcs),
        notes("Only compare energies computed with the same functional and pseudopotentials."),
    )


@tool
def get_ion_reference_data_for_chemsys(
    chemsys: Annotated[str | list[str], Field(description="Elements, as 'Li-Fe-O' or ['Li', 'Fe', 'O'].")],
) -> str:
    """Get experimental formation energies of ions in water, used to build Pourbaix diagrams."""
    with connect() as mpr:
        ions = mpr.get_ion_reference_data_for_chemsys(chemsys)
    if not ions:
        return f"No ion reference data found for {chemsys}."

    def shown(entry):
        return entry.get("display") or entry.get("value") if isinstance(entry, dict) else entry

    rows, sources = [], []
    for ion in ions:
        data = ion.get("data", {})
        source = data.get("reference") or "not given"
        if source not in sources:
            sources.append(source)
        rows.append(
            [ion.get("identifier"), shown(data.get("ΔGᶠ")), data.get("RefSolid"), shown(data.get("ΔGᶠRefSolid")),
             sources.index(source) + 1]
        )  # fmt: skip
    return join(
        f"## Aqueous ions: {chemsys if isinstance(chemsys, str) else '-'.join(chemsys)}",
        table(["Ion", "ΔGf of the ion", "Reference solid", "ΔGf of the solid", "Source"], rows),
        "Sources:\n" + "\n".join(f"{i}. {s}" for i, s in enumerate(sources, 1)),
        notes("Experimental Gibbs energies of formation at 25 °C."),
    )


@tool
def get_doi(
    material_id: MaterialId,
    max_references: Annotated[int, Field(ge=0, le=50, description="Maximum number of source papers to list.")] = 10,
) -> str:
    """Get the DOI to cite for a Materials Project entry, and BibTeX for the papers behind its structure."""
    material_id = check_id(material_id)
    with connect() as mpr:
        docs = mpr.doi.search(material_ids=[material_id])
        references = mpr.get_material_id_references(material_id)
    doi = docs[0].doi if docs else None
    if not doi and not references:
        return f"No DOI or references found for {material_id}."
    shown = references[:max_references]
    return join(
        f"## How to cite {material_id}",
        f"Materials Project entry: https://doi.org/{doi}" if doi else "This entry has no DOI yet.",
        join(
            f"### Source papers for the structure (showing {len(shown)} of {len(references)})",
            "```bibtex\n" + "\n".join(ref.strip() for ref in shown) + "\n```",
        )
        if shown
        else "",
        notes("Please also cite the Materials Project itself: https://materialsproject.org/about/cite"),
    )


@mcp.prompt()
def analyse_material(material: str) -> str:
    """Give an overview of one material, from its formula or Materials Project ID."""
    return (
        f"Give me an overview of {material} for a materials scientist. If this is not a Materials Project ID, search "
        "for it first and tell me which polymorph you chose and why. Then cover its structure, thermodynamic stability, "
        "electronic structure, and mechanical, magnetic and dielectric properties where data exists. Give the material "
        "ID and unit with every value, say what is computed rather than measured, and finish with how to cite it."
    )
