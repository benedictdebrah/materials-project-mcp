from typing import Annotated, Literal

from pydantic import Field

from materials_project_mcp.app import tool
from materials_project_mcp.client import MaterialIds, check_id, connect, show_id
from materials_project_mcp.formatting import join, notes, num, table, yes_no


def _verdict(hull: float | None) -> str:
    if hull is None:
        return "n/a"
    if hull <= 0:
        return "stable"
    return "near-stable" if hull <= 0.05 else "metastable or unstable"


def _reduced(formula: str) -> str:
    from pymatgen.core import Composition

    return Composition(formula).reduced_formula


@tool
def get_thermo_stability(
    material_ids: MaterialIds,
    thermo_types: Annotated[
        list[Literal["GGA_GGA+U_R2SCAN", "GGA_GGA+U", "R2SCAN"]],
        Field(description="Which set of calculations to use. The default mixes all of them and suits most cases."),
    ] = ["GGA_GGA+U_R2SCAN"],  # noqa: B006
) -> str:
    """Get thermodynamic stability: energy above hull, formation energy and what it decomposes into."""
    ids = [check_id(i) for i in material_ids]
    with connect() as mpr:
        docs = mpr.materials.thermo.search(
            material_ids=ids,
            thermo_types=thermo_types,
            fields=[
                "material_id", "formula_pretty", "energy_above_hull", "formation_energy_per_atom", "is_stable",
                "thermo_type", "decomposes_to",
            ],
        )  # fmt: skip
    if not docs:
        return f"No thermodynamic data found for {', '.join(ids)}."

    rows, products = [], []
    for doc in sorted(docs, key=lambda d: d.energy_above_hull or 0):
        name = show_id(doc.material_id)
        rows.append(
            [
                name,
                doc.formula_pretty,
                yes_no(doc.is_stable),
                num(doc.energy_above_hull),
                _verdict(doc.energy_above_hull),
                num(doc.formation_energy_per_atom),
                getattr(doc.thermo_type, "value", doc.thermo_type),
            ]
        )
        if doc.decomposes_to:
            into = " + ".join(
                f"{p.amount:.0%} {_reduced(p.formula)} ({show_id(p.material_id)})" for p in doc.decomposes_to
            )
            products.append(f"- {doc.formula_pretty} ({name}) → {into}")
    found = {row[0] for row in rows}
    missing = [i for i in ids if show_id(i) not in found]
    return join(
        "## Thermodynamic stability",
        table(
            [
                "ID", "Formula", "On the hull", "Energy above hull (eV/atom)", "Verdict",
                "Formation energy (eV/atom)", "Calculations",
            ],
            rows,
        ),  # fmt: skip
        "Decomposition into stable phases (share of atoms):\n" + "\n".join(products) if products else "",
        f"No data for: {', '.join(missing)}." if missing else "",
        notes(
            "Computed at 0 K without pressure. Materials up to about 0.05 eV/atom above the hull are often still made "
            "in the lab, so this is a guide, not a limit."
        ),
    )
