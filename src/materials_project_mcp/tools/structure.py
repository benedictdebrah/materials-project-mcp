from typing import Annotated, Literal

from pydantic import Field

from materials_project_mcp.app import tool
from materials_project_mcp.client import MaterialId, check_id, connect
from materials_project_mcp.formatting import join, notes, num, properties, table

MAX_SITES = 40


@tool
def get_structure_by_id(
    material_id: MaterialId,
    cif_cell: Annotated[
        Literal["conventional", "primitive"], Field(description="Which cell to write in the CIF file.")
    ] = "conventional",
) -> str:
    """
    Get a crystal structure: space group, lattice parameters, atomic positions and a CIF.

    Lattice parameters are given for both the conventional cell (used in textbooks and XRD)
    and the smaller primitive cell (used in calculations).
    """
    from pymatgen.io.cif import CifWriter
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    material_id = check_id(material_id)
    with connect() as mpr:
        structure = mpr.get_structure_by_material_id(material_id)
    if not structure:
        return f"No structure found for {material_id}."

    symmetry = SpacegroupAnalyzer(structure, symprec=0.1)
    conventional = symmetry.get_conventional_standard_structure()
    primitive = symmetry.get_primitive_standard_structure()

    def cell_row(name, cell):
        a = cell.lattice
        return [name, *(num(x) for x in a.abc), *(num(x, 2) for x in a.angles), num(a.volume, 2), len(cell)]

    sites = SpacegroupAnalyzer(conventional, symprec=0.1).get_symmetrized_structure()
    site_rows = [
        [group[0].species_string, wyckoff, *(num(x, 4) for x in group[0].frac_coords)]
        for group, wyckoff in zip(sites.equivalent_sites, sites.wyckoff_symbols, strict=True)
    ]
    hidden = len(site_rows) - MAX_SITES

    cell = conventional if cif_cell == "conventional" else primitive
    return join(
        f"## Structure of {structure.composition.reduced_formula} ({material_id})",
        properties(
            [
                ("Space group", f"{symmetry.get_space_group_symbol()} (No. {symmetry.get_space_group_number()})"),
                ("Crystal system", symmetry.get_crystal_system()),
                ("Density", num(float(structure.density), 3, "g/cm³")),
            ]
        ),
        table(["Cell", "a (Å)", "b (Å)", "c (Å)", "α (°)", "β (°)", "γ (°)", "Volume (Å³)", "Atoms"],
              [cell_row("Conventional", conventional), cell_row("Primitive", primitive)]),
        "### Atomic positions (conventional cell, one per symmetry-equivalent group)",
        table(["Element", "Wyckoff", "x", "y", "z"], site_rows[:MAX_SITES]),
        f"{hidden} more groups are in the CIF." if hidden > 0 else "",
        f"### CIF ({cif_cell} cell)\n```cif\n{str(CifWriter(cell, symprec=0.1)).strip()}\n```",
        notes("Computed lattice parameters usually differ from measured ones by about 1-2%."),
    )
