from typing import Annotated

from pydantic import Field

from materials_project_mcp.app import tool
from materials_project_mcp.client import MaterialId, check_id, connect, show_id
from materials_project_mcp.formatting import hkl, join, notes, num, properties, table, yes_no
from materials_project_mcp.plotting import plotting, to_image


@tool
def get_surface_properties(material_id: MaterialId) -> str:
    """Get the energy and work function of each surface, and its share of the crystal's shape."""
    material_id = check_id(material_id)
    with connect() as mpr:
        docs = mpr.materials.surface_properties.search(material_ids=[material_id])
    if not docs or not docs[0].surfaces:
        return f"No surface data found for {material_id}. MP has surfaces for only a small share of materials."
    doc = docs[0]
    surfaces = sorted(doc.surfaces, key=lambda s: s.surface_energy if s.surface_energy is not None else float("inf"))
    return join(
        f"## Surfaces of {doc.pretty_formula} ({material_id})",
        properties(
            [
                ("Weighted surface energy", num(doc.weighted_surface_energy, 2, "J/m²")),
                ("Weighted work function", num(doc.weighted_work_function, 2, "eV")),
                ("Surface energy anisotropy", num(doc.surface_anisotropy)),
            ]
        ),
        table(
            ["Surface (h k l)", "Surface energy (J/m²)", "Work function (eV)", "Share of area", "Reconstructed"],
            [
                [
                    hkl(s.miller_index),
                    num(s.surface_energy, 2),
                    num(s.work_function, 2),
                    None if s.area_fraction is None else f"{s.area_fraction:.1%}",
                    yes_no(s.is_reconstructed),
                ]
                for s in surfaces
            ],
        ),
        notes("Clean surfaces in vacuum. 'Share of area' is the part of the equilibrium (Wulff) shape it covers."),
    )


@tool
def construct_wulff_shape(material_id: MaterialId):
    """Plot the Wulff shape: the equilibrium shape of a crystal particle."""
    material_id = check_id(material_id)
    with connect() as mpr:
        shape = mpr.get_wulff_shape(material_id)
    if shape is None:
        return f"No surface data to build a Wulff shape for {material_id}."

    fractions = shape.area_fraction_dict
    facets = sorted(shape.miller_energy_dict.items(), key=lambda item: -fractions[tuple(item[0])])
    visible = [[hkl(m), num(e, 2), f"{fractions[tuple(m)]:.1%}"] for m, e in facets if fractions[tuple(m)] > 0.0005]
    text = join(
        f"## Wulff shape of {material_id}",
        table(["Facet (h k l)", "Surface energy (J/m²)", "Share of area"], visible),
        properties(
            [
                ("Weighted surface energy", num(shape.weighted_surface_energy, 2, "J/m²")),
                ("Shape factor (sphere = 4.84)", num(shape.shape_factor, 2)),
            ]
        ),
        notes("For a particle at equilibrium in vacuum. Solvents, adsorbates and growth speed change real shapes."),
    )
    with plotting():
        return [text, to_image(shape.get_plot())]


@tool
def get_grain_boundaries(material_id: MaterialId) -> str:
    """Get computed grain boundary energies and works of separation."""
    material_id = check_id(material_id)
    with connect() as mpr:
        docs = mpr.materials.grain_boundaries.search(
            material_ids=[material_id],
            fields=["pretty_formula", "sigma", "type", "gb_plane", "rotation_axis", "rotation_angle", "gb_energy", "w_sep"],
        )
    if not docs:
        return f"No grain boundary data found for {material_id}. MP has it mainly for elemental metals."
    docs = sorted(docs, key=lambda d: d.gb_energy if d.gb_energy is not None else float("inf"))
    return join(
        f"## Grain boundaries of {docs[0].pretty_formula} ({material_id})",
        table(
            [
                "Sigma", "Type", "Plane (h k l)", "Rotation axis", "Angle (°)", "Energy (J/m²)",
                "Work of separation (J/m²)",
            ],
            [
                [
                    f"Σ{d.sigma}",
                    getattr(d.type, "value", d.type),
                    hkl(d.gb_plane),
                    "[" + " ".join(str(i) for i in d.rotation_axis) + "]",
                    num(d.rotation_angle, 1),
                    num(d.gb_energy, 2),
                    num(d.w_sep, 2),
                ]
                for d in docs
            ],
        ),  # fmt: skip
        notes("Lower energy means a more likely boundary. A higher work of separation means it is harder to break."),
    )


@tool
def get_suggested_substrates(
    material_id: MaterialId,
    max_results: Annotated[int, Field(ge=1, le=100, description="Maximum number of substrates to show.")] = 20,
) -> str:
    """Suggest substrates for growing a material as a thin film, smallest shared lattice cell first."""
    material_id = check_id(material_id)
    with connect() as mpr:
        docs = mpr.materials.substrates.search(film_id=show_id(material_id))
    if not docs:
        return f"No substrate suggestions found for {material_id}."

    # A small shared cell is what makes epitaxy practical; strain only separates equal areas.
    # Strain alone would favour huge cells that match by coincidence.
    big = float("inf")
    docs = sorted(docs, key=lambda d: (round(d.area, 1) if d.area else big, d.energy if d.energy is not None else big))
    shown = docs[:max_results]
    return join(
        f"## Suggested substrates for a film of {material_id}",
        f"**Showing {len(shown)} of {len(docs)}, smallest matching area first, then least strain**",
        table(
            [
                "Substrate", "Substrate ID", "Substrate plane", "Film plane", "Matching area (Å²)",
                "Relative strain energy",
            ],
            [
                [d.sub_form, show_id(d.sub_id), f"({d.orient})", f"({d.film_orient})", num(d.area, 1),
                 None if d.energy is None else num(d.energy * 1000, 2)]
                for d in shown
            ],
        ),  # fmt: skip
        notes(
            "Relative strain energy is only for comparing rows: lower is better, and it has no reliable unit.",
            "Based only on how well the lattices fit. Chemical reactions, thermal expansion and cost are not included."
        ),
    )
