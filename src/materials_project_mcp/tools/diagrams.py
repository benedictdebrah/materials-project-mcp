from typing import Annotated

from mcp.server.fastmcp import Image
from mcp.server.fastmcp.exceptions import ToolError
from pydantic import Field

from materials_project_mcp.app import tool
from materials_project_mcp.client import MaterialId, check_id, connect, show_id
from materials_project_mcp.formatting import join, notes, num, properties, table
from materials_project_mcp.plotting import plotting, to_image

MAX_PLOT_ELEMENTS = 3  # the four-element diagram is a 3D figure nobody can read


def _elements(text: str | list[str]) -> list[str]:
    """Element symbols from 'Li-Fe-O' or ['Li', 'Fe', 'O'], checked."""
    from pymatgen.core import Element

    parts = text.replace(",", "-").split("-") if isinstance(text, str) else text
    symbols = list(dict.fromkeys(p.strip() for p in parts if p.strip()))
    wrong = [s for s in symbols if not Element.is_valid_symbol(s)]
    if wrong or not symbols:
        raise ToolError(f"Not element symbols: {', '.join(wrong) or 'none given'}. Write them like 'Li-Fe-O'.")
    return symbols


def _entry_id(entry) -> str:
    """'mp-19770-GGA+U' -> 'mp-19770'."""
    return show_id("-".join(str(entry.entry_id).split("-")[:2]))


@tool
def get_phase_diagram(
    chemsys: Annotated[str, Field(description="2 to 4 elements, e.g. 'Li-Fe-O'.")],
    near_hull: Annotated[
        float, Field(ge=0, le=0.2, description="Also list materials up to this energy above the hull, in eV/atom.")
    ] = 0.025,
) -> list[str | Image]:
    """
    Get the phase diagram of a chemical system: which compounds are stable, with a plot.

    Shows what a sample made of these elements should turn into at equilibrium.
    """
    symbols = _elements(chemsys)
    if not 2 <= len(symbols) <= 4:
        raise ToolError("Give 2 to 4 elements. For one material in a larger system, use get_thermo_stability.")
    name = "-".join(symbols)
    with connect() as mpr:
        diagram = mpr.materials.thermo.get_phase_diagram_from_chemsys("-".join(sorted(symbols)), "GGA_GGA+U_R2SCAN")
    if diagram is None:
        return [f"No phase diagram found for {name}."]

    def order(entry):
        return [-entry.composition.get_atomic_fraction(s) for s in symbols]

    stable = sorted(diagram.stable_entries, key=order)
    close: dict[str, tuple] = {}
    if near_hull:
        for entry in diagram.all_entries:
            if entry in diagram.stable_entries:
                continue
            above = diagram.get_e_above_hull(entry)
            formula = entry.composition.reduced_formula
            if above is not None and above <= near_hull and (formula not in close or above < close[formula][0]):
                close[formula] = (above, entry)
    ranked = sorted(close.values(), key=lambda pair: pair[0])

    parts: list[str | Image] = []
    if len(symbols) <= MAX_PLOT_ELEMENTS:
        from pymatgen.analysis.phase_diagram import PDPlotter

        with plotting():
            axes = PDPlotter(diagram, backend="matplotlib", show_unstable=0).get_plot()
            for label in axes.texts:
                label.set_fontsize(15)  # the default makes neighbouring labels overlap
            axes.set_title(f"{name} phase diagram (0 K)", pad=24, fontsize=16)
            parts.append(to_image(axes, dpi=80))
    limit = 30
    text = join(
        f"## Phase diagram of {name}",
        f"### Stable phases ({len(stable)})",
        table(
            ["Formula", "ID", "Formation energy (eV/atom)"],
            [[e.composition.reduced_formula, _entry_id(e), num(diagram.get_form_energy_per_atom(e))] for e in stable],
        ),
        join(
            f"### Other compositions and polymorphs within {near_hull:g} eV/atom of the hull "
            f"(showing {min(limit, len(ranked))} of {len(ranked)}, best entry per formula)",
            table(
                ["Formula", "ID", "Energy above hull (eV/atom)"],
                [[e.composition.reduced_formula, _entry_id(e), num(above)] for above, e in ranked[:limit]],
            ),
        )
        if ranked
        else "",
        "A plot is only made for 2 or 3 elements." if len(symbols) > MAX_PLOT_ELEMENTS else "",
        notes(
            "Computed at 0 K without pressure. Temperature can change which phases are stable, above all when gases "
            "such as O2 are involved.",
            "Some computed phases have never been made. Check 'Seen experimentally' with search_materials.",
        ),
    )
    return [text, *parts]


@tool
def get_pourbaix_diagram(
    elements: Annotated[
        list[str], Field(min_length=1, max_length=3, description="1 to 3 elements other than O and H, e.g. ['Fe'].")
    ],
    ph: Annotated[float, Field(ge=-2, le=16, description="pH at which to report the stable state.")] = 7,
    potential: Annotated[float, Field(ge=-4, le=4, description="Potential in V against SHE at which to report it.")] = 0,
    material_id: Annotated[
        str | None, Field(description="Optional: also report how unstable this solid is in water at that point.")
    ] = None,
) -> list[str | Image]:
    """
    Get a Pourbaix diagram: what is stable in water at each pH and potential, with a plot.

    Useful for corrosion, electrocatalysis and dissolution. Several elements are mixed in equal amounts,
    or in the ratio of the material if one is given.
    """
    from pymatgen.analysis.pourbaix_diagram import PourbaixDiagram, PourbaixPlotter
    from pymatgen.core import Composition

    symbols = [s for s in _elements(elements) if s not in ("O", "H")]
    if not symbols:
        raise ToolError("Give at least one element other than O and H. Those come from the water.")
    wanted = show_id(check_id(material_id)) if material_id else None
    ratio = None
    with connect() as mpr:
        if wanted:
            docs = mpr.materials.summary.search(material_ids=[wanted], fields=["material_id", "formula_pretty"])
            if not docs:
                return [f"No material found with ID {material_id}."]
            amounts = Composition(docs[0].formula_pretty).get_el_amt_dict()
            symbols = [s for s in amounts if s not in ("O", "H")]
            if not 1 <= len(symbols) <= 3:
                raise ToolError(f"{docs[0].formula_pretty} must have 1 to 3 elements other than O and H.")
            total = sum(amounts[s] for s in symbols)
            ratio = {s: amounts[s] / total for s in symbols}
        entries = mpr.get_pourbaix_entries(symbols)
    diagram = PourbaixDiagram(entries, comp_dict=ratio if len(symbols) > 1 else None, filter_solids=True)
    winner = diagram.get_stable_entry(ph, potential)

    solid = None
    if wanted:
        candidates = [e for e in entries if e.phase_type == "Solid" and _entry_id(e) == wanted]
        if candidates:
            solid = (candidates[0], float(diagram.get_decomposition_energy(candidates[0], ph, potential)))

    with plotting():
        axes = PourbaixPlotter(diagram).get_pourbaix_plot(limits=[[-2, 16], [-3, 3]])
        axes.plot([ph], [potential], marker="o", markersize=18, markerfacecolor="none", markeredgewidth=4,
                  markeredgecolor="tab:orange", zorder=10)  # fmt: skip
        axes.set_title(f"{'-'.join(symbols)} in water, 25 °C", fontsize=22)
        axes.set_ylabel("Potential (V vs SHE)")
        image = to_image(axes, dpi=65)

    domains = sorted({e.name for e in diagram.stable_entries})
    return [
        join(
            f"## Pourbaix diagram of {'-'.join(symbols)}",
            properties(
                [
                    ("Conditions", f"pH {ph:g}, {potential:g} V vs SHE (orange circle)"),
                    ("Stable state", winner.name),
                    (
                        f"{solid[0].name} ({wanted}) at these conditions" if solid else "",
                        f"{num(solid[1])} eV/atom above the stable state" if solid else None,
                    ),
                ]
            ),
            f"{wanted} is not among the solids used for this diagram." if wanted and not solid else "",
            "States on the diagram: " + ", ".join(domains),
            notes(
                "(s) marks a solid, others are dissolved ions, at 10⁻⁶ mol/kg each. The dashed red lines show where "
                "water itself breaks down.",
                "Shows equilibrium only. Slow reactions and protective layers can keep an unstable solid intact; up to "
                "about 0.5 eV/atom has been seen to survive.",
            ),
        ),
        image,
    ]


@tool
def get_piezoelectric_data(material_id: MaterialId) -> str:
    """Get the piezoelectric tensor and its largest response."""
    from materials_project_mcp.analysis.plausibility import plausible
    from materials_project_mcp.formatting import matrix

    material_id = check_id(material_id)
    with connect() as mpr:
        docs = mpr.materials.piezoelectric.search(material_ids=[material_id])
    if not docs:
        return (
            f"No piezoelectric data found for {material_id}. Materials with a centre of symmetry are never "
            "piezoelectric; others may simply not have been calculated."
        )
    doc = docs[0]
    direction = "[" + " ".join(str(i) for i in doc.max_direction) + "]" if doc.max_direction else None
    return join(
        f"## Piezoelectric properties of {doc.formula_pretty} ({material_id})",
        properties([("Largest response e_ij max", num(doc.e_ij_max, 2, "C/m²")), ("Direction (crystal)", direction)]),
        f"Total tensor (C/m², rows x y z, Voigt columns):\n{matrix(doc.total)}" if doc.total else "",
        notes(
            *([] if plausible("piezoelectric", doc.e_ij_max) else ["This value is too large to be real. Do not use it."]),
            "Computed at 0 K for a single crystal. Ceramics and thin films usually respond less.",
        ),
    )
