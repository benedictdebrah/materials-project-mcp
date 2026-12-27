import csv
import io
import re
from typing import Annotated, Literal

from mcp.server.fastmcp.exceptions import ToolError
from pydantic import Field

from materials_project_mcp.analysis.plausibility import LIMITS, plausible
from materials_project_mcp.app import tool
from materials_project_mcp.client import MaterialId, check_id, connect, show_id
from materials_project_mcp.formatting import join, notes, num, table, yes_no


def _vrh(name):
    return lambda doc: (getattr(doc, name) or {}).get("vrh")


def _field(name):
    return lambda doc: getattr(doc, name)


# name -> (label, digits, client argument, raw API parameter, sort field, summary field, value getter)
PROPERTIES = {
    "band_gap": ("Band gap (eV)", 2, "band_gap", "band_gap", "band_gap", "band_gap", _field("band_gap")),
    "bulk_modulus": ("Bulk modulus (GPa)", 0, "k_vrh", "k_vrh", "bulk_modulus.vrh", "bulk_modulus", _vrh("bulk_modulus")),
    "shear_modulus": (
        "Shear modulus (GPa)", 0, "g_vrh", "g_vrh", "shear_modulus.vrh", "shear_modulus", _vrh("shear_modulus"),
    ),
    "dielectric_constant": ("Dielectric constant", 1, "e_total", "e_total", "e_total", "e_total", _field("e_total")),
    "refractive_index": ("Refractive index", 2, "n", "n", "n", "n", _field("n")),
    "piezoelectric": ("Piezoelectric e_ij max (C/m²)", 2, "e_ij_max", "e_ij_max", "e_ij_max", "e_ij_max", _field("e_ij_max")),
    "magnetisation": (
        "Magnetisation (μB/Å³)", 3, "total_magnetization_normalized_vol", "total_magnetization_normalized_vol",
        "total_magnetization_normalized_vol", "total_magnetization_normalized_vol",
        _field("total_magnetization_normalized_vol"),
    ),
    "density": ("Density (g/cm³)", 2, "density", "density", "density", "density", _field("density")),
    "energy_above_hull": (
        "Energy above hull (eV/atom)", 3, "energy_above_hull", "energy_above_hull", "energy_above_hull",
        "energy_above_hull", _field("energy_above_hull"),
    ),
}  # fmt: skip

Property = Literal[
    "band_gap", "bulk_modulus", "shear_modulus", "dielectric_constant", "refractive_index", "piezoelectric",
    "magnetisation", "density", "energy_above_hull",
]  # fmt: skip


def failed_elasticity(mpr, ids: list[str]) -> set[str]:
    """IDs whose elastic calculation is marked failed or mechanically unstable, so its moduli mean nothing."""
    if not ids:
        return set()
    docs = mpr.materials.elasticity.search(material_ids=ids, fields=["material_id", "state", "warnings"])
    return {
        show_id(d.material_id)
        for d in docs
        if (d.state is not None and str(getattr(d.state, "value", d.state)) != "successful")
        or any("negative eigenvalue" in str(getattr(w, "value", w)) for w in d.warnings or [])
    }


def _within(limits, value) -> bool:
    low, high = limits
    return value is not None and (low is None or value >= low) and (high is None or value <= high)


@tool
def screen_materials(
    ranges: Annotated[
        dict[Property, tuple[float | None, float | None]],
        Field(
            description="Property limits as [minimum, maximum], with null for no limit. For example "
            "{'band_gap': [1.1, 1.7], 'bulk_modulus': [100, null]}. Units: band_gap eV, moduli GPa, piezoelectric C/m², "
            "magnetisation μB/Å³, density g/cm³, energy_above_hull eV/atom."
        ),
    ],
    rank_by: Annotated[Property, Field(description="Property to rank the matches by.")] = "energy_above_hull",
    highest_first: Annotated[bool, Field(description="True ranks the highest value first.")] = False,
    elements: Annotated[list[str] | None, Field(description="Elements it must contain.")] = None,
    exclude_elements: Annotated[
        list[str] | None, Field(description="Elements to avoid, e.g. ['Pb', 'Cd', 'Hg'] for toxicity.")
    ] = None,
    max_elements: Annotated[int | None, Field(ge=1, le=10, description="Maximum number of different elements.")] = None,
    experimental_only: Annotated[bool, Field(description="Only materials that have been seen experimentally.")] = False,
    direct_gap_only: Annotated[bool, Field(description="Only materials with a direct band gap.")] = False,
    max_energy_above_hull: Annotated[
        float, Field(ge=0, description="Stability limit in eV/atom. 0 means only stable materials.")
    ] = 0.05,
    max_results: Annotated[int, Field(ge=1, le=100, description="Maximum number of results.")] = 20,
    as_csv: Annotated[bool, Field(description="Return the results as CSV instead of a table.")] = False,
) -> str:
    """
    Find the best materials for a purpose: filter on several properties and rank the matches.

    Values that cannot be real, from failed calculations, are left out automatically.
    """
    if not (ranges or elements or max_elements):
        raise ToolError("Give at least one property range, some elements or max_elements.")

    limits = {"energy_above_hull": (None, max_energy_above_hull), **ranges}
    for name in {rank_by, *ranges} & set(LIMITS):
        low, high = limits.get(name, (None, None))
        floor, ceiling = LIMITS[name]
        limits[name] = (floor if low is None else max(low, floor), ceiling if high is None else min(high, ceiling))
    for name, (low, high) in limits.items():
        if low is not None and high is not None and low > high:
            raise ToolError(f"The range for {name} is empty: the minimum {low} is above the maximum {high}.")

    search, count = {}, {}
    for name, (low, high) in limits.items():
        _, _, argument, raw, *_ = PROPERTIES[name]
        if low is None and high is None:
            continue
        search[argument] = (low, high)
        count |= {f"{raw}_{end}": v for end, v in (("min", low), ("max", high)) if v is not None}
    if elements:
        search["elements"], count["elements"] = elements, ",".join(elements)
    if exclude_elements:
        search["exclude_elements"], count["exclude_elements"] = exclude_elements, ",".join(exclude_elements)
    if max_elements:
        search["num_elements"] = (1, max_elements)
        count |= {"nelements_min": 1, "nelements_max": max_elements}
    if experimental_only:
        search["theoretical"] = count["theoretical"] = False
    if direct_gap_only:
        search["is_gap_direct"] = count["is_gap_direct"] = True

    uses_moduli = bool({rank_by, *ranges} & {"bulk_modulus", "shear_modulus"})
    fetched = min(3 * max_results, 200) if uses_moduli else max_results  # spares, as failed ones are removed
    shown = list(dict.fromkeys([rank_by, *ranges, "band_gap", "energy_above_hull"]))
    with connect() as mpr:
        docs = mpr.materials.summary.search(
            **search,
            fields=["material_id", "formula_pretty", "symmetry", "theoretical", *(PROPERTIES[p][5] for p in shown)],
            num_chunks=1,
            chunk_size=fetched,
            _sort_fields=("-" if highest_first else "") + PROPERTIES[rank_by][4],
        )
        total = mpr.materials.summary.count(count) if len(docs) == fetched else len(docs)
        failed = failed_elasticity(mpr, [show_id(d.material_id) for d in docs]) if uses_moduli else set()
    docs = [d for d in docs if show_id(d.material_id) not in failed][:max_results]

    def describe(name):
        low, high = limits[name]
        label = PROPERTIES[name][0]
        if low is None:
            return f"{label} ≤ {high:g}"
        return f"{label} ≥ {low:g}" if high is None else f"{label} {low:g} to {high:g}"

    rules = [describe(name) for name in limits if limits[name] != (None, None)]
    rules += [f"contains {', '.join(elements)}"] if elements else []
    rules += [f"without {', '.join(exclude_elements)}"] if exclude_elements else []
    rules += [f"at most {max_elements} elements"] if max_elements else []
    rules += ["seen experimentally"] if experimental_only else []
    rules += ["direct band gap"] if direct_gap_only else []
    if not docs:
        return "No materials match:\n" + "\n".join(f"- {r}" for r in rules) + "\n\nTry relaxing one of these."

    headers = ["Rank", "ID", "Formula", "Space group", *(PROPERTIES[p][0] for p in shown), "Seen experimentally"]
    rows = [
        [
            rank,
            show_id(doc.material_id),
            doc.formula_pretty,
            doc.symmetry.symbol if doc.symmetry else None,
            *(num(PROPERTIES[p][6](doc), PROPERTIES[p][1]) for p in shown),
            None if doc.theoretical is None else yes_no(not doc.theoretical),
        ]
        for rank, doc in enumerate(docs, 1)
    ]
    if as_csv:
        buffer = io.StringIO()
        writer = csv.writer(buffer, lineterminator="\n")
        writer.writerow(headers)
        writer.writerows([["" if c in (None, "n/a") else c for c in row] for row in rows])
        body = f"```csv\n{buffer.getvalue().strip()}\n```"
    else:
        body = table(headers, rows)
    order = "highest" if highest_first else "lowest"
    needs_data = sorted({rank_by, *ranges} & {*LIMITS})
    return join(
        "## Screening results",
        "Rules:\n" + "\n".join(f"- {r}" for r in rules),
        f"**Showing {len(docs)} of {total} matches, ranked by {PROPERTIES[rank_by][0]}, {order} first**",
        body,
        notes(
            *(
                [f"Left out {len(failed)} of the first {fetched} because their elastic calculation failed."]
                if failed
                else []
            ),
            *(
                [
                    f"Only materials where {', '.join(n.replace('_', ' ') for n in needs_data)} has been calculated can "
                    "match. That is a small part of the database, so good candidates can be missing."
                ]
                if needs_data
                else []
            ),
            "Everything here is computed. Check the best candidates against measurements before choosing one.",
            "DFT usually underestimates band gaps, so a wanted gap of 1.5 eV can appear as roughly 1 eV.",
        ),
    )


@tool
def find_alternatives(
    material_id: MaterialId,
    exclude_elements: Annotated[
        list[str] | None, Field(description="Elements to avoid, e.g. ['Pb'] or ['Co'].")
    ] = None,
    require_elements: Annotated[list[str] | None, Field(description="Elements it must contain.")] = None,
    band_gap: Annotated[
        tuple[float | None, float | None] | None, Field(description="Band gap limits in eV as [minimum, maximum].")
    ] = None,
    max_energy_above_hull: Annotated[float, Field(ge=0, description="Stability limit in eV/atom.")] = 0.05,
    max_results: Annotated[int, Field(ge=1, le=100, description="Maximum number of results.")] = 15,
) -> str:
    """
    Find replacements for a material, for example without a toxic, rare or expensive element.

    Lists materials where an excluded element is directly swapped for another, and materials
    whose atoms are arranged in a similar way.
    """
    material_id = check_id(material_id)
    fields = ["material_id", "formula_pretty", "symmetry", "elements", "band_gap", "energy_above_hull", "theoretical"]
    with connect() as mpr:
        found = mpr.materials.similarity.search(material_ids=[material_id])
        similar = {show_id(s.task_id): s.dissimilarity for s in (found[0].sim if found else None) or []}
        similar.pop(show_id(material_id), None)
        docs = mpr.materials.summary.search(material_ids=[material_id, *similar], fields=fields)
        original = next((d for d in docs if show_id(d.material_id) == show_id(material_id)), None)
        if original is None:
            return f"No material found with ID {material_id}."
        swapped = []
        for symbol in {str(e) for e in original.elements} & set(exclude_elements or []):
            if len(original.elements) > 1:  # 'CsPbBr3' without Pb -> 'Cs*Br3'
                swapped += mpr.materials.summary.search(
                    formula=re.sub(rf"{symbol}(?![a-z])", "*", original.formula_pretty),
                    energy_above_hull=(None, max_energy_above_hull),
                    fields=fields,
                    num_chunks=1,
                    chunk_size=500,
                    _sort_fields="energy_above_hull",
                )

    def allowed(doc):
        symbols = {str(e) for e in doc.elements or []}
        return (
            not symbols & set(exclude_elements or [])
            and symbols >= set(require_elements or [])
            and _within((None, max_energy_above_hull), doc.energy_above_hull)
            and (band_gap is None or _within(band_gap, doc.band_gap))
        )

    def space_group(doc):
        return doc.symmetry.symbol if doc.symmetry else None

    # One polymorph per formula: the one with the original's space group, else the most stable.
    swaps = {}
    for doc in sorted(filter(allowed, swapped), key=lambda d: (space_group(d) != space_group(original), d.energy_above_hull)):
        swaps.setdefault(doc.formula_pretty, doc)
    swaps = list(swaps.values())
    matches = [doc for doc in docs if show_id(doc.material_id) in similar and allowed(doc)]
    matches.sort(key=lambda d: similar[show_id(d.material_id)])

    name = f"{original.formula_pretty} ({material_id})"
    if not matches and not swaps:
        return (
            f"No alternatives to {name} meet these limits. "
            "Raise max_energy_above_hull, widen the band gap, or try screen_materials."
        )

    def row(doc, rank):
        return [
            rank,
            show_id(doc.material_id),
            doc.formula_pretty,
            space_group(doc),
            num(doc.band_gap, 2),
            num(doc.energy_above_hull),
            None if doc.theoretical is None else yes_no(not doc.theoretical),
        ]

    def listing(found):
        return table(
            ["Rank", "ID", "Formula", "Space group", "Band gap (eV)", "Energy above hull (eV/atom)", "Seen experimentally"],
            [row(original, "original"), *(row(doc, rank) for rank, doc in enumerate(found[:max_results], 1))],
        )

    return join(
        f"## Alternatives to {name}",
        join(
            "### Same formula with the element swapped",
            f"**Showing {min(len(swaps), max_results)} of {len(swaps)}, same space group first, then most stable**",
            listing(swaps),
        )
        if swaps
        else "",
        join(
            "### Similar structure",
            f"**Showing {min(len(matches), max_results)} of {len(matches)}, most similar first** "
            f"(from the {len(similar)} most similar structures in the database)",
            listing(matches),
        )
        if matches
        else "",
        notes(
            "Similar means a similar arrangement of atoms around each other. Similar properties are likely but not "
            "certain, so compare the candidates with compare_materials.",
            "Band gaps are computed with DFT, which usually underestimates them.",
        ),
    )


@tool
def compare_materials(
    material_ids: Annotated[
        list[str], Field(min_length=2, max_length=8, description="2 to 8 Materials Project IDs to compare.")
    ],
) -> str:
    """
    Compare materials side by side: structure, stability, electronic, mechanical and other properties.

    Warns when the band gaps come from different methods and so should not be compared directly.
    """
    return overview(material_ids)


def overview(material_ids: list[str]) -> str:
    """A table with one column per material and one row per property."""
    ids = list(dict.fromkeys(show_id(check_id(i)) for i in material_ids))
    with connect() as mpr:
        found = {
            show_id(d.material_id): d
            for d in mpr.materials.summary.search(
                material_ids=ids,
                fields=[
                    "material_id", "formula_pretty", "symmetry", "density", "volume", "nsites", "theoretical",
                    "energy_above_hull", "formation_energy_per_atom", "band_gap", "is_gap_direct", "is_metal",
                    "ordering", "total_magnetization_normalized_formula_units", "bulk_modulus", "shear_modulus",
                    "homogeneous_poisson", "e_total", "n", "e_ij_max", "possible_species", "origins",
                ],
            )
        }  # fmt: skip
        docs = [found[i] for i in ids if i in found]
        if not docs:
            return f"No materials found for {', '.join(ids)}."
        sources = {
            show_id(d.material_id): str(o.task_id)
            for d in docs
            for o in d.origins or []
            if o.name == "electronic_structure" and o.task_id
        }
        tasks = (
            mpr.materials.tasks.search(task_ids=list(sources.values()), fields=["task_id", "run_type"])
            if sources
            else []
        )
        bad_moduli = failed_elasticity(mpr, [show_id(d.material_id) for d in docs if d.bulk_modulus or d.shear_modulus])
    run_types = {str(t.task_id): str(getattr(t.run_type, "value", t.run_type)) for t in tasks}
    methods = {i: run_types.get(task) for i, task in sources.items()}
    failed = []

    def value(name, digits):
        def get(doc):
            number = PROPERTIES[name][6](doc)
            unusable = name.endswith("modulus") and number is not None and show_id(doc.material_id) in bad_moduli
            if unusable or not plausible(name, number):
                failed.append(f"{name.replace('_', ' ')} of {show_id(doc.material_id)}")
                return "failed calculation"
            return num(number, digits)

        return get

    def gap_type(doc):
        return "metal" if doc.is_metal else None if doc.is_gap_direct is None else (
            "direct" if doc.is_gap_direct else "indirect")  # fmt: skip

    lines = {
        "ID": lambda d: show_id(d.material_id),
        "Space group": lambda d: d.symmetry.symbol if d.symmetry else None,
        "Seen experimentally": lambda d: None if d.theoretical is None else yes_no(not d.theoretical),
        "Energy above hull (eV/atom)": lambda d: num(d.energy_above_hull),
        "Formation energy (eV/atom)": lambda d: num(d.formation_energy_per_atom),
        "Density (g/cm³)": lambda d: num(d.density, 2),
        "Volume per atom (Å³)": lambda d: num(d.volume / d.nsites, 2) if d.volume and d.nsites else None,
        "Band gap (eV)": lambda d: num(d.band_gap, 2),
        "Gap type": gap_type,
        "Band gap method": lambda d: methods.get(show_id(d.material_id)),
        "Magnetic ordering": lambda d: str(getattr(d.ordering, "value", d.ordering)) if d.ordering else None,
        "Magnetisation (μB/formula unit)": lambda d: num(d.total_magnetization_normalized_formula_units, 2),
        "Bulk modulus (GPa)": value("bulk_modulus", 0),
        "Shear modulus (GPa)": value("shear_modulus", 0),
        "Poisson ratio": lambda d: None if show_id(d.material_id) in bad_moduli else num(d.homogeneous_poisson, 2),
        "Dielectric constant": value("dielectric_constant", 1),
        "Refractive index": value("refractive_index", 2),
        "Piezoelectric e_ij max (C/m²)": value("piezoelectric", 2),
        "Species": lambda d: ", ".join(d.possible_species) if d.possible_species else None,
    }
    rows = [[label, *(get(d) for d in docs)] for label, get in lines.items()]
    rows = [r for r in rows if any(cell not in (None, "n/a") for cell in r[1:])]
    used = {methods.get(show_id(d.material_id)) for d in docs} - {None}
    missing = [i for i in ids if i not in found]
    return join(
        "## " + ("Comparison: " if len(docs) > 1 else "Overview: ") + ", ".join(d.formula_pretty for d in docs),
        table(["Property", *(d.formula_pretty for d in docs)], rows),
        f"Not found: {', '.join(missing)}." if missing else "",
        notes(
            *(
                [f"The band gaps come from different methods ({', '.join(sorted(used))}). Do not compare them directly."]
                if len(used) > 1
                else []
            ),
            *([f"Left out because the calculation failed: {', '.join(failed)}."] if failed else []),
            "Computed with DFT at 0 K. Band gaps are usually underestimated. 'n/a' means not calculated, not zero.",
        ),
    )
