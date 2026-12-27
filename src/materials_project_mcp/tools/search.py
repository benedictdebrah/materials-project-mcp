from typing import Annotated

from mcp.server.fastmcp.exceptions import ToolError
from pydantic import Field

from materials_project_mcp.app import tool
from materials_project_mcp.client import connect, show_id
from materials_project_mcp.formatting import join, notes, num, table, yes_no

FIELDS = ["material_id", "formula_pretty", "symmetry", "band_gap", "energy_above_hull", "theoretical"]


@tool
def search_materials(
    elements: Annotated[
        list[str] | None,
        Field(description="Elements it must contain, e.g. ['Si', 'O']. Others may be present; for an exact set use chemsys."),
    ] = None,
    exclude_elements: Annotated[list[str] | None, Field(description="Elements it must not contain, e.g. ['Pb'].")] = None,
    formula: Annotated[
        str | None, Field(description="Formula ('LiFePO4'), anonymous formula ('ABC3') or wildcard ('*2O3').")
    ] = None,
    chemsys: Annotated[
        str | None, Field(description="Exact chemical system: 'Li-Fe-O' finds materials made of exactly these elements.")
    ] = None,
    band_gap_min: Annotated[float | None, Field(ge=0, description="Minimum band gap in eV.")] = None,
    band_gap_max: Annotated[float | None, Field(ge=0, description="Maximum band gap in eV.")] = None,
    energy_above_hull_max: Annotated[
        float | None, Field(ge=0, description="Maximum energy above hull in eV/atom. 0.05 includes near-stable materials.")
    ] = None,
    is_stable: Annotated[
        bool | None, Field(description="True: only on the convex hull. False: only NOT on it. Leave out for both.")
    ] = None,
    max_results: Annotated[int, Field(ge=1, le=200, description="Maximum number of results to show.")] = 50,
) -> str:
    """
    Find materials by composition, band gap and stability. Give at least one filter.

    Results are sorted by energy above hull, most stable first, and the total number of
    matches is always reported.
    """
    if chemsys and "*" not in chemsys:
        chemsys = "-".join(sorted(el.strip() for el in chemsys.split("-")))

    # Arguments for the client, and the same filters as raw API parameters for counting.
    search_args, count_args = {}, {}
    if elements:
        search_args["elements"] = elements
        count_args["elements"] = ",".join(elements)
    if exclude_elements:
        search_args["exclude_elements"] = exclude_elements
        count_args["exclude_elements"] = ",".join(exclude_elements)
    if formula:
        search_args["formula"] = count_args["formula"] = formula
    if chemsys:
        search_args["chemsys"] = count_args["chemsys"] = chemsys
    if band_gap_min is not None or band_gap_max is not None:
        search_args["band_gap"] = (band_gap_min, band_gap_max)
        if band_gap_min is not None:
            count_args["band_gap_min"] = band_gap_min
        if band_gap_max is not None:
            count_args["band_gap_max"] = band_gap_max
    if energy_above_hull_max is not None:
        search_args["energy_above_hull"] = (None, energy_above_hull_max)
        count_args["energy_above_hull_max"] = energy_above_hull_max
    if is_stable is not None:
        search_args["is_stable"] = count_args["is_stable"] = is_stable
    if not search_args:
        raise ToolError("Give at least one filter, such as elements, formula, chemsys or a band gap range.")

    with connect() as mpr:
        summary = mpr.materials.summary
        docs = summary.search(
            **search_args, fields=FIELDS, num_chunks=1, chunk_size=max_results, _sort_fields="energy_above_hull"
        )
        total = summary.count(count_args) if len(docs) == max_results else len(docs)

    filters = ", ".join(f"{name} = {value}" for name, value in count_args.items())
    if not docs:
        return f"No materials found for: {filters}. Try removing or relaxing a filter."

    rows = [
        [
            show_id(doc.material_id),
            doc.formula_pretty,
            doc.symmetry.symbol if doc.symmetry else None,
            num(doc.band_gap),
            num(doc.energy_above_hull),
            None if doc.theoretical is None else yes_no(not doc.theoretical),
        ]
        for doc in docs
    ]
    return join(
        "## Materials search",
        f"Filters: {filters}\n\n**Showing {len(docs)} of {total} matches, most stable first**",
        table(
            ["ID", "Formula", "Space group", "Band gap (eV)", "Energy above hull (eV/atom)", "Seen experimentally"], rows
        ),
        notes(
            "Band gaps are computed with DFT, which usually underestimates them.",
            "'Seen experimentally' means the structure matches an entry in an experimental database.",
        ),
    )
