"""Background documents and data that a client can attach to a conversation, and ready-made prompts."""

import functools

import anyio.to_thread

from materials_project_mcp.app import mcp
from materials_project_mcp.client import connect

ACCURACY = """# How far to trust Materials Project values

All values are computed with density functional theory (DFT) at 0 K without pressure, unless a tool says otherwise.
Use them to choose what to study, not as measurements.

| Property | What to expect | Watch out for |
|---|---|---|
| Lattice parameters | Usually within 1-2% of experiment | Layered materials, where weak forces matter, are worse |
| Band gap | Usually too small, often by 30-50% | Some semiconductors appear as metals |
| Energy above hull | Good for ranking phases of similar chemistry | Differences of a few tens of meV/atom are within the error |
| Elastic moduli | Often within about 15% of experiment [1] | Failed calculations give impossible values |
| Magnetic ordering | Often only the ferromagnetic state was tried | The real ground state can be antiferromagnetic |
| Phases named from a measured XRD pattern | Often right for mixtures of two phases, less so for three | Experimental. A good fit does not prove the answer |
| Simulated XRD | Good for identifying phases | Peaks shift with the lattice error; no texture or peak widths |
| Battery voltage | Good for comparing materials | Capacity is the theoretical limit |

## Is a material with energy above hull greater than 0 impossible to make?

No. Of the metastable materials seen experimentally, half lie within about 15 meV/atom of the hull and 90% within
about 67 meV/atom [2]. It depends strongly on the chemistry. Equally, a stable material may never have been made.

## Rules for comparing values

1. Compare values computed with the same method. PBE, PBE+U, SCAN and r2SCAN give different energies and band gaps.
2. Check the space group: polymorphs of one formula can have very different properties.
3. "n/a" means not calculated. It does not mean zero.

## Sources

1. M. de Jong et al., Sci. Data 2, 150009 (2015)
2. W. Sun et al., Sci. Adv. 2, e1600225 (2016)

More: https://docs.materialsproject.org/methodology
"""

TOOLS = """# Which tool answers which question

| Question | Tool |
|---|---|
| Which materials contain these elements? | search_materials |
| Which material is best for my purpose? | screen_materials |
| What could replace this material? | find_alternatives |
| How do these candidates compare? | compare_materials |
| I have a CIF. Which material is it? | identify_structure |
| I measured an XRD pattern. What is in my sample? | identify_phases |
| What does the structure look like? | get_structure_by_id, describe_structure |
| Is it stable, and what does it break down into? | get_thermo_stability, get_phase_diagram |
| Does it survive in water? | get_pourbaix_diagram |
| How do I make it? | get_synthesis_recipes |
| Is it a metal or a semiconductor? | get_electronic_bandstructure, get_electronic_dos_by_id |
| Is it dynamically stable? What is its heat capacity? | get_phonon_bandstructure, get_phonon_dos_by_id |
| How stiff is it? | get_elastic_constants |
| Is it magnetic, dielectric or piezoelectric? | get_magnetic_data_by_id, get_dielectric_data_by_id, get_piezoelectric_data |
| Which peaks should I see in XRD? | get_diffraction_patterns |
| What should the X-ray absorption edge look like? | get_xRay_absorption_spectra |
| How good is it as a battery electrode? | get_insertion_electrodes |
| What can I grow it on? | get_suggested_substrates |
| What shape will the crystals have? | construct_wulff_shape, get_surface_properties |
| How do I cite this? | get_doi |
| How can a colleague repeat this? | export_notebook |

A typical study: identify or search, check stability, compare candidates, look at details, cite.
"""


@mcp.resource("materials://guide/accuracy", name="Accuracy guide", mime_type="text/markdown")
def accuracy_guide() -> str:
    """How far computed values can be trusted, and how to compare them."""
    return ACCURACY


@mcp.resource("materials://guide/tools", name="Tool guide", mime_type="text/markdown")
def tool_guide() -> str:
    """Which tool answers which research question."""
    return TOOLS


async def _call(fn, *args) -> str:
    return await anyio.to_thread.run_sync(functools.partial(fn, *args))


@mcp.resource("materials://database", name="Database version", mime_type="text/markdown")
async def database() -> str:
    """The Materials Project database version in use, to report in a paper."""

    def read():
        with connect() as mpr:
            return mpr.db_version

    version = await _call(read)
    return (
        f"Materials Project database version: {version}\n\n"
        "Report this version with your results, because values change between versions.\n"
        "How to cite: https://materialsproject.org/about/cite\n"
    )


@mcp.resource("materials://material/{material_id}", name="Material overview", mime_type="text/markdown")
async def material(material_id: str) -> str:
    """The main properties of one material, e.g. materials://material/mp-149."""
    from materials_project_mcp.tools.screening import overview

    return await _call(overview, [material_id])


@mcp.resource("materials://structure/{material_id}", name="Crystal structure", mime_type="text/markdown")
async def structure(material_id: str) -> str:
    """The structure of one material with a CIF, e.g. materials://structure/mp-149."""
    from materials_project_mcp.tools.structure import get_structure_by_id

    return await _call(get_structure_by_id, material_id)


RULES = "Give the material ID and unit with every value, and say what is computed rather than measured."


@mcp.prompt()
def analyse_material(material: str) -> str:
    """Give an overview of one material, from its formula or Materials Project ID."""
    return (
        f"Give me an overview of {material} for a materials scientist. If this is not a Materials Project ID, search "
        "for it first and tell me which polymorph you chose and why. Then cover its structure, thermodynamic stability, "
        "electronic structure, and mechanical, magnetic and dielectric properties where data exists. "
        f"{RULES} Finish with how to cite it."
    )


@mcp.prompt()
def find_material_for(purpose: str, avoid: str = "nothing in particular") -> str:
    """Find and compare candidate materials for a purpose."""
    return (
        f"Help me find materials for this purpose: {purpose}. Avoid: {avoid}. First say which properties matter and which "
        "limits you will use, allowing for DFT underestimating band gaps. Screen the database, compare the best three to "
        "five side by side, check their stability, and look for published recipes. Recommend one and say what could be "
        f"wrong with that choice. {RULES}"
    )


@mcp.prompt()
def replace_material(material: str, reason: str) -> str:
    """Find a replacement for a material, for example to avoid a toxic element."""
    return (
        f"I want to replace {material} because: {reason}. Find alternatives with a similar structure, compare them with the "
        f"original, and explain what I would gain and lose with each. {RULES}"
    )


@mcp.prompt()
def plan_synthesis(material: str) -> str:
    """Collect what is known about making a material."""
    return (
        f"Help me plan the synthesis of {material}. Check that it is stable and which phases compete with it, collect "
        "published recipes and compare their precursors, temperatures and atmospheres, then list the XRD peaks that would "
        f"confirm success and those of the likeliest impurities. Link every source paper. {RULES}"
    )
