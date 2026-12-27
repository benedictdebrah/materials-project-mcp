from typing import Annotated, Literal

import numpy as np
from pydantic import Field

from materials_project_mcp.analysis.dos import dos_window, summarize_dos
from materials_project_mcp.app import tool
from materials_project_mcp.client import MaterialId, check_id, connect
from materials_project_mcp.formatting import join, notes, num, properties, yes_no
from materials_project_mcp.plotting import plotting, to_image

GAP_NOTE = "Band gaps are computed with DFT, which usually underestimates them, often by 30-50%."


def _missing(material_id, error, what):
    """Return a plain answer if MP has no such data, and re-raise any other problem."""
    if str(error).startswith("No "):
        return f"No {what} found for {material_id}."
    raise error


@tool
def get_electronic_bandstructure(
    material_id: MaterialId,
    path_type: Annotated[
        Literal["setyawan_curtarolo", "hinuma", "latimer_munro"],
        Field(description="Convention for the path through reciprocal space. They differ in route and labels only."),
    ] = "setyawan_curtarolo",
):
    """Plot the electronic band structure, with the band gap and whether it is direct."""
    from emmet.core.band_theory import BSPathType
    from mp_api.client.core import MPRestError
    from pymatgen.electronic_structure.plotter import BSPlotter

    material_id = check_id(material_id)
    try:
        with connect() as mpr:
            bands = mpr.get_bandstructure_by_material_id(material_id, path_type=BSPathType(path_type))
    except MPRestError as error:
        return _missing(material_id, error, f"{path_type} band structure")
    if not bands:
        return f"No {path_type} band structure found for {material_id}."

    metal = bands.is_metal()
    gap = bands.get_band_gap()
    formula = bands.structure.composition.reduced_formula if bands.structure else material_id
    text = join(
        f"## Band structure of {formula} ({material_id})",
        properties(
            [
                ("Metal", yes_no(metal)),
                ("Band gap", None if metal else num(gap["energy"], 3, "eV")),
                ("Gap type", None if metal else "direct" if gap["direct"] else "indirect"),
                ("Transition", None if metal else (gap["transition"] or "").replace("\\Gamma", "Γ")),
                ("Spin-polarised", yes_no(bands.is_spin_polarized)),
                ("Path convention", path_type),
            ]
        ),
        "" if metal else notes(GAP_NOTE),
    )
    with plotting():
        ax = BSPlotter(bands).get_plot()
        if legend := ax.get_legend():
            legend.remove()
        ax.set_title(f"{formula} ({material_id})", fontsize=22)
        return [text, to_image(ax, dpi=70)]


@tool
def get_electronic_dos_by_id(material_id: MaterialId):
    """Plot the electronic density of states, with the band gap and band edges."""
    from mp_api.client.core import MPRestError

    material_id = check_id(material_id)
    try:
        with connect() as mpr:
            dos = mpr.get_dos_by_material_id(material_id)
    except MPRestError as error:
        return _missing(material_id, error, "density of states")
    if not dos:
        return f"No density of states found for {material_id}."

    info = summarize_dos(dos)
    metal = info["gap"] == 0
    text = join(
        f"## Electronic density of states of {material_id}",
        properties(
            [
                ("Gap in the density of states", "none (metallic)" if metal else num(info["gap"], 2, "eV")),
                ("Valence band maximum", None if metal else num(info["vbm"], 2, "eV")),
                ("Conduction band minimum", None if metal else num(info["cbm"], 2, "eV")),
                ("Fermi level", num(dos.efermi, 2, "eV")),
                ("Spin-polarised", yes_no(len(dos.densities) > 1)),
            ]
        ),
        notes(
            "Absolute energies are only comparable within this calculation.",
            *([] if metal else [GAP_NOTE + " For the gap, prefer get_electronic_bandstructure: the density "
                                "of states uses a coarser grid and can miss the band edges."]),
        ),
    )
    energies, densities = dos_window(dos, info["zero"], -8, 8)
    with plotting() as plt:
        fig, ax = plt.subplots(figsize=(8, 5))
        for sign, label, values in zip((1, -1), ("Spin up", "Spin down"), densities.values()):
            ax.fill_between(energies, sign * values, alpha=0.35)
            ax.plot(energies, sign * values, lw=1.2, label=label)
        ax.axvline(0, color="black", ls="--", lw=1)
        ax.set(
            xlabel="Energy − E(Fermi) (eV)" if metal else "Energy − E(valence band maximum) (eV)",
            ylabel="Density of states (states/eV/cell)",
            title=f"Electronic density of states: {material_id}",
            xlim=(-8, 8),
        )
        if len(densities) > 1:
            ax.legend()
        else:
            ax.set_ylim(bottom=0)
        return [text, to_image(fig)]


@tool
def get_charge_density_by_id(material_ids: MaterialId):
    """
    Summarise the valence charge density: electron count, range and spin.

    The full grid has hundreds of thousands of points, so this gives a summary and a plot
    of the density averaged along each lattice direction. Slower than most tools.
    """
    from mp_api.client.core import MPRestError

    material_id = check_id(material_ids)
    try:
        with connect() as mpr:
            density = mpr.get_charge_density_from_material_id(material_id)
    except MPRestError as error:
        return _missing(material_id, error, "charge density")
    if not density:
        return f"No charge density found for {material_id}."

    structure = density.structure
    total = density.data["total"]  # electrons per cell volume at each grid point
    per_volume = total / structure.volume
    spin = density.data.get("diff")
    text = join(
        f"## Charge density of {structure.composition.reduced_formula} ({material_id})",
        properties(
            [
                ("Grid", " × ".join(str(n) for n in total.shape)),
                ("Cell", structure.composition.formula),
                ("Cell volume", num(structure.volume, 2, "Å³")),
                ("Valence electrons in the cell", num(float(total.mean()), 2)),
                ("Average density", num(float(per_volume.mean()), 4, "e/Å³")),
                ("Lowest density", num(float(per_volume.min()), 4, "e/Å³")),
                ("Highest density", num(float(per_volume.max()), 4, "e/Å³")),
                ("Spin-polarised", yes_no(density.is_spin_polarized)),
                ("Net magnetic moment", None if spin is None else num(float(np.mean(spin)), 2, "μB per cell")),
            ]
        ),
        notes("Only valence electrons are included, and values close to the nuclei are not physical."),
    )
    with plotting() as plt:
        fig, ax = plt.subplots(figsize=(8, 4.5))
        for axis, name in enumerate("abc"):
            others = tuple(i for i in range(3) if i != axis)
            profile = per_volume.mean(axis=others)
            ax.plot(np.arange(len(profile)) / len(profile), profile, label=f"along {name}")
        ax.set(xlabel="Fractional position", ylabel="Planar-average density (e/Å³)", xlim=(0, 1),
               title=f"Valence charge density: {structure.composition.reduced_formula} ({material_id})")
        ax.legend()
        return [text, to_image(fig)]
