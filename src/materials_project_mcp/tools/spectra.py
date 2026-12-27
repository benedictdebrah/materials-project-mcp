from typing import Annotated, Literal

from pydantic import Field

from materials_project_mcp.analysis.diffraction import powder_peaks
from materials_project_mcp.app import tool
from materials_project_mcp.client import MaterialId, MaterialIds, check_id, connect, show_id
from materials_project_mcp.formatting import hkl, join, notes, num, table
from materials_project_mcp.plotting import plotting, to_image

# Kα1 wavelengths in Å
SOURCES = {"CuKa": 1.54060, "CoKa": 1.78897, "MoKa": 0.70930, "CrKa": 2.28970, "FeKa": 1.93604, "AgKa": 0.55941}
MAX_PEAKS = 40
MAX_SPECTRA = 12


@tool
def get_diffraction_patterns(
    material_id: MaterialId,
    source: Annotated[
        Literal["CuKa", "CoKa", "MoKa", "CrKa", "FeKa", "AgKa"], Field(description="X-ray source of the instrument.")
    ] = "CuKa",
    two_theta_min: Annotated[float, Field(ge=0, lt=180, description="Start of the 2θ range in degrees.")] = 5,
    two_theta_max: Annotated[float, Field(gt=0, le=180, description="End of the 2θ range in degrees.")] = 90,
):
    """Simulate a powder X-ray diffraction (XRD) pattern: peak positions, intensities and hkl."""
    if two_theta_min >= two_theta_max:
        return "two_theta_min must be smaller than two_theta_max."
    material_id = check_id(material_id)
    with connect() as mpr:
        structure = mpr.get_structure_by_material_id(material_id)
    if not structure:
        return f"No structure found for {material_id}."

    peaks = powder_peaks(structure, SOURCES[source], (two_theta_min, two_theta_max))
    formula = structure.composition.reduced_formula
    if not peaks:
        return f"{formula} ({material_id}) has no peaks between {two_theta_min}° and {two_theta_max}°."

    shown = sorted(sorted(peaks, key=lambda p: -p[1])[:MAX_PEAKS])
    text = join(
        f"## Simulated powder XRD of {formula} ({material_id})",
        f"Source: {source}1, wavelength {SOURCES[source]:.4f} Å",
        table(
            ["2θ (°)", "Relative intensity (%)", "d (Å)", "h k l"],
            [[num(x, 2), num(y, 1), num(d, 4), ", ".join(hkl(h) for h in labels)] for x, y, d, labels in shown],
        ),
        f"The {MAX_PEAKS} strongest of {len(peaks)} peaks are listed; the plot shows all." if len(peaks) > MAX_PEAKS
        else "",
        notes(
            "Simulated from a computed structure, whose lattice is typically 1-2% off, so measured peaks can be shifted "
            "by a few tenths of a degree at low angles and a degree or more at high angles.",
            "Intensities assume a randomly oriented powder.",
        ),
    )
    with plotting() as plt:
        fig, ax = plt.subplots(figsize=(9, 4.5))
        ax.vlines([p[0] for p in peaks], 0, [p[1] for p in peaks], lw=1.5)
        for x, y, _, labels in sorted(peaks, key=lambda p: -p[1])[:8]:
            ax.annotate(hkl(labels[0]), (x, y), ha="center", va="bottom", fontsize=8, xytext=(0, 2),
                        textcoords="offset points")
        ax.set(xlabel=f"2θ (°), {source}1", ylabel="Relative intensity (%)", xlim=(two_theta_min, two_theta_max),
               ylim=(0, 112), title=f"Simulated powder XRD: {formula} ({material_id})")
        return [text, to_image(fig)]


@tool
def get_xRay_absorption_spectra(
    material_ids: MaterialIds,
    element: Annotated[str | None, Field(description="Show only spectra of this absorbing element, e.g. 'Fe'.")] = None,
):
    """Plot computed X-ray absorption spectra (XANES, EXAFS, XAFS), one panel per element and edge."""
    import numpy as np

    ids = [check_id(i) for i in material_ids]
    fields = ["formula_pretty", "absorbing_element", "edge", "spectrum_type", "spectrum"]
    found = []
    with connect() as mpr:
        for material_id in ids:
            docs = mpr.materials.xas.search(task_ids=[material_id], fields=fields)
            found += [(material_id, d) for d in docs if element in (None, str(d.absorbing_element))]
    if not found:
        return f"No X-ray absorption spectra found for {', '.join(ids)}" + (f" and {element}." if element else ".")

    def value(x):
        return str(getattr(x, "value", x))

    found.sort(key=lambda item: (item[0], value(item[1].absorbing_element), value(item[1].edge),
                                 value(item[1].spectrum_type)))
    rows, curves = [], []
    for material_id, doc in found:
        energy, absorption = np.asarray(doc.spectrum.x), np.asarray(doc.spectrum.y)
        name = f"{value(doc.absorbing_element)} {value(doc.edge)}-edge {value(doc.spectrum_type)}"
        rows.append([show_id(material_id), doc.formula_pretty, name, f"{energy.min():.0f} – {energy.max():.0f}",
                     num(float(energy[absorption.argmax()]), 1)])
        curves.append((f"{doc.formula_pretty}: {name}", energy, absorption))
    text = join(
        "## X-ray absorption spectra",
        table(["ID", "Formula", "Spectrum", "Energy range (eV)", "Strongest absorption at (eV)"], rows),
        f"The plot shows the first {MAX_SPECTRA} of {len(curves)}. Use `element` to choose." if len(curves) > MAX_SPECTRA
        else "",
        notes("Computed with FEFF. The absolute energy can be off by several eV, so align the edge with your data."),
    )
    curves = curves[:MAX_SPECTRA]
    columns = min(3, len(curves))
    with plotting() as plt:
        fig, axes = plt.subplots(-(-len(curves) // columns), columns, squeeze=False,
                                 figsize=(4.2 * columns, 3 * -(-len(curves) // columns)))
        for ax in axes.flat[len(curves):]:
            ax.set_visible(False)
        for ax, (name, energy, absorption) in zip(axes.flat, curves):
            ax.plot(energy, absorption, lw=1.2)
            ax.set_title(name, fontsize=9)
            ax.set_xlabel("Energy (eV)", fontsize=8)
            ax.set_ylabel("Absorption (arb. units)", fontsize=8)
            ax.tick_params(labelsize=7)
        fig.tight_layout()
        return [text, to_image(fig)]
