from materials_project_mcp.app import tool
from materials_project_mcp.client import MaterialId, check_id, connect
from materials_project_mcp.formatting import join, notes, num, properties, table, yes_no
from materials_project_mcp.plotting import plotting, to_image

IMAGINARY_THZ = -0.1  # smaller negative values are usually numerical noise near Γ
METHODS = {"pheasy": "pheasy (finite displacements)", "dfpt": "DFPT (perturbation theory)"}


def fetch(getter, material_id: str):
    """
    Fetch phonon data, preferring the newer "pheasy" dataset over "dfpt".

    Returns (data, method), or (None, None) if the material has no phonon data.
    """
    from mp_api.client.core import MPRestError

    for method in METHODS:
        try:
            data = getter(material_id, phonon_method=method)
        except MPRestError as error:
            if not str(error).startswith("No "):  # e.g. "No dfpt phonon data for ..."
                raise
            continue
        if data:
            return data, method
    return None, None


@tool
def get_phonon_bandstructure(material_id: MaterialId):
    """Plot the phonon band structure and report whether the structure is dynamically stable."""
    from pymatgen.phonon.plotter import PhononBSPlotter

    material_id = check_id(material_id)
    with connect() as mpr:
        data, method = fetch(mpr.get_phonon_bandstructure_by_material_id, material_id)
    if not data:
        return f"No phonon band structure found for {material_id}."

    bands = data.to_pmg
    lowest, highest = float(bands.bands.min()), float(bands.bands.max())
    unstable = lowest < IMAGINARY_THZ
    formula = bands.structure.composition.reduced_formula if bands.structure else material_id
    text = join(
        f"## Phonon band structure of {formula} ({material_id})",
        properties(
            [
                ("Highest frequency", num(highest, 2, "THz")),
                ("Lowest frequency", num(lowest, 2, "THz")),
                ("Imaginary modes", yes_no(unstable)),
                ("Method", METHODS[method]),
            ]
        ),
        notes(
            "Imaginary modes are plotted as negative frequencies. They suggest this structure would distort into "
            "another one at 0 K, though it may still exist at higher temperature."
        )
        if unstable
        else "No imaginary modes, so the structure is dynamically stable at 0 K.",
    )
    with plotting():
        ax = PhononBSPlotter(bands).get_plot()
        ax.set_title(f"{formula} ({material_id})", fontsize=22)
        return [text, to_image(ax, dpi=70)]


@tool
def get_phonon_dos_by_id(material_id: MaterialId):
    """Plot the phonon density of states, with heat capacity and zero-point energy."""
    material_id = check_id(material_id)
    with connect() as mpr:
        data, method = fetch(mpr.get_phonon_dos_by_material_id, material_id)
    if not data:
        return f"No phonon density of states found for {material_id}."

    dos = data.to_pmg
    structure = getattr(dos, "structure", None)
    formula = structure.composition.reduced_formula if structure else material_id
    thermo = ""
    if structure:
        rows = [
            [t, num(dos.cv(t, structure=structure), 2), num(dos.entropy(t, structure=structure), 2)]
            for t in (100, 300, 500, 1000)
        ]
        zero_point = dos.zero_point_energy(structure=structure) / 1000
        thermo = join(
            f"Zero-point energy: {num(zero_point, 2, 'kJ/mol')} per formula unit of {formula}",
            table(["Temperature (K)", "Heat capacity Cv (J/mol/K)", "Vibrational entropy (J/mol/K)"], rows),
            notes("Per mole of formula units, in the harmonic approximation, which ignores thermal expansion."),
        )
    occupied = dos.frequencies[dos.densities > 0.001 * dos.densities.max()]  # the grid extends past the last mode
    unstable = float(occupied.min()) < IMAGINARY_THZ
    text = join(
        f"## Phonon density of states of {formula} ({material_id})",
        properties([("Highest frequency", num(float(occupied.max()), 2, "THz")), ("Imaginary modes", yes_no(unstable)),
                    ("Method", METHODS[method])]),
        thermo,
        notes("Imaginary modes are left out of the energies above, so treat them as rough estimates.") if unstable else "",
    )
    with plotting() as plt:
        fig, ax = plt.subplots(figsize=(8, 5))
        ax.fill_between(dos.frequencies, dos.densities, alpha=0.35)
        ax.plot(dos.frequencies, dos.densities, lw=1.2)
        ax.set(xlabel="Frequency (THz)", ylabel="Phonon density of states (states/THz/cell)",
               title=f"Phonon density of states: {formula} ({material_id})")
        ax.set_ylim(bottom=0)
        return [text, to_image(fig)]
