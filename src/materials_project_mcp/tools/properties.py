from typing import Annotated, Literal

from pydantic import Field

from materials_project_mcp.analysis.plausibility import plausible
from materials_project_mcp.app import tool
from materials_project_mcp.client import MaterialId, MaterialIds, check_id, connect, show_id
from materials_project_mcp.formatting import join, matrix, notes, num, properties, table

ORDERINGS = {
    "NM": "non-magnetic",
    "FM": "ferromagnetic",
    "AFM": "antiferromagnetic",
    "FiM": "ferrimagnetic",
    "Unknown": "unknown",
}


def _text(value) -> str:
    """The plain value of an enum or string."""
    return str(getattr(value, "value", value))


def _without_data(ids: list[str], docs, what: str) -> str:
    """Name the requested materials that have no data, so they are not silently dropped."""
    found = {show_id(doc.material_id) for doc in docs}
    missing = [i for i in ids if show_id(i) not in found]
    return f"No {what} for: {', '.join(missing)}." if missing else ""


@tool
def get_elastic_constants(material_ids: MaterialIds) -> str:
    """Get mechanical properties: bulk, shear and Young's modulus, Poisson ratio and elastic tensor."""
    ids = [check_id(i) for i in material_ids]
    with connect() as mpr:
        docs = mpr.materials.elasticity.search(
            material_ids=ids,
            fields=[
                "material_id", "formula_pretty", "bulk_modulus", "shear_modulus", "homogeneous_poisson",
                "universal_anisotropy", "debye_temperature", "sound_velocity", "thermal_conductivity",
                "elastic_tensor", "state", "warnings",
            ],
        )  # fmt: skip
    parts = []
    for doc in docs:
        bulk, shear = doc.bulk_modulus, doc.shear_modulus
        k, g = (bulk.vrh if bulk else None), (shear.vrh if shear else None)
        young = 9 * k * g / (3 * k + g) if k and g and 3 * k + g else None
        sound, heat = doc.sound_velocity, doc.thermal_conductivity

        def modulus(m):
            return m and f"{num(m.vrh, 1)} GPa (Voigt {num(m.voigt, 1)}, Reuss {num(m.reuss, 1)})"

        values = properties(
            [
                ("Bulk modulus K", modulus(bulk)),
                ("Shear modulus G", modulus(shear)),
                ("Young's modulus E", num(young, 1, "GPa")),
                ("Poisson ratio", num(doc.homogeneous_poisson)),
                ("K/G (Pugh ratio)", num(k / g, 2) if k and g else None),
                ("Universal anisotropy (0 = isotropic)", num(doc.universal_anisotropy)),
                ("Debye temperature", num(doc.debye_temperature, 0, "K")),
                ("Sound velocity, longitudinal", num(sound.longitudinal, 0, "m/s") if sound else None),
                ("Sound velocity, transverse", num(sound.transverse, 0, "m/s") if sound else None),
                ("Minimum thermal conductivity (Clarke)", num(heat.clarke, 2, "W/m/K") if heat else None),
                ("Minimum thermal conductivity (Cahill)", num(heat.cahill, 2, "W/m/K") if heat else None),
            ]
        )
        tensor = doc.elastic_tensor.ieee_format if doc.elastic_tensor else None
        warnings = [f"MP warning: {_text(w)}" for w in doc.warnings or []]
        if doc.state is not None and _text(doc.state) != "successful":
            warnings.append(f"The elastic calculation is marked '{_text(doc.state)}'.")
        if (k is not None and k <= 0) or (g is not None and g <= 0):
            warnings.append("A negative modulus means the fit failed or the structure is unstable. Do not use it.")
        if not (plausible("bulk_modulus", max(k or 0, 0)) and plausible("shear_modulus", max(g or 0, 0))):
            warnings.append("This modulus is far above diamond's, so the calculation failed. Do not use these values.")
        parts.append(
            join(
                f"### {doc.formula_pretty} ({show_id(doc.material_id)})",
                values,
                f"Elastic tensor (GPa, IEEE orientation, Voigt notation):\n{matrix(tensor, 0)}" if tensor else "",
                notes(*warnings),
            )
        )
    if not parts:
        return f"No elastic data found for {', '.join(ids)}."
    return join(
        "## Elastic properties",
        *parts,
        _without_data(ids, docs, "elastic data"),
        notes("Computed at 0 K for a perfect crystal. The thermal conductivities are lower limits, not real values."),
    )


@tool
def get_magnetic_data_by_id(material_ids: MaterialIds) -> str:
    """Get magnetic ordering, total magnetisation and the moment on each magnetic atom."""
    ids = [check_id(i) for i in material_ids]
    with connect() as mpr:
        docs = mpr.materials.magnetism.search(
            material_ids=ids,
            fields=[
                "material_id", "formula_pretty", "ordering", "is_magnetic", "total_magnetization",
                "total_magnetization_normalized_formula_units", "total_magnetization_normalized_vol",
                "types_of_magnetic_species", "num_magnetic_sites", "magmoms", "nsites",
            ],
        )  # fmt: skip
    rows = []
    for doc in docs:
        moments = sorted({round(m, 1) + 0.0 for m in doc.magmoms or []}, reverse=True)
        rows.append(
            [
                show_id(doc.material_id),
                doc.formula_pretty,
                ORDERINGS.get(_text(doc.ordering), _text(doc.ordering)),
                num(doc.total_magnetization_normalized_formula_units, 2),
                num(doc.total_magnetization, 2),
                num(doc.total_magnetization_normalized_vol, 4),
                ", ".join(_text(s) for s in doc.types_of_magnetic_species or []) or "none",
                ", ".join(num(m, 1) for m in moments[:8]) or None,
            ]
        )
    if not rows:
        return f"No magnetic data found for {', '.join(ids)}."
    return join(
        "## Magnetic properties",
        table(
            [
                "ID", "Formula", "Ordering", "Magnetisation (μB/formula unit)", "(μB/cell)", "(μB/Å³)",
                "Magnetic species", "Different moments (μB/atom)",
            ],
            rows,
        ),  # fmt: skip
        _without_data(ids, docs, "magnetic data"),
        notes(
            "The ordering is the lowest-energy one that was calculated, often only the ferromagnetic one. "
            "The real ground state can differ.",
            *(
                ["'Unknown' means MP has not determined the ordering, so do not rely on the magnetisation shown."]
                if any(row[2] == "unknown" for row in rows)
                else []
            ),
        ),
    )


@tool
def get_dielectric_data_by_id(material_id: MaterialId) -> str:
    """Get the dielectric constant (electronic and ionic parts), refractive index and tensors."""
    material_id = check_id(material_id)
    with connect() as mpr:
        docs = mpr.materials.dielectric.search(
            material_ids=[material_id],
            fields=["material_id", "formula_pretty", "e_total", "e_ionic", "e_electronic", "n", "total", "electronic"],
        )
    if not docs:
        return f"No dielectric data found for {material_id}."
    doc = docs[0]
    return join(
        f"## Dielectric properties of {doc.formula_pretty} ({material_id})",
        properties(
            [
                ("Static dielectric constant ε(total)", num(doc.e_total, 2)),
                ("Electronic part ε(∞)", num(doc.e_electronic, 2)),
                ("Ionic part", num(doc.e_ionic, 2)),
                ("Refractive index n", num(doc.n, 2)),
            ]
        ),
        f"Total dielectric tensor:\n{matrix(doc.total)}" if doc.total else "",
        f"Electronic dielectric tensor:\n{matrix(doc.electronic)}" if doc.electronic else "",
        notes(
            *(
                []
                if plausible("dielectric_constant", doc.e_total) and plausible("refractive_index", doc.n)
                else ["These values are too large to be real, so the calculation failed. Do not use them."]
            ),
            "Relative to vacuum, so there is no unit. Computed at 0 K; n is for light well below the band gap.",
        ),
    )


@tool
def get_oxidation_states(
    material_id: MaterialId,
    formula: Annotated[str | None, Field(description="No longer needed. Ignored; use material_id.")] = None,
) -> str:
    """Get the likely oxidation state of each element in a material."""
    material_id = check_id(material_id)
    with connect() as mpr:
        docs = mpr.materials.oxidation_states.search(
            material_ids=[material_id],
            fields=["material_id", "formula_pretty", "possible_species", "average_oxidation_states", "method"],
        )
    if not docs:
        return f"No oxidation states found for {material_id}."
    doc = docs[0]
    averages = doc.average_oxidation_states or {}
    return join(
        f"## Oxidation states of {doc.formula_pretty} ({material_id})",
        table(["Element", "Average oxidation state"], [[el, f"{state:+.2f}"] for el, state in averages.items()])
        if averages
        else "No oxidation states could be assigned.",
        f"Species: {', '.join(str(s) for s in doc.possible_species)}" if doc.possible_species else "",
        f"Method: {doc.method}" if doc.method else "",
        notes("Assigned from the composition or bond lengths, not measured."),
    )


@tool
def get_cohesive_energy(
    material_ids: MaterialIds,
    normalization: Annotated[
        Literal["atom", "formula_unit"], Field(description="Give the energy per atom or per formula unit.")
    ] = "atom",
) -> str:
    """Get the cohesive energy: the energy change when free atoms form the crystal."""
    ids = [check_id(i) for i in material_ids]
    with connect() as mpr:
        # The client looks results up by the classic spelling of the ID.
        energies = mpr.get_cohesive_energy([show_id(i) for i in ids], normalization=normalization)
    unit = "eV/atom" if normalization == "atom" else "eV/formula unit"
    return join(
        "## Cohesive energy",
        table(["ID", f"Cohesive energy ({unit})"], [[show_id(i), num(e)] for i, e in energies.items()]),
        notes("Negative means the crystal is more stable than separate atoms."),
    )
