from materials_project_mcp.app import tool
from materials_project_mcp.client import MaterialId, check_id, connect, show_id
from materials_project_mcp.formatting import join, notes, num, table

# Only what is shown: the full records contain many MB of structures.
FIELDS = [
    "material_ids", "battery_formula", "working_ion", "average_voltage", "capacity_grav", "capacity_vol",
    "energy_grav", "energy_vol", "max_delta_volume", "stability_charge", "stability_discharge",
    "formula_charge", "formula_discharge", "id_charge", "id_discharge", "adj_pairs",
]  # fmt: skip


@tool
def get_insertion_electrodes(material_id: MaterialId) -> str:
    """
    Get battery electrode data for a material: voltage, capacity, energy density and volume change.

    Covers insertion electrodes in which the material is one of the charged or discharged phases.
    """
    material_id = check_id(material_id)
    with connect() as mpr:
        materials = mpr.materials.summary.search(material_ids=[material_id], fields=["material_id", "elements"])
        if not materials:
            return f"No material found with ID {material_id}."
        # Electrodes cannot be queried by material ID, so search by composition and keep
        # those in which this material is one of the phases.
        elements = [str(el) for el in materials[0].elements]
        candidates = mpr.materials.insertion_electrodes.search(
            elements=elements, num_elements=(max(1, len(elements) - 1), len(elements) + 1), fields=FIELDS
        )
    wanted = show_id(material_id)
    docs = [d for d in candidates if wanted in {show_id(i) for i in d.material_ids or []}]
    if not docs:
        return f"No insertion electrode data found for {material_id}."

    docs.sort(key=lambda d: -(d.energy_grav or 0))
    steps = []
    for doc in docs:
        if len(doc.adj_pairs or []) > 1:
            steps.append(f"**Voltage steps of {doc.battery_formula}**")
            steps.append(
                table(
                    ["From", "To", "Voltage (V)", "Capacity (mAh/g)"],
                    [[p.formula_charge, p.formula_discharge, num(p.average_voltage, 2), num(p.capacity_grav, 0)]
                     for p in doc.adj_pairs],
                )
            )  # fmt: skip
    return join(
        f"## Insertion electrodes with {material_id}",
        table(
            [
                "Electrode", "Working ion", "Average voltage (V)", "Capacity (mAh/g)", "Capacity (mAh/cm³)",
                "Energy (Wh/kg)", "Energy (Wh/L)", "Volume change", "Charged phase", "Discharged phase",
                "Energy above hull, charged / discharged (eV/atom)",
            ],
            [
                [
                    d.battery_formula,
                    getattr(d.working_ion, "value", d.working_ion),
                    num(d.average_voltage, 2),
                    num(d.capacity_grav, 0),
                    num(d.capacity_vol, 0),
                    num(d.energy_grav, 0),
                    num(d.energy_vol, 0),
                    None if d.max_delta_volume is None else f"{d.max_delta_volume:.1%}",
                    f"{d.formula_charge} ({show_id(d.id_charge)})",
                    f"{d.formula_discharge} ({show_id(d.id_discharge)})",
                    f"{num(d.stability_charge)} / {num(d.stability_discharge)}",
                ]
                for d in docs
            ],
        ),  # fmt: skip
        *steps,
        notes(
            "Voltages are against the metal of the working ion (e.g. Li/Li⁺).",
            "Capacities and energies are theoretical limits for the active material alone, not a whole cell.",
        ),
    )
