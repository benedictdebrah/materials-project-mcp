"""Offline tests of screening, alternatives, samples, resources and prompts."""

import asyncio
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest
from mcp.server.fastmcp.exceptions import ToolError

from materials_project_mcp.analysis.plausibility import plausible
from materials_project_mcp.server import mcp
from materials_project_mcp.tools import samples, screening


@pytest.fixture
def mpr(monkeypatch):
    fake = MagicMock()
    fake.__enter__.return_value = fake
    fake.materials.elasticity.search.return_value = []
    for module in (samples, screening):
        monkeypatch.setattr(module, "connect", lambda: fake)
    return fake


def call(name, **args):
    result = asyncio.run(mcp.call_tool(name, args))
    return (result[0] if isinstance(result, tuple) else result)[0].text


def material(material_id="mp-1", formula="X", elements=("X",), **fields):
    names = (
        "band_gap bulk_modulus shear_modulus e_total n e_ij_max density volume nsites formation_energy_per_atom "
        "is_gap_direct is_metal ordering total_magnetization_normalized_formula_units homogeneous_poisson "
        "possible_species total_magnetization_normalized_vol"
    ).split()
    values = dict.fromkeys(names) | {
        "material_id": material_id, "formula_pretty": formula, "elements": list(elements), "theoretical": False,
        "symmetry": SimpleNamespace(symbol="Pnma"), "energy_above_hull": 0.0, "origins": [],
    }  # fmt: skip
    return SimpleNamespace(**(values | fields))


def modulus(value):
    return {"voigt": value, "reuss": value, "vrh": value}


def test_plausible():
    assert plausible("bulk_modulus", 435)  # diamond
    assert not plausible("bulk_modulus", 2.1e7)  # a real entry in the database
    assert plausible("bulk_modulus", None)
    assert plausible("band_gap", 17)


def test_screening_removes_impossible_and_failed_values(mpr):
    summary = mpr.materials.summary
    summary.search.return_value = [
        material("mp-1", "Failed", bulk_modulus=modulus(445)),
        material("mp-2", "Good", bulk_modulus=modulus(400)),
    ]
    mpr.materials.elasticity.search.return_value = [
        SimpleNamespace(material_id="mp-1", state="failed", warnings=[]),
        SimpleNamespace(material_id="mp-2", state="successful", warnings=[]),
    ]
    text = call("screen_materials", ranges={"bulk_modulus": [300, None]}, rank_by="bulk_modulus", highest_first=True)
    kwargs = summary.search.call_args.kwargs
    assert kwargs["k_vrh"] == (300, 500)
    assert kwargs["energy_above_hull"] == (None, 0.05)
    assert kwargs["_sort_fields"] == "-bulk_modulus.vrh"
    assert "| 1 | mp-2 | Good |" in text
    assert "Failed |" not in text


def test_screening_counts_with_the_same_rules(mpr):
    mpr.materials.summary.search.return_value = [material(band_gap=1.2)]
    mpr.materials.summary.count.return_value = 7
    text = call(
        "screen_materials", ranges={"band_gap": [1, 2]}, exclude_elements=["Pb"], max_elements=3,
        experimental_only=True, direct_gap_only=True, max_results=1,
    )  # fmt: skip
    assert mpr.materials.summary.count.call_args.args[0] == {
        "energy_above_hull_max": 0.05, "band_gap_min": 1, "band_gap_max": 2, "exclude_elements": "Pb",
        "nelements_min": 1, "nelements_max": 3, "theoretical": False, "is_gap_direct": True,
    }  # fmt: skip
    assert "Showing 1 of 7 matches" in text


def test_screening_csv(mpr):
    mpr.materials.summary.search.return_value = [material(band_gap=1.2)]
    text = call("screen_materials", ranges={"band_gap": [1, 2]}, as_csv=True)
    assert "```csv\nRank,ID,Formula" in text
    assert "1,mp-1,X,Pnma,0.000,1.20,yes" in text


@pytest.mark.parametrize("ranges, message", [({}, "at least one"), ({"band_gap": [3, 1]}, "empty")])
def test_screening_refuses_useless_input(mpr, ranges, message):
    with pytest.raises(ToolError, match=message):
        call("screen_materials", ranges=ranges)


def test_alternatives_swap_the_excluded_element(mpr):
    original = material("mp-1", "CsPbBr3", ("Cs", "Pb", "Br"))
    mpr.materials.similarity.search.return_value = [
        SimpleNamespace(sim=[SimpleNamespace(task_id=f"mp-{i}", dissimilarity=i / 10) for i in (3, 2)])
    ]
    mpr.materials.summary.search.side_effect = [
        [original, material("mp-3", "NdNiO3", ("Nd", "Ni", "O")), material("mp-2", "CsPbI3", ("Cs", "Pb", "I"))],
        [
            material("mp-5", "CsSnBr3", ("Cs", "Sn", "Br"), symmetry=SimpleNamespace(symbol="Pm-3m")),
            material("mp-6", "CsSnBr3", ("Cs", "Sn", "Br"), energy_above_hull=0.01),
            original,
        ],
    ]
    text = call("find_alternatives", material_id="mp-1", exclude_elements=["Pb"])
    assert mpr.materials.summary.search.call_args.kwargs["formula"] == "Cs*Br3"
    assert "| 1 | mp-6 | CsSnBr3 | Pnma |" in text  # same space group wins over a slightly lower energy
    assert "mp-5" not in text
    assert "NdNiO3" in text
    assert "CsPbI3" not in text


def test_comparison_warns_about_mixed_methods_and_failed_values(mpr):
    def source(task):
        return [SimpleNamespace(name="electronic_structure", task_id=task)]

    mpr.materials.summary.search.return_value = [
        material("mp-2", "B", origins=source("b"), band_gap=2.0),
        material("mp-1", "A", origins=source("a"), band_gap=1.0, bulk_modulus=modulus(1e9)),
    ]
    mpr.materials.tasks.search.return_value = [
        SimpleNamespace(task_id="a", run_type="GGA"), SimpleNamespace(task_id="b", run_type="GGA+U"),
    ]  # fmt: skip
    text = call("compare_materials", material_ids=["mp-1", "mp-2", "mp-9"])
    assert "| Band gap (eV) | 1.00 | 2.00 |" in text  # in the order asked for
    assert "different methods (GGA, GGA+U)" in text
    assert "failed calculation" in text
    assert "Not found: mp-9" in text


def test_unreadable_and_disordered_structures_are_explained(mpr):
    with pytest.raises(ToolError, match="could not be read as CIF"):
        call("identify_structure", structure="hello")
    disordered = "x\n1.0\n3.6 0 0\n0 3.6 0\n0 0 3.6\nCu\n1\ndirect\n0 0 0 Cu\n"
    mpr.find_structure.return_value = []
    mpr.materials.summary.search.return_value = []
    assert "No match" in call("identify_structure", structure=disordered, file_format="poscar")

    from pymatgen.core import Lattice, Structure

    alloy = Structure(Lattice.cubic(3.8), [{"Cu": 0.5, "Au": 0.5}], [[0, 0, 0]]).to(fmt="cif")
    with pytest.raises(ToolError, match="partly occupied"):
        call("identify_structure", structure=alloy)


def test_recipes_show_conditions_and_put_detailed_ones_first(mpr):
    def recipe(doi, **conditions):
        blank = dict.fromkeys(["heating_temperature", "heating_time", "heating_atmosphere", "mixing_media"])
        step = SimpleNamespace(token="heated", conditions=SimpleNamespace(**(blank | conditions)))
        return SimpleNamespace(operations=[step], reaction_string="A + B == AB", doi=doi, synthesis_type="solid-state")

    celsius = SimpleNamespace(min_value=500.0, max_value=900.0, units="°C")
    hours = SimpleNamespace(min_value=12.0, max_value=12.0, units="h")
    mpr.materials.synthesis.search.return_value = [
        recipe("10.1/empty"),
        recipe("10.1/full", heating_temperature=[celsius], heating_time=[hours], heating_atmosphere=["air", "air"]),
    ]
    text = call("get_synthesis_recipes", formula="AB")
    assert "- heated at 500-900 °C, for 12 h, in air" in text
    assert text.index("10.1/full") < text.index("10.1/empty")


@pytest.mark.parametrize("chemsys, message", [("Li-Xx", "Not element symbols: Xx"), ("Li", "2 to 4 elements")])
def test_phase_diagram_checks_its_elements(chemsys, message):
    with pytest.raises(ToolError, match=message):
        call("get_phase_diagram", chemsys=chemsys)


def test_guides_name_only_real_tools():
    """Every tool in the guide exists, so the guide cannot go stale."""
    guide = asyncio.run(mcp.read_resource("materials://guide/tools"))[0].content
    names = {cell.strip() for line in guide.splitlines()[4:] if line.startswith("|")
             for cell in line.split("|")[2].split(",")}  # fmt: skip
    assert names <= {tool.name for tool in asyncio.run(mcp.list_tools())}
    assert "Sci. Data" in asyncio.run(mcp.read_resource("materials://guide/accuracy"))[0].content


def test_prompts_render():
    for prompt in asyncio.run(mcp.list_prompts()):
        args = {a.name: "LiFePO4" for a in prompt.arguments}
        assert "LiFePO4" in asyncio.run(mcp.get_prompt(prompt.name, args)).messages[0].content.text
