"""Offline tests: a fake Materials Project client stands in for the network."""

import asyncio
from types import SimpleNamespace
from unittest.mock import MagicMock

import numpy as np
import pytest
import requests
from mcp.server.fastmcp.exceptions import ToolError
from mcp.types import ImageContent
from mp_api.client.core import MPRestError
from pymatgen.core import Lattice, Structure

from materials_project_mcp import app, client
from materials_project_mcp.analysis.diffraction import powder_peaks
from materials_project_mcp.analysis.dos import summarize_dos
from materials_project_mcp.formatting import num, table
from materials_project_mcp.plotting import plotting, to_image
from materials_project_mcp.server import mcp
from materials_project_mcp.tools import electrodes, phonon, search, surfaces


@pytest.fixture
def mpr(monkeypatch):
    fake = MagicMock()
    fake.__enter__.return_value = fake
    for module in (search, electrodes, surfaces):
        monkeypatch.setattr(module, "connect", lambda: fake)
    return fake


def call(name, **args):
    result = asyncio.run(mcp.call_tool(name, args))
    return result[0] if isinstance(result, tuple) else result


def material(**fields):
    defaults = {
        "material_id": "mp-1",
        "formula_pretty": "X",
        "symmetry": SimpleNamespace(symbol="Fm-3m"),
        "band_gap": 1.0,
        "energy_above_hull": 0.0,
        "theoretical": False,
    }
    return SimpleNamespace(**(defaults | fields))


# --- search


def test_search_includes_stable_materials_by_default(mpr):
    mpr.materials.summary.search.return_value = [material()] * 10
    mpr.materials.summary.count.return_value = 780
    text = call("search_materials", elements=["Li", "Fe"], max_results=10)[0].text
    kwargs = mpr.materials.summary.search.call_args.kwargs
    assert "is_stable" not in kwargs
    assert "band_gap" not in kwargs
    assert (kwargs["num_chunks"], kwargs["chunk_size"]) == (1, 10)
    assert "Showing 10 of 780 matches" in text


@pytest.mark.parametrize("value", [True, False])
def test_search_passes_stability_filter_when_given(mpr, value):
    mpr.materials.summary.search.return_value = [material()]
    call("search_materials", elements=["Li"], is_stable=value, max_results=1)
    assert mpr.materials.summary.search.call_args.kwargs["is_stable"] is value
    assert mpr.materials.summary.count.call_args.args[0]["is_stable"] is value


def test_search_counts_with_the_same_filters(mpr):
    mpr.materials.summary.search.return_value = [material()]
    call("search_materials", chemsys="Li-Fe-O", band_gap_min=0.0, energy_above_hull_max=0.05, max_results=1)
    kwargs = mpr.materials.summary.search.call_args.kwargs
    assert kwargs["chemsys"] == "Fe-Li-O"
    assert kwargs["band_gap"] == (0.0, None)
    assert kwargs["energy_above_hull"] == (None, 0.05)
    assert mpr.materials.summary.count.call_args.args[0] == {
        "chemsys": "Fe-Li-O",
        "band_gap_min": 0.0,
        "energy_above_hull_max": 0.05,
    }


def test_search_without_filters_does_not_download_the_database(mpr):
    with pytest.raises(ToolError, match="at least one filter"):
        call("search_materials")
    mpr.materials.summary.search.assert_not_called()


def test_search_handles_missing_values(mpr):
    mpr.materials.summary.search.return_value = [material(band_gap=None, symmetry=None, theoretical=None)]
    assert "| mp-1 | X | n/a | n/a | 0.000 | n/a |" in call("search_materials", formula="X")[0].text


# --- IDs and errors


@pytest.mark.parametrize("good", ["mp-149", " MP-149 ", "mp-aaaaaaft", "mvc-1234"])
def test_valid_ids(good):
    assert client.check_id(good) == good.strip().lower()


@pytest.mark.parametrize("bad", ["foo", "149", "Si", "mp-", "mp-foo", "mp-149; mp-13", ""])
def test_invalid_ids_are_refused(bad):
    """The MP client would silently return some other material for several of these."""
    with pytest.raises(ToolError, match="not a Materials Project ID"):
        client.check_id(bad)


def test_ids_are_shown_in_the_classic_format():
    assert client.show_id("mp-aaaaaaft") == "mp-149"


def test_missing_key(monkeypatch):
    monkeypatch.setenv("MP_API_KEY", "")
    with pytest.raises(ToolError, match="No Materials Project API key"):
        call("get_structure_by_id", material_id="mp-149")


@pytest.mark.parametrize(
    "error, expected",
    [
        (requests.ConnectionError("x"), "Could not reach"),
        (MPRestError("error status code 403 on URL"), "rejected the API key"),
        (MPRestError("error status code 429 on URL"), "limiting requests"),
        (MPRestError("error status code 502 on URL"), "server problem"),
        (ValueError("odd"), "ValueError: odd"),
    ],
)
def test_errors_say_what_to_do(error, expected):
    assert expected in client.explain_error(error)


def test_answers_are_cached_but_errors_are_not(mpr):
    mpr.materials.summary.search.side_effect = [requests.ConnectionError("x"), [material()]]
    with pytest.raises(ToolError):
        call("search_materials", formula="X")
    first = call("search_materials", formula="X")
    assert call("search_materials", formula="X") == first
    assert mpr.materials.summary.search.call_count == 2


def test_cache_forgets_old_entries(monkeypatch):
    app.cache.put("a", 1)
    assert app.cache.get("a") == 1
    monkeypatch.setattr(app.time, "monotonic", lambda: 1e12)
    assert app.cache.get("a") is None


# --- plots and formatting


@pytest.mark.parametrize("as_axes", [True, False])
def test_to_image_accepts_figures_and_axes(as_axes):
    with plotting() as plt:
        fig, ax = plt.subplots()
        assert to_image(ax if as_axes else fig).data.startswith(b"\x89PNG")
    assert not plt.get_fignums()


def test_wulff_shape_returns_an_image(mpr):
    from pymatgen.analysis.wulff import WulffShape

    mpr.get_wulff_shape.return_value = WulffShape(Lattice.cubic(4), [(1, 0, 0), (1, 1, 1)], [1.0, 1.1])
    content = call("construct_wulff_shape", material_id="mp-1")
    assert isinstance(content[1], ImageContent)
    assert "| (1 0 0) | 1.00 |" in content[0].text


def test_plots_made_at_the_same_time_do_not_mix(mpr):
    from pymatgen.analysis.wulff import WulffShape

    mpr.get_wulff_shape.return_value = WulffShape(Lattice.cubic(4), [(1, 0, 0), (1, 1, 1)], [1.0, 1.1])

    async def many():
        return await asyncio.gather(
            *(mcp.call_tool("construct_wulff_shape", {"material_id": f"mp-{i}"}) for i in range(1, 7))
        )

    images = [r[0][1] if isinstance(r, tuple) else r[1] for r in asyncio.run(many())]
    assert len({image.data for image in images}) == 1


def test_numbers():
    assert num(None) == "n/a"
    assert num(-0.0001, 2, "eV") == "0.00 eV"
    assert num(float("1.23456"), 2) == "1.23"
    assert table(["A"], [[None]]).endswith("| n/a |")


# --- science


def test_silicon_xrd_matches_the_reference_card():
    """Positions from the silicon standard (NIST SRM 640), Cu Kα1."""
    silicon = Structure.from_spacegroup("Fd-3m", Lattice.cubic(5.4311), ["Si"], [[0, 0, 0]])
    peaks = powder_peaks(silicon.get_primitive_structure(), 1.54060, (20, 60))
    assert [round(p[0], 2) for p in peaks] == pytest.approx([28.44, 47.30, 56.12], abs=0.02)
    assert [sorted(abs(i) for i in p[3][0]) for p in peaks] == [[1, 1, 1], [0, 2, 2], [1, 1, 3]]


def make_dos(gap):
    from pymatgen.electronic_structure.core import Spin
    from pymatgen.electronic_structure.dos import Dos

    energies = np.linspace(-5, 5, 1001)
    density = np.where((energies > 0) & (energies < gap), 0.0, 1.0)
    return Dos(0.0, energies, {Spin.up: density})


def test_dos_gap():
    info = summarize_dos(make_dos(gap=2.0))
    assert info["gap"] == pytest.approx(2.0, abs=0.03)
    assert info["zero"] == info["vbm"]
    assert summarize_dos(make_dos(gap=0))["gap"] == 0


# --- phonons, electrodes and substrates


def test_phonon_falls_back_to_dfpt():
    def getter(material_id, phonon_method):
        if phonon_method == "pheasy":
            raise MPRestError("No pheasy phonon data for mp-1 (available: dfpt).")
        return "data"

    assert phonon.fetch(getter, "mp-1") == ("data", "dfpt")


def test_phonon_does_not_hide_other_errors():
    def getter(material_id, phonon_method):
        raise MPRestError("REST query returned with error status code 500")

    with pytest.raises(MPRestError):
        phonon.fetch(getter, "mp-1")


def test_electrodes_keep_only_those_containing_the_material(mpr):
    def electrode(ids, formula):
        blank = dict.fromkeys(electrodes.FIELDS)
        return SimpleNamespace(**(blank | {"material_ids": ids, "battery_formula": formula}))

    mpr.materials.summary.search.return_value = [SimpleNamespace(elements=["Li", "Fe", "P", "O"])]
    mpr.materials.insertion_electrodes.search.return_value = [
        electrode(["mp-1", "mp-2"], "Li0-1FePO4"),
        electrode(["mp-3"], "Li0-1CoPO4"),
    ]
    text = call("get_insertion_electrodes", material_id="mp-1")[0].text
    assert "Li0-1FePO4" in text
    assert "Li0-1CoPO4" not in text


def test_substrates_put_small_matching_cells_first(mpr):
    def substrate(formula, area, energy):
        return SimpleNamespace(sub_form=formula, sub_id="mp-1", orient="1 0 0", film_orient="1 0 0", area=area,
                               energy=energy)  # fmt: skip

    mpr.materials.substrates.search.return_value = [
        substrate("Coincidence", 250.0, 1e-12), substrate("Strained", 30.0, 1e-3), substrate("Best", 30.0, 1e-7),
    ]  # fmt: skip
    text = call("get_suggested_substrates", material_id="mp-1")[0].text
    assert text.index("Best") < text.index("Strained") < text.index("Coincidence")
