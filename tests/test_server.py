"""Offline tests: a fake Materials Project client stands in for the network."""

import asyncio
from types import SimpleNamespace
from unittest.mock import MagicMock

import matplotlib.pyplot as plt
import pytest
from mcp.types import ImageContent
from mp_api.client.core import MPRestError

from server import server


@pytest.fixture
def mpr(monkeypatch):
    client = MagicMock()
    client.__enter__.return_value = client
    monkeypatch.setattr(server, "_get_mp_rester", lambda: client)
    return client


def call(name, **args):
    result = asyncio.run(server.mcp.call_tool(name, args))
    return result[0] if isinstance(result, tuple) else result


def material(**fields):
    defaults = {"material_id": "mp-1", "formula_pretty": "X", "band_gap": 1.0, "energy_above_hull": 0.0}
    return SimpleNamespace(**(defaults | fields))


def test_search_includes_stable_materials_by_default(mpr):
    mpr.materials.summary.search.return_value = [material()]
    mpr.materials.summary.count.return_value = 780
    text = call("search_materials", elements=["Li", "Fe"], max_results=10)[0].text
    kwargs = mpr.materials.summary.search.call_args.kwargs
    assert "is_stable" not in kwargs
    assert "band_gap" not in kwargs
    assert (kwargs["num_chunks"], kwargs["chunk_size"]) == (1, 10)
    assert "Showing 1 of 780 matches" in text


@pytest.mark.parametrize("value", [True, False])
def test_search_passes_stability_filter_when_given(mpr, value):
    mpr.materials.summary.search.return_value = [material()]
    call("search_materials", elements=["Li"], is_stable=value)
    assert mpr.materials.summary.search.call_args.kwargs["is_stable"] is value
    assert mpr.materials.summary.count.call_args.args[0]["is_stable"] is value


def test_search_counts_with_the_same_filters(mpr):
    mpr.materials.summary.search.return_value = [material()]
    call("search_materials", chemsys="Li-Fe-O", band_gap_min=0.0, energy_above_hull_max=0.05)
    kwargs = mpr.materials.summary.search.call_args.kwargs
    assert kwargs["chemsys"] == "Fe-Li-O"
    assert kwargs["band_gap"] == (0.0, None)
    assert kwargs["energy_above_hull"] == (None, 0.05)
    assert mpr.materials.summary.count.call_args.args[0] == {
        "chemsys": "Fe-Li-O", "band_gap_min": 0.0, "energy_above_hull_max": 0.05,
    }


def test_search_without_filters_does_not_download_the_database(mpr):
    assert "at least one filter" in call("search_materials")[0].text
    mpr.materials.summary.search.assert_not_called()


def test_search_handles_missing_values(mpr):
    mpr.materials.summary.search.return_value = [material(band_gap=None, energy_above_hull=None)]
    assert "Band gap: N/A" in call("search_materials", formula="X")[0].text


@pytest.mark.parametrize("as_axes", [True, False])
def test_plot_to_image_accepts_figures_and_axes(as_axes):
    fig, ax = plt.subplots()
    image = server._plot_to_image(ax if as_axes else fig)
    assert image.data.startswith(b"\x89PNG")
    assert not plt.fignum_exists(fig.number)


def test_wulff_shape_returns_an_image(mpr):
    from pymatgen.analysis.wulff import WulffShape
    from pymatgen.core import Lattice

    mpr.get_wulff_shape.return_value = WulffShape(Lattice.cubic(4), [(1, 0, 0), (1, 1, 1)], [1.0, 1.1])
    content = call("construct_wulff_shape", material_id="mp-1")
    assert isinstance(content[1], ImageContent)
    assert "(1, 0, 0): 1.000 J/m²" in content[0].text


def test_phonon_falls_back_to_dfpt():
    def getter(material_id, phonon_method):
        if phonon_method == "pheasy":
            raise MPRestError("No pheasy phonon data for mp-1 (available: dfpt).")
        return "data"

    assert server._get_phonon_data(getter, "mp-1") == ("data", "dfpt")


def test_phonon_does_not_hide_other_errors():
    def getter(material_id, phonon_method):
        raise MPRestError("REST query returned with error status code 500")

    with pytest.raises(MPRestError):
        server._get_phonon_data(getter, "mp-1")


def test_electrodes_keep_only_those_containing_the_material(mpr):
    mpr.materials.summary.search.return_value = [
        SimpleNamespace(material_id="mp-1", elements=["Li", "Fe", "P", "O"])
    ]
    mpr.materials.insertion_electrodes.search.return_value = [
        SimpleNamespace(material_ids=["mp-1", "mp-2"], battery_formula="Li0-1FePO4"),
        SimpleNamespace(material_ids=["mp-3"], battery_formula="Li0-1CoPO4"),
    ]
    text = call("get_insertion_electrodes", material_id="mp-1")[0].text
    assert "Li0-1FePO4" in text
    assert "Li0-1CoPO4" not in text
