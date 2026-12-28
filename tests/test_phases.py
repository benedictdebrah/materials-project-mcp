"""Phase identification. A fake process stands in for Dara, except in the last tests, which run only if it is installed."""

import asyncio
import importlib.util
import io
import json
import subprocess
import time
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest
from mcp.server.fastmcp.exceptions import ToolError
from mcp.types import ImageContent
from pymatgen.core import Lattice, Structure

from materials_project_mcp.analysis import local_ray
from materials_project_mcp.server import mcp
from materials_project_mcp.tools import phases

PATTERN = Path(__file__).parent / "data" / "zno-in2o3.xrdml"
HAS_DARA = importlib.util.find_spec("dara") is not None


def material(material_id, formula, group, structure=None, hull=0.0):
    return SimpleNamespace(
        material_id=material_id,
        formula_pretty=formula,
        symmetry=SimpleNamespace(symbol=group[0], number=group[1]),
        structure=structure or Structure.from_spacegroup("Fm-3m", Lattice.cubic(4.2), ["Zn", "O"], [[0, 0, 0], [0.5] * 3]),
        energy_above_hull=hull,
    )


ZNO = material("mp-2133", "ZnO", ("P6_3mc", 186), Structure.from_spacegroup(
    "P6_3mc", Lattice.hexagonal(3.25, 5.207), ["Zn", "O"], [[1 / 3, 2 / 3, 0], [1 / 3, 2 / 3, 0.382]]))  # fmt: skip
IN2O3 = material("mp-22598", "In2O3", ("Ia-3", 206), Structure.from_spacegroup(
    "Ia-3", Lattice.cubic(10.117), ["In", "In", "O"], [[0.25] * 3, [0.466, 0, 0.25], [0.39, 0.155, 0.382]]))  # fmt: skip
ZINC = material("mp-79", "Zn", ("P6_3/mmc", 194))

ANSWER = {
    "solutions": [
        {
            "rwp": 4.87,
            "phases": [
                {"name": "In2O3_206_(mp-22598)", "weight": 0.56, "similar": []},
                {"name": "ZnO_186_(mp-2133)", "weight": 0.44, "similar": []},
            ],
            "unexplained": [],
        },
        {"rwp": 9.1, "phases": [{"name": "ZnO_186_(mp-2133)", "weight": 1.0, "similar": []}], "unexplained": []},
    ],
    "plot": {"x": [10, 11, 12], "measured": [1, 9, 1], "fit": [1, 8, 1]},
}


@pytest.fixture
def database(monkeypatch):
    fake = MagicMock()
    fake.__enter__.return_value = fake
    fake.materials.summary.search.return_value = [ZINC, IN2O3, ZNO]
    monkeypatch.setattr(phases, "connect", lambda: fake)
    monkeypatch.setattr(phases, "jobs", {})
    return fake


@pytest.fixture
def worker(database, monkeypatch, tmp_path):
    """Pretend Dara is installed, and let each test decide how the search ends."""
    devices = tmp_path / "data" / "BGMN-Templates" / "Devices"
    devices.mkdir(parents=True)
    (devices / f"{phases.DEFAULT_INSTRUMENT}.geq").touch()
    monkeypatch.setattr(phases.importlib.util, "find_spec", lambda name: SimpleNamespace(origin=str(tmp_path / "x.py")))
    state = SimpleNamespace(started=[], running=False, files={"result.json": json.dumps(ANSWER)})

    def popen(command, **streams):
        folder = Path(command[-1])
        state.started.append(folder)
        assert streams["stdout"] is not None, "the worker would write into the MCP connection"

        def wait(timeout=None):
            if state.running:
                raise subprocess.TimeoutExpired("worker", timeout)
            for name, text in state.files.items():
                (folder / name).write_text(text)

        return SimpleNamespace(
            wait=wait, poll=lambda: None if state.running else 0, returncode=1, stdin=io.BytesIO(), kill=lambda: None
        )

    monkeypatch.setattr(phases.subprocess, "Popen", popen)
    return state


def identify(**changes):
    arguments = {"pattern_file": str(PATTERN), "elements": ["Zn", "In", "O"]} | changes
    result = asyncio.run(mcp.call_tool("identify_phases", arguments))
    return result[0] if isinstance(result, tuple) else result


def test_answer(worker):
    text, image = identify()
    assert "**Most likely: In2O3 + ZnO** (fit error Rwp 4.9%)" in text.text
    assert "| In2O3 | Ia-3 | mp-22598 | 56 wt% | 0.000 | - |" in text.text
    assert "| ZnO | 9.1 |" in text.text
    assert "Poorly explained" not in text.text
    assert "does not prove the answer" in text.text
    assert isinstance(image, ImageContent)


def test_only_large_unexplained_peaks_are_shown(worker):
    answer = json.loads(json.dumps(ANSWER))
    answer["solutions"][0]["unexplained"] = [[33.31, 0.1], [40.04, 2.0]]
    worker.files = {"result.json": json.dumps(answer)}
    text = identify()[0].text
    assert "40.0°" in text
    assert "33.3°" not in text


def test_metals_are_left_out_of_oxides_unless_asked_for(worker):
    assert "alloys and carbides were left out" in identify()[0].text
    assert len(list((worker.started[0] / "candidates").iterdir())) == 2
    assert "were left out" not in identify(include_metals=True)[0].text
    assert len(list((worker.started[1] / "candidates").iterdir())) == 3


def test_metals_are_kept_when_the_sample_has_no_oxygen(database):
    assert ZINC in phases.find_candidates(["Zn", "In"], include_metals=False)[0]


@pytest.mark.parametrize(
    "formula, expected",
    [("Zn", True), ("TiNi", True), ("V2C", True), ("ZnO", False), ("Li2CO3", False), ("LiF", False), ("La(HO)3", False)],
)
def test_metals_and_carbides(formula, expected):
    assert phases.is_metal_or_carbide(formula) is expected


def test_asking_again_while_it_runs_does_not_start_again(worker):
    worker.running = True
    assert "Still running" in identify()[0].text
    assert "Still running" in identify()[0].text
    worker.running = False
    assert "Most likely" in identify()[0].text
    assert len(worker.started) == 1


def test_only_one_search_at_a_time(worker):
    worker.running = True
    identify()
    with pytest.raises(ToolError, match="Another pattern"):
        identify(radiation="Co")


def test_a_failed_search_can_be_tried_again(worker):
    worker.files = {"error.txt": "None of the candidates could be fitted."}
    with pytest.raises(ToolError, match="could be fitted"):
        identify()
    worker.files = {"result.json": json.dumps(ANSWER)}
    assert "Most likely" in identify()[0].text


def test_no_answer_found(worker):
    worker.files = {"result.json": '{"solutions": []}'}
    assert "Check that every element is listed" in identify()[0].text


@pytest.mark.parametrize(
    "changes, message",
    [
        ({"pattern_file": "/no/such/file.xy"}, "There is no file"),
        ({"pattern_file": "pattern.csv"}, "two columns"),
        ({"elements": ["Zn", "Oxygen"]}, "Not an element: Oxygen"),
        ({"instrument": "mine"}, f"Use one of: {phases.DEFAULT_INSTRUMENT}"),
    ],
)
def test_wrong_input_says_what_to_do(worker, changes, message):
    with pytest.raises(ToolError, match=message):
        identify(**changes)
    assert not worker.started


def test_without_the_extra_it_says_how_to_install_it(monkeypatch):
    monkeypatch.setattr(phases.importlib.util, "find_spec", lambda name: None)
    with pytest.raises(ToolError, match=r"materials-project-mcp\[xrd\]"):
        identify()


# --- The replacement for Ray


def test_tasks_that_wait_for_other_tasks_do_not_block():
    ray = local_ray.make_module(count=2, waiting_tasks=["parent"])
    child = ray.remote(_double)

    def parent(n):
        return sum(ray.get([child.remote(n), child.remote(n)]))

    pending, results = [ray.remote(parent).remote(n) for n in range(8)], []
    while pending:
        done, pending = ray.wait(pending, timeout=60)
        assert done, "blocked"
        results += ray.get(done)
    assert sorted(results) == [4 * n for n in range(8)]


def _double(n):
    return 2 * n


@pytest.mark.parametrize("waiting_tasks", [[], ["_append"]], ids=["process", "thread"])
def test_tasks_get_copies_and_pass_on_errors(waiting_tasks):
    ray = local_ray.make_module(count=1, waiting_tasks=waiting_tasks)
    data = [1]
    assert ray.get(ray.remote(_append).remote(data)) == [1, 2]
    assert data == [1]
    with pytest.raises(AttributeError):
        ray.get(ray.remote(_append).remote(None))


def _append(items):
    items.append(2)
    return items


# --- With Dara itself. The first run downloads BGMN, so run these without --block-network.


@pytest.mark.skipif(not HAS_DARA, reason="needs the xrd extra")
def test_dara_names_both_phases_of_a_real_mixture(database):
    content = PATTERN.read_bytes()
    job = phases.start(content, ".xrdml", ["In", "O", "Zn"], False, "Cu", phases.DEFAULT_INSTRUMENT)
    try:
        job.process.wait(300)
    except subprocess.TimeoutExpired:
        job.stop()
    result = job.path / "result.json"
    assert result.exists(), (job.path / "log.txt").read_text(errors="replace")[-3000:]
    best = json.loads(result.read_text())["solutions"][0]
    assert {p["name"] for p in best["phases"]} == {"ZnO_186_(mp-2133)", "In2O3_206_(mp-22598)"}
    assert best["rwp"] < 10


@pytest.mark.skipif(not HAS_DARA, reason="needs the xrd extra")
def test_the_search_stops_with_the_server(database):
    job = phases.start(PATTERN.read_bytes(), ".xrdml", ["In", "O", "Zn"], False, "Cu", phases.DEFAULT_INSTRUMENT)
    time.sleep(3)
    job.stop()
    assert not job.running()
