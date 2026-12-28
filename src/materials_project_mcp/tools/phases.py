"""Name the phases in a measured powder XRD pattern, using Dara and Materials Project structures."""

import atexit
import hashlib
import importlib.util
import itertools
import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from threading import Lock
from typing import Annotated, Literal

from mcp.server.fastmcp.exceptions import ToolError
from pydantic import Field

from materials_project_mcp.app import tool
from materials_project_mcp.client import connect, show_id
from materials_project_mcp.formatting import join, notes, num, table
from materials_project_mcp.plotting import plotting, to_image

INSTALL_HELP = (
    "Identifying phases needs an optional extra of about 1 GB, which is not installed. In the MCP client's settings, "
    'replace the value after "--from" with '
    '"materials-project-mcp[xrd] @ git+https://github.com/benedictdebrah/materials-project-mcp", then restart the client. '
    "From a clone, run: uv sync --extra xrd"
)
FILE_TYPES = (".xy", ".xrdml", ".raw", ".rasx")
MAX_FILE_BYTES = 20_000_000
MAX_CANDIDATES = 250
CELL_TOLERANCE = 0.03  # computed cells differ from measured ones, see docs/xrd-trial.md
GASES = {"H2", "N2", "O2", "F2", "Cl2", "CO", "CO2", "NO", "NO2", "N2O", "NH3", "CH4", "SO2", "H2O"}
MAX_JOBS_KEPT = 20
ANSWER_WITHIN = 45  # seconds; clients often give up after 60
DEFAULT_INSTRUMENT = "Aeris-fds-Pixcel1d-Medipix3"


class Job:
    """A search running in its own process."""

    def __init__(self, folder: tempfile.TemporaryDirectory, candidates: dict, left_out: int):
        self.folder, self.candidates, self.left_out = folder, candidates, left_out
        self.path = Path(folder.name)
        self.started = time.monotonic()
        with (self.path / "log.txt").open("wb") as log:  # never our own standard output, which carries MCP
            self.process = subprocess.Popen(
                [sys.executable, "-m", "materials_project_mcp.phase_worker", folder.name],
                stdin=subprocess.PIPE,
                stdout=log,
                stderr=log,
            )

    def running(self) -> bool:
        return self.process.poll() is None

    def stop(self) -> None:
        self.process.stdin.close()  # the worker ends when this closes
        try:
            self.process.wait(5)
        except subprocess.TimeoutExpired:
            self.process.kill()


jobs: dict[str, Job] = {}
_lock = Lock()


@atexit.register
def stop_all() -> None:
    for job in jobs.values():
        if job.running():
            job.stop()


def is_metal_or_carbide(formula: str) -> bool:
    """Pure elements, alloys and carbides, which are not expected in a powder made in air."""
    from pymatgen.core import Composition

    elements = Composition(formula).elements
    symbols = {e.symbol for e in elements}
    return len(elements) == 1 or all(e.is_metal for e in elements) or ("C" in symbols and "O" not in symbols)


def find_candidates(elements: list[str], include_metals: bool) -> tuple[list, int]:
    """Structures seen experimentally that contain only these elements, and how many more there were."""
    systems = ["-".join(c) for n in range(1, len(elements) + 1) for c in itertools.combinations(elements, n)]
    with connect() as mpr:
        docs = mpr.materials.summary.search(
            chemsys=systems,
            energy_above_hull=(None, 0.1),
            theoretical=False,
            fields=["material_id", "formula_pretty", "symmetry", "structure", "energy_above_hull"],
        )
    docs = [d for d in docs if d.formula_pretty not in GASES]
    if "O" in elements and not include_metals:
        docs = [d for d in docs if not is_metal_or_carbide(d.formula_pretty)]
    docs.sort(key=lambda d: d.energy_above_hull)
    return docs[:MAX_CANDIDATES], max(0, len(docs) - MAX_CANDIDATES)


def write_cif(doc, folder: Path) -> str:
    """Save the conventional cell under a name that is safe for Dara, and return that name."""
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    structure = SpacegroupAnalyzer(doc.structure, symprec=0.1).get_conventional_standard_structure()
    for extra in list(structure.site_properties):
        structure.remove_site_property(extra)
    structure.remove_oxidation_states()
    name = f"{doc.formula_pretty}_{doc.symmetry.number}_({show_id(doc.material_id)})"
    structure.to(filename=str(folder / f"{name}.cif"), symprec=0.1)
    return name


def start(content: bytes, suffix: str, elements: list[str], include_metals: bool, radiation: str, instrument: str) -> Job:
    if any(job.running() for job in jobs.values()):
        raise ToolError("Another pattern is being analysed, which uses the whole processor. Try again when it is done.")
    docs, left_out = find_candidates(elements, include_metals)
    if not docs:
        raise ToolError(f"The database has no measured structures made only of {', '.join(elements)}.")
    folder = tempfile.TemporaryDirectory(prefix="mp-xrd-", ignore_cleanup_errors=True)
    path = Path(folder.name)
    (path / "candidates").mkdir()
    (path / f"pattern{suffix}").write_bytes(content)
    candidates = {}
    for doc in docs:
        candidates[write_cif(doc, path / "candidates")] = {
            "id": show_id(doc.material_id),
            "formula": doc.formula_pretty,
            "space_group": doc.symmetry.symbol,
            "hull": doc.energy_above_hull,
        }
    job = {"pattern": f"pattern{suffix}", "radiation": radiation, "instrument": instrument, "cell_tolerance": CELL_TOLERANCE}
    (path / "job.json").write_text(json.dumps(job), encoding="utf-8")
    return Job(folder, candidates, left_out)


def draw(plot: dict, title: str):
    with plotting() as plt:
        fig, ax = plt.subplots(figsize=(9, 4.5))
        difference = [m - f for m, f in zip(plot["measured"], plot["fit"])]
        ax.plot(plot["x"], plot["measured"], ".", color="0.5", markersize=2, label="Measured")
        ax.plot(plot["x"], plot["fit"], color="tab:red", linewidth=1, label="Fit")
        ax.plot(plot["x"], [d - 0.1 * max(plot["measured"]) for d in difference], color="tab:blue", linewidth=0.7,
                label="Difference (shifted down)")  # fmt: skip
        ax.set(xlabel="2θ (degrees)", ylabel="Intensity (counts)", title=title)
        ax.legend()
        return to_image(fig)


def report(filename: str, job: Job, result: dict, elements: list[str], include_metals: bool) -> list:
    known = job.candidates

    def label(name):
        return f"{known[name]['formula']} ({known[name]['space_group']}, {known[name]['id']})"

    def formulas(solution):
        return " + ".join(dict.fromkeys(known[p["name"]]["formula"] for p in solution["phases"]))

    solutions = result["solutions"]
    if not solutions:
        return [f"No combination of {len(known)} known structures explains {filename}. Check that every element is listed."]
    best = solutions[0]
    rows = [
        [
            known[p["name"]]["formula"],
            known[p["name"]]["space_group"],
            known[p["name"]]["id"],
            None if p["weight"] is None else num(100 * p["weight"], 0, "wt%"),
            num(known[p["name"]]["hull"], 3),
            ", ".join(label(n) for n in p["similar"][:3]) + (" and others" if len(p["similar"]) > 3 else "") or "-",
        ]
        for p in best["phases"]
    ]
    # Smaller ones are common in right answers.
    visible = [peak for peak in best["unexplained"] if peak[1] > 0.05 * max(result["plot"]["measured"])]
    unexplained = sorted(visible, key=lambda peak: -peak[1])[:5]
    searched = f"Compared with {len(known)} structures made of {', '.join(elements)} that have been seen experimentally."
    warnings = [
        "Experimental tool. A good fit does not prove the answer: in our trial, wrong answers fitted as well as right "
        "ones. Confirm with what you know about the sample.",
        "A weakly scattering or minor phase can be missed, and amorphous material is never seen.",
        "Amounts are estimates and count only the phases named here. They were up to 14 percentage points off in our trial.",
    ]
    if "O" in elements and not include_metals:
        warnings.append(
            "Pure elements, alloys and carbides were left out, which suits samples made in air. "
            "If yours was reduced, or contains metal, search again with include_metals."
        )
    if job.left_out:
        warnings.append(f"The {job.left_out} least stable structures were not tried. Fewer elements would help.")
    text = join(
        f"## Phases in {filename}",
        f"**Most likely: {formulas(best)}** (fit error Rwp {best['rwp']:.1f}%)",
        table(["Formula", "Space group", "ID", "Estimated amount", "Energy above hull (eV/atom)", "Could also be"], rows),
        "### Other answers that fit\n\n"
        + table(["Phases", "Rwp (%)"], [[formulas(s), num(s["rwp"], 1)] for s in solutions[1:]])
        if solutions[1:]
        else "No other combination fitted about as well.",
        f"**Poorly explained peaks** at 2θ = {', '.join(f'{x:.1f}°' for x, _ in unexplained)}. This can mean a missing phase or "
        "element, but right answers had such peaks too in our trial."
        if unexplained
        else "",
        searched,
        notes(*warnings),
        "Found with Dara. Please cite https://doi.org/10.1021/acs.chemmater.5c02820 and the Materials Project.",
    )
    return [text, draw(result["plot"], f"{filename}: {formulas(best)}")]


@tool(cached=False)
def identify_phases(
    pattern_file: Annotated[
        str, Field(description="Full path of the measured pattern on this computer: .xy (2θ and intensity), .xrdml, .raw or .rasx.")
    ],
    elements: Annotated[
        list[str],
        Field(min_length=1, max_length=6, description="Every element that may be in the sample, e.g. ['Li', 'Fe', 'P', 'O']. "
              "Include O, C and H if oxides, carbonates or hydroxides are possible."),
    ],
    include_metals: Annotated[
        bool, Field(description="Also try pure elements, alloys and carbides in a sample that contains oxygen.")
    ] = False,
    radiation: Annotated[Literal["Cu", "Co", "Cr", "Fe", "Mo"], Field(description="X-ray tube of the diffractometer.")] = "Cu",
    instrument: Annotated[
        str, Field(max_length=80, description="Dara's name for the diffractometer. A wrong name returns the full list.")
    ] = DEFAULT_INSTRUMENT,
) -> list:  # fmt: skip
    """
    Name the phases in a measured powder XRD pattern, including mixtures. Experimental.

    Takes 1 to 10 minutes. If the answer is "still running", call again with the same inputs to get the result.
    Ask the user which elements the sample can contain, and never guess them from the file name.
    """
    package = importlib.util.find_spec("dara")
    if package is None:
        raise ToolError(INSTALL_HELP)
    from pymatgen.core import Element

    elements = sorted({e.strip().capitalize() for e in elements})
    if wrong := [e for e in elements if not Element.is_valid_symbol(e)]:
        raise ToolError(f"Not an element: {', '.join(wrong)}. Use symbols such as Fe.")
    devices = Path(package.origin).parent / "data" / "BGMN-Templates" / "Devices"
    instruments = sorted(p.stem for p in devices.glob("*.geq"))
    if instrument not in instruments:
        raise ToolError(f"Unknown instrument '{instrument}'. Use one of: {', '.join(instruments)}")
    path = Path(pattern_file).expanduser()
    if path.suffix.lower() not in FILE_TYPES:
        raise ToolError(f"Use a {', '.join(FILE_TYPES)} file. An .xy file is text with two columns: 2θ in degrees and intensity.")
    if not path.is_file():
        raise ToolError(f"There is no file {path}. Give the full path on the computer where this server runs.")
    if path.stat().st_size > MAX_FILE_BYTES:
        raise ToolError("This file is over 20 MB, which is too large for a powder pattern.")

    asked = time.monotonic()
    content = path.read_bytes()
    settings = (path.suffix.lower(), elements, include_metals, radiation, instrument)
    key = hashlib.sha256(content + repr(settings).encode()).hexdigest()
    with _lock:
        if key not in jobs:
            while len(jobs) >= MAX_JOBS_KEPT and not next(iter(jobs.values())).running():
                jobs.pop(next(iter(jobs)))  # its folder is deleted with it
            jobs[key] = start(content, *settings)
        job = jobs[key]
    try:
        job.process.wait(max(5, asked + ANSWER_WITHIN - time.monotonic()))
    except subprocess.TimeoutExpired:
        minutes = (time.monotonic() - job.started) / 60
        return [
            f"Still running after {num(minutes, 1, 'minutes')}, comparing {path.name} with {len(job.candidates)} structures. "
            "Call identify_phases again with the same inputs to get the result."
        ]
    if not (job.path / "result.json").exists():
        jobs.pop(key, None)  # so that it can be tried again
        problem = job.path / "error.txt"
        raise ToolError(
            "The phase search failed. "
            + (problem.read_text(encoding="utf-8") if problem.exists() else f"Its process ended with code {job.process.returncode}.")
        )
    result = json.loads((job.path / "result.json").read_text(encoding="utf-8"))
    return report(path.name, job, result, elements, include_metals)
