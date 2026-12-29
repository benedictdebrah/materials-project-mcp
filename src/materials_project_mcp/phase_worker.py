"""Find the phases in an XRD pattern with Dara. Runs as its own process, started by tools/phases.py.

Reads job.json, the pattern and the candidate CIF files from a folder, and writes result.json or error.txt there.
Dara is heavy, uses every processor core and prints to standard output, so it must stay out of the server's process.
"""

import json
import os
import platform
import sys
import threading
import zipfile
from pathlib import Path

from materials_project_mcp.analysis import local_ray

BGMN_URL = "https://cedergrouphub.github.io/dara/_static/bgmnwin_{system}.zip"
TIME_LIMIT = 45 * 60  # seconds


def fail(folder: Path, message: str) -> None:
    (folder / "error.txt").write_text(message, encoding="utf-8")
    os._exit(1)  # sys.exit would wait for the threads


def take_over_stdin() -> int:
    """Keep standard input for ourselves, and give BGMN an empty one. On Windows, sharing it makes BGMN hang."""
    ours = os.dup(0)
    empty = os.open(os.devnull, os.O_RDONLY)
    os.dup2(empty, 0)
    os.close(empty)
    return ours


def stop_with_the_server(folder: Path, stdin: int) -> None:
    """The server holds our standard input open, so it closes even if the server is killed."""
    while os.read(stdin, 1024):
        pass
    fail(folder, "The server stopped.")


def install_bgmn() -> None:
    """
    Download BGMN, the fitting program Dara uses, from Dara's website.

    Dara does this itself, but once per process at the same time, and without the version for Apple processors.
    """
    import dara.bgmn
    import requests

    folder = Path(dara.bgmn.__file__).parent
    if (folder / "BGMNwin").is_dir():
        return
    system = platform.system()
    if system == "Darwin" and platform.machine() == "arm64":
        system = "Darwin_m1"
    try:
        response = requests.get(BGMN_URL.format(system=system), timeout=60)
        response.raise_for_status()
    except requests.RequestException as error:
        raise RuntimeError(
            "BGMN, the fitting program, could not be downloaded from cedergrouphub.github.io. "
            "Check the internet connection, and whether a firewall blocks that address."
        ) from error
    archive, unpacked = folder / f"bgmn-{os.getpid()}.zip", folder / f"bgmn-{os.getpid()}"
    archive.write_bytes(response.content)
    with zipfile.ZipFile(archive) as file:
        file.extractall(unpacked)
    archive.unlink()
    for program in (unpacked / "BGMNwin").iterdir():
        program.chmod(0o755)
    (unpacked / "BGMNwin").rename(folder / "BGMNwin")  # in one step, so an interrupted download leaves nothing behind


def skip_plot_markers() -> None:
    """
    Leave out a step that Dara repeats for every candidate: finding the peaks of the same pattern again.

    It takes most of the time and only adds markers to plots that are not used here.
    """
    import dara.refine

    dara.refine._attach_peak_markers = lambda *args, **kwargs: None


def summarize(solution) -> dict:
    """The parts of one of Dara's answers that are shown to the user."""
    weights = solution.refinement_result.get_phase_weights()
    phases = []
    for group in solution.phases:
        names = [phase.path.stem for phase in group]
        fitted = next((name for name in names if name in weights), names[0])
        phases.append({"name": fitted, "weight": weights.get(fitted), "similar": [n for n in names if n != fitted]})
    return {
        "rwp": solution.refinement_result.lst_data.rwp,
        "phases": sorted(phases, key=lambda phase: -(phase["weight"] or 0)),
        "unexplained": [[float(v) for v in peak[:2]] for peak in solution.missing_peaks or []],
    }


def search(folder: Path) -> dict:
    job = json.loads((folder / "job.json").read_text(encoding="utf-8"))
    local_ray.replace_ray(setup=skip_plot_markers)
    install_bgmn()
    skip_plot_markers()

    from dara.search.core import search_phases

    solutions = search_phases(
        folder / job["pattern"],
        sorted((folder / "candidates").glob("*.cif")),
        wavelength=job["radiation"],
        instrument_profile=job["instrument"],
        phase_params={"lattice_range": job["cell_tolerance"]},
    )
    result = {"solutions": [summarize(s) for s in solutions[:5]]}
    if solutions:
        plot = solutions[0].refinement_result.plot_data
        result["plot"] = {"x": list(plot.x), "measured": list(plot.y_obs), "fit": list(plot.y_calc)}
    return result


def main(folder: Path) -> None:
    threading.Thread(target=stop_with_the_server, args=(folder, take_over_stdin()), daemon=True).start()
    limit = threading.Timer(TIME_LIMIT, fail, (folder, f"Stopped after {TIME_LIMIT // 60} minutes without an answer."))
    limit.daemon = True
    limit.start()
    if hasattr(os, "nice"):
        os.nice(10)  # keep the computer usable meanwhile
    try:
        result = search(folder)
    except ZeroDivisionError:  # how Dara ends when every candidate failed
        fail(folder, "None of the candidate structures could be fitted to this pattern.")
    except Exception as error:
        import traceback

        traceback.print_exc()
        fail(folder, f"{type(error).__name__}: {str(error)[:500]}")
    partial = folder / "result.partial"
    partial.write_text(json.dumps(result), encoding="utf-8")
    partial.rename(folder / "result.json")
    os._exit(0)  # do not wait for the processes that Dara used; they stop with this one


if __name__ == "__main__":
    main(Path(sys.argv[1]))
