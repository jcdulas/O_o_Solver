"""Measure the condensed path against the full path on an assembly of panels joined by fasteners.

For each size and each output scenario, a fresh Python process per path reads the deck, builds the solver's model
and runs linear statics with one load case per panel:

- full: the full path;
- components: the units are the panels (the components of the model), condensed as the plan recommends;
- automatic-units: the units are cut by the solver from the structure of the stiffness matrix;
- chosen: the solver chooses the path (condensation="automatic" at both steps);
- reanalysis: the path of `components` with a condensation cache, run a second time after the thickness of one
  panel changed: only that panel is condensed again.

Each run reports its times, the peak memory of its process and the largest difference of its displacements on the
last panel from those of the full path. The results go to a JSON file; report.py makes the tables.

Example: python run.py --divisions 20 40 --output condensation-results.json
"""

from __future__ import annotations

import argparse
import datetime
import json
import platform
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import psutil

import models

RESULT_PREFIX = "CONDENSATION-RESULT "
FORMAT_VERSION = 1
PATHS = ("full", "components", "automatic-units", "chosen", "reanalysis")
CHANGED_PANEL = 14          # the panel whose thickness changes in the reanalysis
CHANGED_THICKNESS = 0.005


def peak_memory_bytes() -> int:
    """The peak resident memory of this process so far."""
    if sys.platform == "win32":
        return int(psutil.Process().memory_info().peak_wset)
    import resource  # not on Windows

    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(peak if sys.platform == "darwin" else peak * 1024)  # bytes on macOS, kibibytes on Linux


def displacements_on(result: dict, node_ids: list[int]) -> np.ndarray:
    """The displacements of the grid points `node_ids` in every load case: (cases, points, 6)."""
    tables = sorted((t for t in result["nodal_tables"] if t["kind"] == "displacements"), key=lambda t: t["subcase"])
    rows = np.searchsorted(tables[0]["ids"], node_ids)
    return np.stack([table["values"][rows] for table in tables])


def timed(action):
    start = time.perf_counter()
    value = action()
    return value, time.perf_counter() - start


def measure_in_this_process(spec: dict) -> dict:
    """Read, build and run one path; the dictionary that the parent process reads."""
    import oo_model
    import oo_solver

    path, threads = spec["path"], spec["threads"]
    made = models.assembly(spec["divisions"], spec["scenario"])
    deck_path = Path(spec["work"]) / "assembly.oos"
    deck_path.write_text(made.text)
    deck, read_seconds = timed(lambda: oo_model.read_model(str(deck_path)))
    units = {"full": None, "components": True, "reanalysis": True}.get(path, "automatic")
    model, model_seconds = timed(lambda: oo_solver.model_from_reader(deck, condensation=units, threads=threads))
    settings = {"threads": threads}
    cache = None
    if path in ("components", "automatic-units", "reanalysis"):
        settings["condensation"] = "recommended"
    elif path == "chosen":
        settings["condensation"] = "automatic"
    if path == "reanalysis":
        cache = oo_solver.condensation_cache(memory_bytes=8 << 30)
        settings["cache"] = cache
    result, run_seconds = timed(lambda: model.run("statics", **settings))
    measurement = {
        "status": "ok", "dofs": made.dofs, "elements": made.elements, "fasteners": made.fasteners,
        "cases": made.cases, "read_s": read_seconds, "model_s": model_seconds, "run_s": run_seconds,
        "budget_peak_bytes": int(result["report"]["peak_budget_bytes"]),
        "stages": {name: float(seconds) for name, seconds in result["report"]["stages"].items()},
        "units": model.condensation_units,
    }
    condensation = result["condensation"]
    if condensation:
        measurement["condensation"] = {
            "condensed_units": len(condensation["condensed_units"]), "full_units": len(condensation["full_units"]),
            "interface_dofs": condensation["interface_dofs"], "path": condensation["path"],
            "path_choice": condensation["path_choice"], "note": condensation["note"]}
    moved = displacements_on(result, made.output_nodes)
    reference = Path(spec["work"]) / f"reference-{spec['divisions']}-{spec['scenario']}.npy"
    if path == "full":
        np.save(reference, moved)
    elif reference.exists():
        expected = np.load(reference)
        measurement["difference"] = float(np.abs(moved - expected).max() / np.abs(expected).max())
    if path == "reanalysis":
        # The same assembly with one panel thicker: every other panel is found in the cache.
        changed = models.assembly(spec["divisions"], spec["scenario"], {CHANGED_PANEL: CHANGED_THICKNESS})
        deck_path.write_text(changed.text)
        deck = oo_model.read_model(str(deck_path))
        again, again_model_seconds = timed(lambda: oo_solver.model_from_reader(deck, condensation=True))
        before = cache.statistics()
        _, again_seconds = timed(lambda: again.run("statics", **settings))
        after = cache.statistics()
        measurement["reanalysis"] = {
            "model_s": again_model_seconds, "run_s": again_seconds,
            "units_from_cache": after["memory_hits"] - before["memory_hits"],
            "units_condensed": after["misses"] - before["misses"]}
    measurement["peak_memory_bytes"] = peak_memory_bytes()
    return measurement


def child_main(spec_text: str) -> None:
    try:
        measurement = measure_in_this_process(json.loads(spec_text))
    except Exception as error:  # reported to the parent as a failed run
        measurement = {"status": "failed", "error": f"{type(error).__name__}: {error}"}
    print(RESULT_PREFIX + json.dumps(measurement), flush=True)


def run_child(spec: dict) -> dict:
    command = [sys.executable, str(Path(__file__).resolve()), "--child", json.dumps(spec)]
    done = subprocess.run(command, capture_output=True, text=True, cwd=Path(__file__).resolve().parent)
    for line in done.stdout.splitlines():
        if line.startswith(RESULT_PREFIX):
            return json.loads(line[len(RESULT_PREFIX):])
    return {"status": "failed", "error": f"exit code {done.returncode}: {done.stderr[-2000:]}"}


def cpu_name() -> str:
    if sys.platform == "win32":
        import winreg

        key = winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"HARDWARE\DESCRIPTION\System\CentralProcessor\0")
        return str(winreg.QueryValueEx(key, "ProcessorNameString")[0]).strip()
    if sys.platform == "darwin":
        command = ["sysctl", "-n", "machdep.cpu.brand_string"]
        return subprocess.run(command, capture_output=True, text=True).stdout.strip()
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor()


def machine_description() -> dict:
    return {"cpu": cpu_name(), "physical_cores": psutil.cpu_count(logical=False),
            "logical_cores": psutil.cpu_count(logical=True), "memory_bytes": psutil.virtual_memory().total,
            "os": platform.platform()}


def software_description() -> dict:
    from importlib import metadata

    return {"oo-solver": metadata.version("oo-solver"), "oo-model": metadata.version("oo-model"),
            "python": platform.python_version()}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--child", help=argparse.SUPPRESS)
    parser.add_argument("--divisions", type=int, nargs="+", default=[20, 40, 66],
                        help="elements along a side of a panel (the assembly has 36 panels)")
    parser.add_argument("--scenarios", nargs="+", default=list(models.SCENARIOS), choices=models.SCENARIOS)
    parser.add_argument("--paths", nargs="+", default=list(PATHS), choices=PATHS)
    parser.add_argument("--threads", type=int, default=psutil.cpu_count(logical=True))
    parser.add_argument("--output", type=Path, default=Path("condensation-results.json"))
    parser.add_argument("--note", default="", help="a remark on the software measured, kept with the results")
    arguments = parser.parse_args()
    if arguments.child:
        child_main(arguments.child)
        return
    document = {"format": FORMAT_VERSION, "date": datetime.datetime.now(datetime.timezone.utc).isoformat(),
                "machine": machine_description(), "software": software_description(),
                "settings": {"threads": arguments.threads, "panels": models.PANELS ** 2},
                "note": arguments.note, "runs": []}
    with tempfile.TemporaryDirectory() as work:
        for divisions in arguments.divisions:
            for scenario in arguments.scenarios:
                # The full path first: the other paths are compared with its displacements.
                for path in sorted(arguments.paths, key=lambda name: name != "full"):
                    spec = {"divisions": divisions, "scenario": scenario, "path": path,
                            "threads": arguments.threads, "work": work}
                    measurement = run_child(spec)
                    document["runs"].append({**{k: spec[k] for k in ("divisions", "scenario", "path", "threads")},
                                             **measurement})
                    arguments.output.write_text(json.dumps(document, indent=1) + "\n", encoding="utf-8",
                                                newline="\n")
                    summary = (f"{measurement['run_s']:.2f} s, {measurement['peak_memory_bytes'] / 2**30:.2f} GiB"
                               if measurement["status"] == "ok" else measurement.get("error", measurement["status"]))
                    print(f"{divisions:4d} {scenario:10s} {path:16s} {summary}", flush=True)


if __name__ == "__main__":
    main()
