"""Compare the memory estimate of a run with the smallest memory budget the run passes in.

For each case a fresh Python process reads the deck (oo_model.read_model), builds the solver's model
(oo_solver.model_from_reader), asks the estimate (Model.estimate), runs the analysis with the memory of the machine
(the peak of its budget), then searches by bisection the smallest memory_bytes the same run passes in, within 2 %.
The models are those of the two other benchmarks: the plate, the cylinder, the wing box and the block of the scaling
benchmark, and the assembly of 36 panels of the condensation benchmark, which has 36 load cases; and the plate with
rigid elements on it (write_starred_plate), the one model with dependent degrees of freedom.

The results go to a JSON file, written after every case, and to a Markdown table; --report-only makes the table
again from the JSON file, and --resume measures only the cases the JSON file does not have.

Example: python run.py --output results.json --report results.md
"""

from __future__ import annotations

import argparse
import datetime
import importlib.util
import json
import platform
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import psutil

HERE = Path(__file__).resolve().parent

RESULT_PREFIX = "MEMORY-ESTIMATE-RESULT "
FORMAT_VERSION = 1
SEARCH_TOLERANCE = 0.02  # the smallest budget is found within this share of itself
GROWTH = 1.25            # the step of the search above a budget that fails
MB = 1.0e6
GIB = 2.0 ** 30

# The cases: (model, target DOFs, analysis, threads, element formulation, units, condensation, memory mode, eigenvalue
# solver). `units`: None (a model read without units), "automatic" (cut by the solver) or "components" (those of the
# model). The eigenvalue solver: None (the Lanczos solver in memory) or "out_of_core" (its factor in scratch files).
CASES = [
    ("plate", 6e3, "statics", 1, None, None, None, None, None),
    ("plate", 1e5, "statics", 1, None, None, None, None, None),
    ("plate", 1e5, "statics", 6, None, None, None, None, None),
    ("cylinder", 1e5, "statics", 1, None, None, None, None, None),
    ("wingbox", 1e5, "statics", 1, None, None, None, None, None),
    ("block", 1e5, "statics", 1, None, None, None, None, None),
    ("assembly", 1e5, "statics", 6, None, None, None, None, None),
    ("plate", 1e6, "statics", 6, None, None, None, None, None),
    ("block", 3e5, "statics", 6, None, None, None, None, None),
    ("plate", 2e4, "statics", 1, "MixedHybridFormulation", None, None, None, None),
    ("plate", 1e5, "modes", 1, None, None, None, None, None),
    ("block", 1e5, "modes", 1, None, None, None, None, None),
    ("plate", 4e5, "modes", 6, None, None, None, None, None),
    ("plate", 2e4, "modes", 6, "MixedHybridFormulation", None, None, None, None),
    ("plate", 1e5, "buckling", 1, None, None, None, None, None),
    ("cylinder", 4e5, "buckling", 6, None, None, None, None, None),
    ("plate", 1e5, "statics", 6, None, "automatic", "recommended", "speed", None),
    ("plate", 1e5, "statics", 6, None, "automatic", "recommended", "auto", None),
    ("plate", 1e5, "statics", 6, None, "automatic", "recommended", "low_memory", None),
    ("block", 1e5, "statics", 6, None, "automatic", "recommended", "speed", None),
    ("plate", 4e5, "statics", 6, None, "automatic", "all", "auto", None),
    ("assembly", 1e5, "statics", 6, None, "components", "recommended", "speed", None),
    ("assembly", 1e5, "statics", 6, None, "components", "recommended", "auto", None),
    ("plate", 1e5, "modes", 1, None, None, None, None, "out_of_core"),
    ("plate", 4e5, "modes", 6, None, None, None, None, "out_of_core"),
    ("block", 1e5, "modes", 6, None, None, None, None, "out_of_core"),
    ("plate", 1e5, "buckling", 1, None, None, None, None, "out_of_core"),
    ("starred plate", 1e5, "statics", 1, None, None, None, None, None),
    ("starred plate", 4e5, "statics", 6, None, None, None, None, None),
    ("starred plate", 1e5, "modes", 1, None, None, None, None, None),
    ("starred plate", 1e5, "buckling", 1, None, None, None, None, None),
]
CASE_KEYS = ("model", "target_dofs", "analysis", "threads", "formulation", "units", "condensation", "memory_mode",
             "eigen_solver")
TITLES = {"plate": "Square plate, ShellQuad4", "cylinder": "Cylinder, ShellQuad4", "wingbox": "Wing box, ShellQuad4",
          "block": "Block, SolidHexa", "assembly": "Assembly of 36 panels, 36 load cases",
          "starred plate": "Square plate with rigid elements, ShellQuad4"}
# The plate with rigid elements: a RigidBodyStar on 3 x 3 grid points every STAR_PITCH_DOFS degrees of freedom of
# the plate along each side (6 across the plate of 100 000 degrees of freedom: 36 of them), its reference point
# STAR_HEIGHT above the plate.
STAR_PITCH_DOFS = 1.0e5 / 36
STAR_HEIGHT = 0.05


# ---------------------------------------------------------------------------------------------------------------------
# One case, in its own process


def models_of(benchmark: str):
    """The models.py of another benchmark (both benchmarks name their module the same)."""
    name = f"{benchmark}_models"
    spec = importlib.util.spec_from_file_location(name, HERE.parent / benchmark / "models.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module  # before it runs: its dataclasses look their module up
    spec.loader.exec_module(module)
    return module


def write_starred_plate(spec: dict, path: Path) -> None:
    """The plate of the scaling benchmark with rigid elements on it: each takes the six degrees of freedom of 3 x 3
    grid points from a reference point of its own above them, so that 54 degrees of freedom depend on 6."""
    plate = models_of("scaling").MODELS["plate"]
    n = plate.size_for_dofs(spec["target_dofs"])
    plate.write(path, n, spec["analysis"])
    across = max(1, round((spec["target_dofs"] / STAR_PITCH_DOFS) ** 0.5))
    step = plate.SIDE / n
    next_node = (n + 1) ** 2 + 1
    next_element = n * n + 1
    lines = []
    for a in range(across):
        for b in range(across):
            i = 2 + (n - 4) * (2 * a + 1) // (2 * across)
            j = 2 + (n - 4) * (2 * b + 1) // (2 * across)
            lines.append(f"Node;{next_node};;{i * step:.6f};{j * step:.6f};{STAR_HEIGHT}")
            legs = [plate.node(n, i + di, j + dj) for di in (-1, 0, 1) for dj in (-1, 0, 1)]
            lines.append(f"RigidBodyStar;{next_element};{next_node};123456;" + ";".join(str(leg) for leg in legs))
            next_node += 1
            next_element += 1
    with path.open("a", newline="\n") as deck:
        deck.write("\n".join(lines) + "\n")


def write_deck(spec: dict, path: Path) -> None:
    """The deck of the case, written in the .oos text format."""
    if spec["model"] == "starred plate":
        write_starred_plate(spec, path)
        return
    if spec["model"] == "assembly":
        assembly_models = models_of("condensation")
        panels = assembly_models.PANELS
        divisions = max(2, round((spec["target_dofs"] / (6 * panels * panels)) ** 0.5) - 1)
        path.write_text(assembly_models.assembly(divisions, "everywhere").text)
        return
    model = models_of("scaling").MODELS[spec["model"]]
    model.write(path, model.size_for_dofs(spec["target_dofs"]), spec["analysis"])


def measure_in_this_process(spec: dict) -> dict:
    """The estimate, the run with the memory of the machine and the smallest budget of one case."""
    import oo_model
    import oo_solver

    with tempfile.TemporaryDirectory() as folder:
        measurement = measure_in_folder(spec, Path(folder), oo_model, oo_solver)
    return measurement


def measure_in_folder(spec: dict, folder: Path, oo_model, oo_solver) -> dict:
    """measure_in_this_process with its deck and its scratch files in `folder`."""
    path = folder / "deck.oos"
    write_deck(spec, path)
    deck = oo_model.read_model(str(path))
    model_options = {}
    if spec["formulation"]:
        model_options["formulation"] = spec["formulation"]
    if spec["units"] == "automatic":
        model_options.update(condensation="automatic", threads=spec["threads"])
    elif spec["units"] == "components":
        model_options["condensation"] = True
    model = oo_solver.model_from_reader(deck, **model_options)
    del deck
    run_options = {"threads": spec["threads"]}
    if spec["condensation"]:
        run_options.update(condensation=spec["condensation"], memory_mode=spec["memory_mode"])
    if spec["eigen_solver"]:
        run_options.update(eigen_solver=spec["eigen_solver"], scratch_dir=str(folder))

    start = time.perf_counter()
    estimate = model.estimate(spec["analysis"], **run_options)
    estimate_seconds = time.perf_counter() - start
    path_estimate = estimate[estimate["path"]]

    start = time.perf_counter()
    result = model.run(spec["analysis"], **run_options)
    run_seconds = time.perf_counter() - start
    report = result["report"]
    peak = int(report["peak_budget_bytes"])
    taken = "full" if result["condensation"] is None else result["condensation"]["path"]
    del result

    def passes(budget: int) -> bool:
        try:
            model.run(spec["analysis"], memory_bytes=budget, **run_options)
            return True
        except RuntimeError as error:
            if "memory budget exceeded" not in str(error):
                raise
            return False

    # `low` fails and `high` passes. A path whose plan asks more than the run then uses is refused at its peak.
    low, high = 0, peak
    while not passes(high):
        low, high = high, int(GROWTH * high)
    while high - low > SEARCH_TOLERANCE * high:
        middle = (low + high) // 2
        if passes(middle):
            high = middle
        else:
            low = middle
    return {
        "status": "ok", "dofs": int(report["dofs"]), "solved_dofs": int(estimate["solved_dofs"]),
        "path": taken, "estimated_path": estimate["path"], "estimate_bytes": int(path_estimate["memory_bytes"]),
        "estimate_note": path_estimate["note"],
        "terms": [{"name": term["name"], "bytes": int(term["bytes"])} for term in path_estimate["terms"]],
        "smallest_budget_bytes": high, "peak_budget_bytes": peak,
        "estimate_s": estimate_seconds, "run_s": run_seconds,
    }


def child_main(spec_text: str) -> None:
    try:
        measurement = measure_in_this_process(json.loads(spec_text))
    except Exception as error:  # reported to the parent: a case that fails is a result too
        measurement = {"status": "failed", "error": f"{type(error).__name__}: {error}"}
    print(RESULT_PREFIX + json.dumps(measurement), flush=True)


# ---------------------------------------------------------------------------------------------------------------------
# The benchmark


def run_child(spec: dict) -> dict:
    completed = subprocess.run([sys.executable, str(Path(__file__).resolve()), "--child", json.dumps(spec)],
                               capture_output=True, text=True)
    for line in completed.stdout.splitlines():
        if line.startswith(RESULT_PREFIX):
            return json.loads(line[len(RESULT_PREFIX):])
    return {"status": "failed", "error": (completed.stderr or completed.stdout).strip()[-400:]}


def package_version(name: str) -> str | None:
    from importlib import metadata

    try:
        return metadata.version(name)
    except metadata.PackageNotFoundError:
        return None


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


def machine() -> dict:
    return {"cpu": cpu_name(), "physical_cores": psutil.cpu_count(logical=False),
            "logical_cores": psutil.cpu_count(logical=True), "memory_bytes": psutil.virtual_memory().total,
            "os": platform.platform()}


def megabytes(value: int) -> str:
    return f"{value / MB:,.0f}"


def path_label(run: dict) -> str:
    if run["path"] == "full":
        return f"full, `{run['eigen_solver']}`" if run.get("eigen_solver") else "full"
    units = "cut by the solver" if run["units"] == "automatic" else "of the model"
    return f"condensed, `{run['memory_mode']}`, units {units}"


def table(runs: list[dict]) -> list[str]:
    lines = ["| Model | Analysis | Path | Threads | DOF | Estimate (MB) | Smallest budget (MB) | Estimate / budget | "
             "Peak with all the memory (MB) | Estimate (s) | Run (s) |",
             "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for run in runs:
        name = TITLES[run["model"]] + (", mixed hybrid formulation" if run["formulation"] else "")
        if run["status"] != "ok":
            lines.append(f"| {name} | {run['analysis']} | – | {run['threads']} | – | failed: {run['error'][:80]} "
                         "| – | – | – | – | – |")
            continue
        ratio = run["estimate_bytes"] / run["smallest_budget_bytes"]
        lines.append(f"| {name} | {run['analysis']} | {path_label(run)} | {run['threads']} | {run['dofs']:,} | "
                     f"{megabytes(run['estimate_bytes'])} | {megabytes(run['smallest_budget_bytes'])} | {ratio:.2f} | "
                     f"{megabytes(run['peak_budget_bytes'])} | {run['estimate_s']:.2f} | {run['run_s']:.2f} |")
    return lines


def write_report(results: dict, path: Path) -> None:
    machine, software = results["machine"], results["software"]
    lines = [
        "# Memory estimate benchmark", "",
        "The memory estimate of a run of O_o_Solver (`estimate`) beside the smallest memory budget the same run "
        "passes in, found by bisection within 2 %, on one machine.", "",
        f"- Machine: {machine['cpu']}, {machine['physical_cores']} cores, {machine['logical_cores']} logical cores, "
        f"{machine['memory_bytes'] / GIB:.0f} GiB of memory, {machine['os']}.",
        f"- Software: oo-solver {software['oo_solver']}, oo-model {software['oo_model']}, Python "
        f"{software['python']}." + (f" Note: {results['note']}." if results.get("note") else ""),
        f"- Measured on {results['date']}.", "",
        "*Estimate*: the smallest budget the path the run takes is estimated to pass in. *Smallest budget*: the "
        "smallest `memory_bytes` the run passes in. *Peak with all the memory*: the largest memory the budget of the "
        "run held when it was given the memory of the machine. *Estimate (s)* and *Run (s)*: the wall time of the "
        "estimate and of the run with all the memory. Megabytes of 10⁶ bytes.", "",
        "## Full path", "", *table([run for run in results["runs"] if run["units"] is None]), "",
        "## Condensed path", "",
        "A condensed run makes its memory plan before it condenses anything and stops when the plan does not fit: "
        "the estimate is that plan, so the smallest budget is the estimate, within the 2 % of the search (found from "
        "above: a ratio of 0.99). With all the memory a run keeps more than its plan asks at the least: every "
        "recovery and the factors that fit.", "",
        *table([run for run in results["runs"] if run["units"] is not None]), ""]
    path.write_text("\n".join(lines), encoding="utf-8", newline="\n")


def save(results: dict, path: Path) -> None:
    """The results so far, so that an interrupted benchmark keeps what it measured."""
    path.write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8", newline="\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--output", type=Path, default=HERE / "results.json")
    parser.add_argument("--report", type=Path, default=HERE / "results.md")
    parser.add_argument("--note", default="", help="a sentence about the software measured, added to the report")
    parser.add_argument("--report-only", action="store_true", help="make the report again from the JSON file")
    parser.add_argument("--resume", action="store_true", help="measure only the cases the JSON file does not have")
    parser.add_argument("--child", help=argparse.SUPPRESS)
    arguments = parser.parse_args()
    if arguments.child:
        child_main(arguments.child)
        return
    if arguments.report_only:
        write_report(json.loads(arguments.output.read_text(encoding="utf-8")), arguments.report)
        return
    results = {
        "format_version": FORMAT_VERSION,
        "date": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "machine": machine(),
        "software": {"oo_solver": package_version("oo-solver"), "oo_model": package_version("oo-model"),
                     "python": platform.python_version()},
        "note": arguments.note, "runs": []}
    measured = {}
    if arguments.resume and arguments.output.exists():
        for run in json.loads(arguments.output.read_text(encoding="utf-8"))["runs"]:
            if run["status"] == "ok":
                measured[tuple(run.get(key) for key in CASE_KEYS)] = run
    for case in CASES:
        spec = dict(zip(CASE_KEYS, case))
        if case in measured:
            results["runs"].append(measured[case])
            save(results, arguments.output)
            continue
        measurement = run_child(spec)
        results["runs"].append({**spec, **measurement})
        save(results, arguments.output)
        print(" ".join(str(value) for value in case), "->",
              measurement.get("error") or f"estimate {megabytes(measurement['estimate_bytes'])} MB, smallest budget "
              f"{megabytes(measurement['smallest_budget_bytes'])} MB", flush=True)
    write_report(results, arguments.report)


if __name__ == "__main__":
    main()
