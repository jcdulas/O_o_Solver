"""Turn the JSON file of run.py into Markdown tables: one table per output scenario, one row per size and path.

Example: python report.py condensation-results.json --output condensation-results.md
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

GIB = 1024.0**3
SCENARIO_TITLES = {
    "one-panel": "Displacements asked on one panel",
    "everywhere": "Displacements asked on every grid point",
}
PATH_NAMES = {
    "full": "Full path",
    "components": "Condensed, the panels as units",
    "automatic-units": "Condensed, units cut by the solver",
    "chosen": "Path chosen by the solver",
    "reanalysis": "Condensed, the panels as units, with a cache",
}
# The first paragraph of the report: what a search engine shows of the page.
OPENING = (
    "Performance figures of the condensed path of O_o_Solver against its full path: the wall time and the peak memory "
    "of linear statics on an assembly of 36 panels joined by fasteners, with one load case per panel, on one machine."
)


def seconds(value: float) -> str:
    """A time with three significant digits."""
    return f"{value:.0f}" if value >= 100.0 else f"{value:#.3g}"


def units_text(run: dict) -> str:
    condensation = run.get("condensation")
    if not condensation:
        return "–"
    text = f"{condensation['condensed_units']} condensed, {condensation['full_units']} full"
    count = condensation["full_units"]
    return text if condensation["path"] == "condensed" else f"full path ({count} unit{'' if count == 1 else 's'})"


def scenario_table(runs: list[dict], reference: dict[int, dict]) -> list[str]:
    lines = ["| Path | DOF | Units | Model | Analysis | Against the full path | Peak memory | Difference |",
             "| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |"]
    for run in runs:
        if run["status"] != "ok":
            lines.append(f"| {PATH_NAMES[run['path']]} | – | – | – | {run['status']} | – | – | – |")
            continue
        full = reference.get(run["divisions"])
        ratio = f"{run['run_s'] / full['run_s']:.2f}" if full and run["path"] != "full" else "–"
        difference = f"{run['difference']:.1e}" if "difference" in run else "–"
        lines.append(f"| {PATH_NAMES[run['path']]} | {run['dofs']:,} | {units_text(run)} | {seconds(run['model_s'])} | "
                     f"{seconds(run['run_s'])} | {ratio} | {run['peak_memory_bytes'] / GIB:.2f} GiB | {difference} |")
    return lines


def reanalysis_table(runs: list[dict]) -> list[str]:
    lines = ["| DOF | Outputs | First analysis | Analysis after the change | Units from the cache | Units condensed |",
             "| ---: | --- | ---: | ---: | ---: | ---: |"]
    for run in runs:
        again = run.get("reanalysis")
        if run["status"] != "ok" or not again:
            continue
        lines.append(f"| {run['dofs']:,} | {run['scenario']} | {seconds(run['run_s'])} | {seconds(again['run_s'])} | "
                     f"{again['units_from_cache']} | {again['units_condensed']} |")
    return lines


def report(document: dict) -> str:
    machine, software, runs = document["machine"], document["software"], document["runs"]
    lines = [
        "# Condensation benchmark",
        "",
        OPENING,
        "",
        f"- Machine: {machine['cpu']}, {machine['physical_cores']} cores, {machine['logical_cores']} logical "
        f"cores, {machine['memory_bytes'] / GIB:.0f} GiB of memory, {machine['os']}.",
        f"- Software: oo-solver {software['oo-solver']}, oo-model {software['oo-model']}, "
        f"Python {software['python']}; {document['settings']['threads']} threads."
        + (f" Note: {document['note']}." if document.get("note") else ""),
        f"- Measured on {document['date']}.",
        "",
        "Times in seconds. *Model*: building the solver's model from the deck, with its units when the solver cuts "
        "them. *Analysis*: the wall time of the analysis. *Against the full path*: the time of the analysis over that "
        "of the full path on the same model. *Peak memory*: the peak resident memory of the process. *Difference*: "
        "the largest difference of the displacements of the last panel from those of the full path, over the largest "
        "displacement.",
    ]
    for scenario, title in SCENARIO_TITLES.items():
        selected = [run for run in runs if run["scenario"] == scenario]
        if not selected:
            continue
        reference = {run["divisions"]: run for run in selected if run["path"] == "full" and run["status"] == "ok"}
        lines += ["", f"## {title}", "", *scenario_table(selected, reference)]
    choices = [run for run in runs if run["path"] == "chosen" and run.get("condensation", {}).get("path_choice")]
    if choices:
        lines += ["", "## What the solver chose", ""]
        lines += [f"- {run['dofs']:,} DOF, {run['scenario']}: {run['condensation']['path_choice']}." for run in choices]
    again = reanalysis_table(runs)
    if len(again) > 2:
        lines += ["", "## Reanalysis after the thickness of one panel changed", "", *again]
    return "\n".join(lines) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("results", type=Path)
    parser.add_argument("--output", type=Path)
    arguments = parser.parse_args()
    text = report(json.loads(arguments.results.read_text(encoding="utf-8")))
    if arguments.output:
        arguments.output.write_text(text, encoding="utf-8", newline="\n")
    else:
        sys.stdout.reconfigure(encoding="utf-8")
        print(text)


if __name__ == "__main__":
    main()
