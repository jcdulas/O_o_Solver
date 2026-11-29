# Condensation benchmark

What the condensed path of O_o_Solver costs against its full path on an assembly, and what the solver chooses when
it is left the choice. The model is an assembly of 36 flat panels, each of n × n `ShellQuad4` with a property of its
own, joined along every shared edge by a fastener between each pair of facing grid points; one edge of the assembly
is clamped. The analysis is linear statics with 36 load cases, one force per panel. Two output scenarios are run: the
displacements of one panel, and those of every grid point.

The scripts use the published Python packages `oo-solver` and `oo-model` and nothing of the repository, so that
anyone can run them on their own machine. They need the condensed path of the Python package, which follows version
0.2.8.

## Paths

| Path | Units | `model_from_reader` | `run` |
| --- | --- | --- | --- |
| Full path | – | `model_from_reader(deck)` | `run("statics")` |
| Condensed, the panels as units | the 36 components of the model | `condensation=True` | `condensation="recommended"` |
| Condensed, units cut by the solver | the subtrees of the elimination tree that fit the bound | `condensation="automatic"` | `condensation="recommended"` |
| Path chosen by the solver | cut by the solver | `condensation="automatic"` | `condensation="automatic"` |
| Reanalysis | the panels, with a condensation cache | `condensation=True` | `condensation="recommended", cache=...`, then again after the thickness of one panel changed |

Every path is compared with the full path on the displacements of the last panel in every load case.

## Files

| File | Purpose |
| --- | --- |
| [models.py](models.py) | The assembly, written in the `.oos` text format. |
| [run.py](run.py) | The runner: one process per run, results in a JSON file. |
| [report.py](report.py) | Markdown tables from the JSON file. |
| [results.md](results.md), [results.json](results.json) | The measurements published in [Large models by condensation](../../condensation.md), and their raw data. |

## Running it

```bash
python -m venv condensation-venv
source condensation-venv/bin/activate        # Windows: condensation-venv\Scripts\activate
python -m pip install oo-solver psutil       # oo-model comes with oo-solver
python docs/benchmarks/condensation/run.py --output condensation-results.json
python docs/benchmarks/condensation/report.py condensation-results.json --output condensation-results.md
```

Options of `run.py`:

| Option | Default | Meaning |
| --- | --- | --- |
| `--divisions` | `20 40 66` | Elements along a side of a panel: about 95 000, 363 000 and 970 000 degrees of freedom. |
| `--scenarios` | both | `one-panel`, `everywhere`: where the displacements are asked. |
| `--paths` | all | `full`, `components`, `automatic-units`, `chosen`, `reanalysis`. |
| `--threads` | the logical cores | Thread count passed to `model_from_reader` and `run`. |
| `--output` | `condensation-results.json` | The JSON file, rewritten after every run. |
| `--note` | | A remark on the software measured, kept with the results (a development build). |

Run it on a machine with nothing else running, since other work changes the times.
