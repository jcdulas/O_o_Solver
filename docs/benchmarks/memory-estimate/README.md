# Memory estimate benchmark

How close the memory estimate of a run of O_o_Solver is to what the run needs. For each case the script asks the
estimate (`Model.estimate`), runs the analysis with the memory of the machine, then searches by bisection the
smallest `memory_bytes` the same run passes in, within 2 %. The estimate is meant to be that smallest budget, from
above: a run given its estimate must pass.

The plate with rigid elements is the plate of the scaling benchmark with a `RigidBodyStar` on 3 x 3 grid points
every few thousand degrees of freedom (36 of them on the plate of 100 000): the one model with dependent degrees of
freedom, whose stiffness is reduced in place with the blocks the reduction changes kept beside it.
The other models are those of the two other benchmarks: the plate, the cylinder, the wing box and the block of the
[scaling benchmark](../scaling/README.md), and the assembly of 36 panels of the
[condensation benchmark](../condensation/README.md), which has 36 load cases and results asked at every grid point.
The cases cover linear statics, normal modes and buckling on the full path, on one and on six threads, in both
element formulations of the shells, with the Lanczos solver in memory and with its factor in scratch files, and the
condensed path of statics in its three memory modes.

The script uses the published Python packages `oo-solver` and `oo-model` and the model generators of the two other
benchmark folders, nothing else of the repository. It needs `Model.estimate`, which follows version 0.2.12.

## Files

| File | Purpose |
| --- | --- |
| [run.py](run.py) | The runner: one process per case, the results in a JSON file and a Markdown table. |
| [results.md](results.md), [results.json](results.json) | The measurements published in [Will a run fit the memory?](../../memory-estimate.md), and their raw data. |

## Running it

```bash
python -m venv estimate-venv
source estimate-venv/bin/activate            # Windows: estimate-venv\Scripts\activate
python -m pip install oo-solver numpy psutil # oo-model comes with oo-solver
python docs/benchmarks/memory-estimate/run.py --output estimate-results.json --report estimate-results.md
```

The cases take about twenty-five minutes on a six-core desktop computer and at most 7 GB of memory. The bisection
runs each analysis about eight times; the times in the table are those of the estimate and of the first run.
`--resume` measures only the cases the JSON file does not have, and `--report-only` makes the table again from it.

## Reading the table

- **Estimate**: the smallest budget the path the run takes is estimated to pass in.
- **Smallest budget**: the smallest `memory_bytes` the run was measured to pass in.
- **Estimate / budget**: at 1 or above, a run given its estimate passes.
- **Peak with all the memory**: what the budget of the run held when it was given the memory of the machine. It is
  above the smallest budget on the full path, where a run with memory to spare keeps element matrices between its
  passes and factorises in the parallel order.

On the condensed path a run makes its memory plan before it condenses anything and stops when the plan does not fit:
the estimate is that plan, so the smallest budget is the estimate itself, within the 2 % of the search. With all the
memory a run keeps more than its plan asks at the least (every recovery, the factors that fit), so its peak may be
above the estimate.
