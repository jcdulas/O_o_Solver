# Will a run fit the memory?

A run reserves every large array in a memory budget, by default the memory the machine has left, and stops with a
message when the budget is short ([large models](large-models.md)). `estimate` gives that answer before the run. It
takes the arguments of a run, builds the model of the analysis and analyses its factorisations symbolically, and
assembles and factorises nothing. It gives the smallest memory each path of the analysis needs, whether the run fits
the memory it may use, and what to do when it does not.

It costs the first stage of a run: 1.3 s where the run takes 5.3 s for the statics of a plate of a million degrees of
freedom on six threads.

## Asking

The arguments are those of the run whose memory is asked: the analysis, the memory it may use, its threads, its
subcases, its condensation, its eigenvalue solver.

```python
model = oo_solver.model_from_reader(deck, condensation="automatic")
estimate = model.estimate("statics", memory_bytes=8 * 2**30)
print(estimate["advice"])
if estimate["fits"]:
    run = model.run("statics", memory_bytes=8 * 2**30)
```

```javascript
const estimate = solver.estimate(model, "statics", { memoryBytes: 8 * 2 ** 30 });
console.log(estimate.advice);
```

```cpp
#include "oos/api/RunEstimate.hpp"

oos::api::AnalysisSettings settings;
settings.memoryBytes = std::uint64_t{8} << 30;
const oos::api::RunEstimate estimate = oos::api::estimateRun(*model, oos::api::Analysis::Statics, settings);
```

Without a memory, the estimate is compared with the memory the machine has left when it is asked.

## What it gives

| Python | JavaScript | C++ (`oos::api::RunEstimate`) | Meaning |
| --- | --- | --- | --- |
| `budget_bytes` | `budgetBytes` | `budgetBytes` | The memory the run may use |
| `dofs`, `solved_dofs` | `dofs`, `solvedDofs` | `dofs`, `solvedDofs` | The degrees of freedom of the model, and the equations the full path factorises |
| `full`, `condensed` | `full`, `condensed` | `full`, `condensed` | The estimate of each path (below) |
| `path` | `path` | `isCondensedPath` | The path a run with these arguments takes: `"full"` or `"condensed"` |
| `path_choice` | `pathChoice` | `pathChoice` | Why, when the solver chooses the path (`condensation="automatic"`) |
| `fits` | `fits` | `fits` | Whether the run fits: the verdict of the path it takes; `None` or `null` when that path has no estimate |
| `advice` | `advice` | `advice` | What to do, in a sentence |
| `diagnostics`, `seconds` | `diagnostics`, `seconds` | `diagnostics`, `seconds` | The warnings of the model, and the time the estimate took |

The estimate of a path:

| Python | JavaScript | C++ (`oos::api::PathEstimate`) | Meaning |
| --- | --- | --- | --- |
| `estimated` | `estimated` | `isEstimated` | `False` when the path has no estimate; `note` then says why |
| `memory_bytes` | `memoryBytes` | `memoryBytes` | The smallest memory budget the path is estimated to run in |
| `fits` | `fits` | `fits` | Whether it is within `budget_bytes` |
| `terms` | `terms` | `terms` | What the path holds at its peak, largest first: a name and its bytes |
| `note` | `note` | `note` | What the estimate leaves out; the memory strategy of the condensed path |

The advice is one of these sentences, with the figures of the run:

- `the run fits: the full path needs about 3.84 GB of the 8.59 GB it may use`;
- `the run does not fit: the full path needs about 3.84 GB, above the 2 GB it may use; the condensed path needs
  about 1.1 GB: run with a condensation ("recommended" or "automatic")`;
- `the run does not fit: the condensed path needs about 502 MB, above the 400 MB it may use, and the full path about
  330 MB; give the run at least 330 MB, or take the memory mode that needs less (the note of the condensed path)`;
- `the run does not fit: the model of the analysis alone needs more than the 1 MB it may use`.

## What the estimate is

**The smallest budget the run passes in, not what it uses with more.** A run given more memory than it needs uses
some of it to go faster: the full path keeps element matrices between its passes and factorises in the parallel
order, whose working storage is larger. Given no more than its estimate, it takes the order of one thread and
recomputes what it did not keep, with the same results. The largest memory a run reports
(`report["peak_budget_bytes"]`) is therefore above the estimate when the run had memory to spare:
1.1 to 1.7 times the smallest budget on the models of the benchmark below.

**The same on any number of threads.** The smallest budget is that of the factorisation in the order of one thread,
which a run on several threads falls back to when the memory is short.

**The full path** is the sum of what the run holds at its peak, each part sized as the run sizes it:

- the model of the analysis, measured on the model the estimate builds;
- the stiffness in node blocks and the scalar copy the factorisation reads; for normal modes the mass and the shifted
  matrix beside them, for buckling the differential stiffness;
- the factor, counted exactly by the symbolic analysis, and the fronts and update matrices of the factorisation;
- the basis of the Lanczos solver and the eigenvectors, for normal modes and buckling;
- the vectors of the load cases and the result tables;
- what the setup builds, a measured share per degree of freedom, and a margin of 5 % of the sum.

**The condensed path** of a static analysis is the memory plan a condensed run makes before it condenses anything,
and enforces: a run below it stops before any work ([memory of the condensed path](condensation.md#memory)). The
estimate is that plan in the memory mode of the arguments: `"speed"` keeps every recovery and needs the most;
`"auto"` and `"low_memory"` recover the units in sequence and keep fewer factors when the memory asks for it, and
their estimate is the least of these strategies. The note names the strategy the run takes in its budget and what a
lesser one needs. The condensed path is estimated on the units the arguments name, and on the units the plan
recommends when the arguments ask no condensation, so that an estimate of the full path also says what a
condensation would need; the model must have been read with its units (`condensation=True` or `"automatic"`).

## How close it is

The [memory estimate benchmark](benchmarks/memory-estimate/README.md) compares each estimate with the smallest
memory the same run was measured to pass in, found by bisection within 2 %
([results](benchmarks/memory-estimate/results.md)). On the full path, over 16 runs (linear statics, normal modes and
buckling; shells in both formulations and solids; 6 500 to a million degrees of freedom; one and six threads), the
estimate is 1.02 to 1.13 times the smallest budget: never below it, and at most 13 % above.

| Model | Analysis | Threads | DOF | Estimate (MB) | Smallest budget measured (MB) | Estimate / budget |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Square plate, ShellQuad4 | statics | 1 | 6,534 | 17 | 15 | 1.10 |
| Square plate, ShellQuad4 | statics | 1 | 99,846 | 330 | 304 | 1.08 |
| Square plate, ShellQuad4 | statics | 6 | 99,846 | 330 | 303 | 1.09 |
| Cylinder, ShellQuad4 | statics | 1 | 99,864 | 356 | 322 | 1.11 |
| Wing box, ShellQuad4 | statics | 1 | 100,560 | 367 | 338 | 1.08 |
| Block, SolidHexa | statics | 1 | 185,856 | 863 | 793 | 1.09 |
| Assembly of 36 panels, 36 load cases | statics | 6 | 104,544 | 564 | 553 | 1.02 |
| Square plate, ShellQuad4 | statics | 6 | 1,003,686 | 4,033 | 3,765 | 1.07 |
| Block, SolidHexa | statics | 6 | 639,360 | 4,352 | 4,003 | 1.09 |
| Square plate, ShellQuad4, mixed hybrid formulation | statics | 1 | 308,798 | 1,549 | 1,439 | 1.08 |
| Square plate, ShellQuad4 | modes | 1 | 99,846 | 566 | 504 | 1.12 |
| Block, SolidHexa | modes | 1 | 185,856 | 1,244 | 1,121 | 1.11 |
| Square plate, ShellQuad4 | modes | 6 | 402,486 | 2,444 | 2,199 | 1.11 |
| Square plate, ShellQuad4, mixed hybrid formulation | modes | 6 | 308,798 | 2,983 | 2,812 | 1.06 |
| Square plate, ShellQuad4 | buckling | 1 | 99,846 | 509 | 449 | 1.13 |
| Cylinder, ShellQuad4 | buckling | 6 | 402,192 | 2,330 | 2,060 | 1.13 |

With the factor of the Lanczos solver in scratch files (`"out_of_core"`), the estimate is looser, and still above:
1.1 to 1.6 times the smallest budget on four runs, the vectors that solver holds in memory being counted at their
most.

On the condensed path of statics the smallest budget measured is the estimate itself, within the 2 % of the search,
since a condensed run enforces its plan: seven runs in the three memory modes, on units cut by the solver and on the
components of an assembly.

## What it does not estimate

- **The condensed path of normal modes, of buckling and of a trim.** The memory of their reduced problem depends on
  the modes their units keep, known once they are solved. The full path of these analyses is estimated, and the path
  the run takes is named.
- **Multilevel substructuring** (`eigen_solver="substructuring"`), for the same reason. The Lanczos solver with its
  factor in scratch files (`"out_of_core"`) is estimated: its factor is on the disk, which the note says.
- **A request of every mode of a range.** The number of modes found is known after the solve; their vectors are not
  counted, and the note says so. A request of a number of modes is counted whole.
- **The aerodynamic matrices of a trim**, left out of the estimate of its full path.
- **The memory of the process.** The estimate counts what the solver reserves in its budget, as a run's report does;
  the process holds the model tables and the interpreter beside it.

A model or arguments a run refuses are refused by the estimate with the same message. A memory too small for the
model of the analysis itself is an answer, not an error: the estimate says that the run does not fit.

## How it is tested

The fast suite checks on a plate that a static run given the estimate of its full path passes and that a run given
half of it does not; that the estimate of a run that does not fit names the condensed path that does, with the
choice and the reason a run then gives; that a condensed run passes in its estimate and stops one byte below; that
the equations counted on a model of solids are those its run factorises; that a trim passes in the estimate of its
full path; and, for normal modes and buckling, that a run passes in the estimate of the Lanczos solver, in memory
and with its factor in scratch files
([condensation](../wasm/test/cases/condensation.mjs), [eigenvalue solvers](../wasm/test/cases/eigen-solvers.mjs)).
The Python package runs the same call in its smoke test, and the checks of the C++ bridge call `estimateRun` on a
plate cut into units: both paths pass in their estimate, and the condensed run is refused one byte below.
