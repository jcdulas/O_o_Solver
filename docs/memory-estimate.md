# Will a run fit the memory?

A run reserves every large array in a memory budget, by default the memory the machine has left, and stops with a
message when the budget is short ([large models](large-models.md)). `estimate` gives that answer before the run. It
takes the arguments of a run, builds the model of the analysis and analyses its factorisations symbolically, and
assembles and factorises nothing. It gives the smallest memory each path of the analysis needs, whether the run fits
the memory it may use, and what to do when it does not.

It costs the first stage of a run: 1.2 s where the run takes 5.5 s for the statics of a plate of a million degrees of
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
| `lower_bound` | `lowerBound` | `isLowerBound` | `True` when the path has no estimate of its whole and `memory_bytes` is what it needs at least |
| `memory_bytes` | `memoryBytes` | `memoryBytes` | The smallest memory budget the path is estimated to run in; with `lower_bound`, what it needs at least |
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
1.1 to 1.8 times the smallest budget on the models of the benchmark below.

**The same on any number of threads.** The smallest budget is that of the factorisation in the order of one thread,
which a run on several threads falls back to when the memory is short.

**The full path** is the sum of what the run holds at its peak, each part sized as the run sizes it:

- the model of the analysis, measured on the model the estimate builds;
- the stiffness in node blocks, which the factorisation reads as they are (with dependent degrees of freedom, those of
  rigid elements or of multipoint constraints, one matrix still: the reduced stiffness is written over the assembled
  one, and the blocks the elimination changes are kept beside it for the forces of constraint, a small share of the
  matrix when the relations are those of rigid elements; the estimate bounds them from the relations); for normal
  modes the blocks of the mass too, with its diagonal for its products or, of a mass that is not diagonal, its terms
  that are not zero when they are few (at most a third of a scalar copy; the products of any other mass read its
  blocks); for buckling the blocks of the differential stiffness, which the products of the solve read as they read
  those of the stiffness. No scalar copy of a whole matrix is made, and no shifted matrix is formed;
- the factor, counted exactly by the symbolic analysis, and the fronts and update matrices of the factorisation;
- the basis of the Lanczos solver and the eigenvectors, for normal modes and buckling. The basis is held during a
  Lanczos run only, and the fronts of a factorisation during the factorisation only: the estimate takes the larger;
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

**The condensed path of a trim**, when the arguments take it, is estimated the same way: a condensed trim makes the
memory plan of a static run on its subcases and enforces it. The aerodynamic matrices are left out, as on the full
path.

**The condensed path of normal modes and of buckling**, when the arguments take it, is the memory plan of the
condensation of its units with their mass, then an estimate of what follows it: the fixed-interface modes of each
unit, the reduced eigenvalue problem on the interface, the recovery of the shapes. What follows depends on the modes
each unit keeps:

- with a count of modes per unit (`mode_count`, `modeCount`), every size is known and the path is estimated
  (`estimated` is `True`). The estimate is the smallest budget, with no interior factor of a unit kept but the one
  in use; a run given more memory keeps them and is faster;
- with the cut-off frequency (the default), the number of modes each unit keeps is known once they are solved. The
  estimate then gives what the run needs at least (`lower_bound`): the memory plan of its condensation, which the run
  enforces before any work. A budget below it does not hold the run, and the estimate says so (`fits` is `False`);
  with a budget above it `fits` is `None`, and the note gives the estimate of the whole run before the modes of its
  units.

For buckling, the condensed static solve of its preload has its own memory plan, and the estimate is the larger of
the two.

## How close it is

The [memory estimate benchmark](benchmarks/memory-estimate/README.md) compares each estimate with the smallest
memory the same run was measured to pass in, found by bisection within 2 %
([results](benchmarks/memory-estimate/results.md)). On the full path, over 20 runs (linear statics, normal modes and
buckling; shells in both formulations, solids, and a plate with rigid elements, whose degrees of freedom depend on
others; 6 500 to a million degrees of freedom; one and six threads), the estimate is 1.05 to 1.17 times the smallest
budget: never below it, and at most 17 % above.

| Model | Analysis | Threads | DOF | Estimate (MB) | Smallest budget measured (MB) | Estimate / budget |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Square plate, ShellQuad4 | statics | 1 | 6,534 | 15 | 14 | 1.10 |
| Square plate, ShellQuad4 | statics | 1 | 99,846 | 295 | 273 | 1.08 |
| Square plate, ShellQuad4 | statics | 6 | 99,846 | 295 | 273 | 1.08 |
| Cylinder, ShellQuad4 | statics | 1 | 99,864 | 322 | 290 | 1.11 |
| Wing box, ShellQuad4 | statics | 1 | 100,560 | 331 | 305 | 1.09 |
| Block, SolidHexa | statics | 1 | 185,856 | 822 | 760 | 1.08 |
| Assembly of 36 panels, 36 load cases | statics | 6 | 104,544 | 588 | 553 | 1.06 |
| Square plate, ShellQuad4 | statics | 6 | 1,003,686 | 3,684 | 3,497 | 1.05 |
| Block, SolidHexa | statics | 6 | 639,360 | 4,208 | 3,915 | 1.07 |
| Square plate, ShellQuad4, mixed hybrid formulation | statics | 1 | 308,798 | 1,220 | 1,127 | 1.08 |
| Square plate, ShellQuad4 | modes | 1 | 99,846 | 390 | 334 | 1.17 |
| Block, SolidHexa | modes | 1 | 185,856 | 992 | 921 | 1.08 |
| Square plate, ShellQuad4 | modes | 6 | 402,486 | 1,727 | 1,563 | 1.10 |
| Square plate, ShellQuad4, mixed hybrid formulation | modes | 6 | 308,798 | 1,770 | 1,642 | 1.08 |
| Square plate, ShellQuad4 | buckling | 1 | 99,846 | 352 | 318 | 1.11 |
| Cylinder, ShellQuad4 | buckling | 6 | 402,192 | 1,614 | 1,484 | 1.09 |
| Square plate with rigid elements, ShellQuad4 | statics | 1 | 100,062 | 290 | 272 | 1.07 |
| Square plate with rigid elements, ShellQuad4 | statics | 6 | 403,350 | 1,347 | 1,285 | 1.05 |
| Square plate with rigid elements, ShellQuad4 | modes | 1 | 100,062 | 386 | 331 | 1.17 |
| Square plate with rigid elements, ShellQuad4 | buckling | 1 | 100,062 | 348 | 312 | 1.11 |

With the factor of the Lanczos solver in scratch files (`"out_of_core"`), the estimate is looser, and still above:
1.1 to 1.4 times the smallest budget on four runs, the vectors that solver holds in memory being counted at their
most.

On the condensed path of statics the smallest budget measured is the estimate itself, within the 2 % of the search,
since a condensed run enforces its plan: seven runs in the three memory modes, on units cut by the solver and on the
components of an assembly.

On the condensed path of normal modes and of buckling with 20 modes a unit, units cut by the solver and six threads,
the estimate is 1.1 to 1.4 times the smallest budget on ten runs, of shells in both formulations and of solids of
two shapes (the block of tetrahedra is the block of the benchmark with each hexahedron cut into six):

| Model | Analysis | DOF | Estimate (MB) | Smallest budget measured (MB) | Estimate / budget |
| --- | --- | ---: | ---: | ---: | ---: |
| Square plate, ShellQuad4 | modes | 99,846 | 386 | 313 | 1.23 |
| Square plate, ShellQuad4 | modes | 402,486 | 1,526 | 1,243 | 1.23 |
| Cylinder, ShellQuad4 | modes | 99,864 | 440 | 371 | 1.19 |
| Wing box, ShellQuad4 | modes | 100,560 | 407 | 337 | 1.21 |
| Square plate, ShellQuad4, mixed hybrid formulation | modes | 147,446 | 713 | 587 | 1.21 |
| Block, SolidHexa | modes | 185,856 | 1,417 | 1,250 | 1.13 |
| Block, SolidTetra | modes | 185,856 | 1,355 | 1,227 | 1.10 |
| Square plate, ShellQuad4 | buckling | 99,846 | 450 | 322 | 1.40 |
| Cylinder, ShellQuad4 | buckling | 99,864 | 508 | 470 | 1.08 |
| Block, SolidHexa | buckling | 185,856 | 1,434 | 1,253 | 1.14 |

With the cut-off, what the run needs at least was 0.82 of the smallest budget on the plate of 100 000 degrees of
freedom (258 MB for normal modes that pass in 314 MB) and 0.67 on the block of solids, whose units keep many more
modes (907 MB for 1,359 MB): it says that a run does not fit; it does not say that it does.

## What it does not estimate

- **The condensed path of normal modes and of buckling with the cut-off frequency.** The memory of their reduced
  problem depends on the modes their units keep, known once they are solved: the estimate gives what the run needs
  at least, not what it needs. With a count of modes per unit it is estimated, and the full path of these analyses
  always is.
- **Multilevel substructuring** (`eigen_solver="substructuring"`), for the same reason. The Lanczos solver with its
  factor in scratch files (`"out_of_core"`) is estimated: its factor is on the disk, which the note says.
- **A request of every mode of a range.** The number of modes found is known after the solve; their vectors are not
  counted, and the note says so. A request of a number of modes is counted whole.
- **The aerodynamic matrices of a trim**, left out of the estimate of both its paths.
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
