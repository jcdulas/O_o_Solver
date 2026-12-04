# Large models

O_o_Solver solves its equations with linear algebra written in the project: no external solver library sits between a
model and its factor. This page says what it does with a large model, how it scales on one machine, which settings
matter, and where its limits are.

## The strategy for size

O_o_Solver solves a large model by parts on one machine, every core at work: the solver cuts the model into units
from the structure of its stiffness matrix, condenses them onto their boundaries side by side, solves a small
interface problem that joins them, and recovers the interiors where results are asked. No factor of the whole model
is made, a unit that has not changed is read from a cache, and the results of a static analysis are those of the full
model to round-off. This takes the place of distributing one factorisation over several machines with MPI:
[large models by condensation](condensation.md) explains the method, what it costs and how to ask for it.

The rest of this page is about the full path, which solves a model whose factor fits the memory faster, and each
unit of a condensed model: its solvers, its measured scaling, and what it does when one factor does not fit. The full
path is the path of an analysis by default; the condensed path is taken when the settings of an analysis ask for it
(`condensation`).

## What the solver does

- **Sparse direct solver.** The equations are factorised by a supernodal multifrontal LDLᵀ: without pivoting for
  statics (with a test of the pivot ratios that names the equations of a singular model), with Bunch-Kaufman pivoting
  inside each front for the shifted problems of eigenvalues, whose inertia it counts. Independent subtrees of the
  elimination tree run in parallel, and the threads share the large fronts near the top.
- **Fill-reducing ordering.** The grid points of a large mesh are ordered by geometric nested dissection (coordinate
  bisection, a separator of least weight across each cut, the leaves by constrained minimum degree), halves in
  parallel; a small mesh, or one without coordinates, by the approximate minimum degree (Amestoy, Davis and Duff,
  1996). The factor's size and operation count are known before the numerical work starts.
- **Assembly.** Element matrices are formed in parallel and summed by ownership of block columns: every term is added
  by one thread in element order, with the bits of a serial loop.
- **Dense kernels.** The fronts are factorised by packed, register-blocked kernels: AVX2 and FMA on the x86-64
  processors that have them (chosen at run time), portable reference kernels elsewhere, the 128-bit vector instructions
  in WebAssembly.
- **Load cases.** All load cases of a constraint set share one factorisation; their right-hand sides are solved
  together, and a deck with many cases is reduced to a compact basis of load vectors first.
- **Eigenvalues.** Normal modes and buckling factors come from a block shift-invert Lanczos solver with full
  reorthogonalisation; Sturm sequence counts at the shifts confirm that no eigenvalue of the requested range is missed.
  Its shifted matrices are scaled by the diagonal of the stiffness before they are factorised, so that the pivots do
  not depend on the units of the model. Two other solvers take less memory
  ([below](#modes-and-buckling-of-a-model-whose-factor-does-not-fit)).
- **Memory.** Every large array is reserved in a memory budget (by default the memory the machine has left): a run
  that would exceed it stops with a message instead of swapping, and the factorisation reserves its storage before it
  eliminates the first column. A factorisation reads its matrix in the node blocks the assembly left it in, front by
  front: no second copy of the stiffness is held while it is factorised, and the shifted matrix K − σM of an
  eigenvalue analysis is never formed. The products of a buckling solve read the same blocks. When the memory left
  is short for the parallel order of the factorisation, the solver takes a postorder of the elimination tree, whose
  working storage is several times smaller, and runs longer with the same results. The element kernels that the solids
  of `MixedHybridFormulation` keep between the passes of a run are counted in the budget: at most 3 GB and a quarter
  of the memory left, so a run with less memory builds more of them again, with the same results. `estimate` gives the
  memory a run needs before it runs, path by path, and says whether it fits ([will a run fit the
  memory?](memory-estimate.md)).

The algorithms and their sources are described in the [linear algebra guide](../src/linalg/README.md).

## Threads

An analysis run from Python or C++ uses every core of the machine unless `threads` asks for another count, and gives
the same results on any count. The default WebAssembly package runs on its calling thread; the shared-memory package
(`O_o_Solver-wasm-threads.zip` in each [release](https://github.com/jcdulas/O_o_Solver/releases)) runs on several
([threading guide](threading.md), which also says what runs on the threads and how far a run scales with them).

(kept-memory)=

## Memory kept between analyses

Asking the system for fresh memory is what a run does worst on several threads: a large block freed goes back to the
system, and a new one comes back as pages that the first write maps one by one (on the reference computer, blocks of
1 MB allocated, written and released run 2.6 times faster on six threads than on one, where a loop that only computes
runs 5.1 times faster). The solver therefore keeps the large blocks it releases (its factors, fronts, matrices and
result arrays, of 64 kB and more) and hands them to the next request of the same size: within an analysis, and from
one analysis to the next in the same process (a design loop, a session in Python, an application that runs a model
again).

The blocks kept do not raise the peak memory of the process: the blocks kept and the blocks in use together stay
within the most the blocks in use took so far, and a new block that would pass that peak with them has the oldest
kept blocks freed first. They take at most 1 GB, the last released first to stay, and never the memory an analysis
needs: they count as free in the memory an analysis gives itself, and are all released as soon as it comes near that
memory (a model that fills the machine runs as if nothing were kept). Measured on twelve threads:

| | Nothing kept | Kept within the peak (the default) | Kept beyond the peak |
|---|---|---|---|
| Statics of 969 624 degrees of freedom of `ShellQuad4`, a first analysis: time | 12.9 s | 12.6 s | 12.6 s |
| the peak memory of its process | 5.7 GiB | 5.7 GiB | 6.4 GiB |
| Statics of 4 608 shells of the mixed hybrid formulation, run again in the process | 1.27 s | 1.25 s | 1.19 s |

An application that runs analyses again and again and has the memory lets the kept blocks add to the blocks in use,
up to the limit: the blocks of the factorisation are then found mapped too (the last column: 6 % on the analysis run
again, its factorisation 13 % and its recovery 26 %, for up to 1 GB more memory). An application decides with these
calls:

| | Python | C++ |
|---|---|---|
| What is kept now, the limit, and whether beyond the peak | `oo_solver.kept_memory()` | `oos::api::keptMemory()` |
| Another limit (0: keep nothing) | `oo_solver.set_kept_memory_limit(bytes)` | `oos::api::setKeptMemoryLimit(bytes)` |
| Beyond the peak of the blocks in use, or within it | `oo_solver.set_kept_memory_beyond_peak(True)` | `oos::api::setKeptMemoryBeyondPeak(true)` |
| Give everything back to the system | `oo_solver.release_kept_memory()` | `oos::api::releaseKeptMemory()` |

Nothing is kept in WebAssembly, whose memory never goes back to the system.

## Measured scaling

The [scaling benchmark](benchmarks/scaling/README.md) generates the models it measures (a flat plate, a closed
cylinder and a wing box of `ShellQuad4`, and a block of `SolidHexa`, from 10⁴ to 2 × 10⁶ degrees of freedom) and runs
statics, the first ten normal modes and the first buckling factor on one thread and on every core, with the Python
packages installed from PyPI. Anyone can run it again on their own machine.

Measured with the sources that follow oo-solver 0.3.0 on a desktop computer: Intel Core i5-12400F (6 cores, 12
threads), 32 GB of memory of which 16 GB were free, Windows 11. Times are the wall time of the analysis on 12
threads, with the time on one thread in parentheses; the memory is the peak of the process. All [results](benchmarks/scaling/results.md), size by
size, are in the benchmark's folder with their [raw data](benchmarks/scaling/results.json).

About one million degrees of freedom:

| Model | DOF | Statics | Normal modes (10) | Buckling (first factor) |
| --- | ---: | --- | --- | --- |
| Plate | 1 000 008 | 4.4 s (13.8 s), 4.0 GB | 14 s (44 s), 5.6 GB | 16 s (48 s), 5.3 GB |
| Cylinder | 999 844 | 4.5 s (14.5 s), 4.0 GB | 20 s (59 s), 5.6 GB | 37 s (93 s), 5.3 GB |
| Wing box | 1 028 400 | 4.3 s (15.2 s), 4.8 GB | 21 s (62 s), 7.0 GB | 32 s (85 s), 6.8 GB |
| Block of hexahedra | 317 952 | 5.6 s (21.0 s), 5.2 GB | 16 s (49 s), 7.2 GB | 24 s (77 s), 7.2 GB |

About two million degrees of freedom:

| Model | DOF | Statics | Normal modes (10) | Buckling (first factor) |
| --- | ---: | --- | --- | --- |
| Plate | 2 006 238 | 9.9 s (32.7 s), 7.9 GB | 56 s (123 s), 9.3 GB | 36 s (114 s), 10.9 GB |
| Cylinder | 2 003 968 | 10.1 s (34.3 s), 7.8 GB | 52 s (117 s), 9.4 GB | 81 s (206 s), 10.8 GB |
| Wing box | 1 931 400 | 8.9 s (33.8 s), 9.1 GB | 64 s (142 s), 9.5 GB | 71 s (162 s), 9.8 GB |

- **Time and memory grow nearly in proportion to the size** for the shells: a static analysis takes 4 to 5 s and
  4 to 5 GB per million degrees of freedom on this machine, the first ten modes or the first buckling factor 14 to
  40 s.
- **Threads.** On 12 threads a static analysis of one to two million degrees of freedom runs 3.2 to 3.8 times faster
  than on one, an eigenvalue analysis of a million 2.5 to 3.2 times and one of two million 2.2 to 3.1 times; the
  block, whose fronts are larger, gains 3.1 to 3.8 times. The results are the same on any number of threads.
- **The models are right as well as fast.** Every run is checked against a closed-form value: the plate and the
  cylinder converge to their thin-shell references within a few hundredths of a percent (the cylinder's buckling
  factor approaches its reference from above, +0.26 % at two million degrees of freedom), the wing box and the block
  settle within one percent of their beam models.
- **The memory that is free decides how a factorisation runs.** A factorisation runs its subtrees side by side when
  their working storage fits the memory left, and one after the other when it does not, which holds less and takes
  longer. The plate of two million degrees of freedom in buckling sits at that limit on this machine: with the
  15.2 GB that were free its shifted factorisations ran side by side (36 s, 10.9 GB in the table); measured again
  with 15.0 GB free they ran one after the other (56 s, 8.8 GB). The same run can so give two times and two peaks,
  with the same results.
- **Memory is the limit.** A three-dimensional mesh fills its factor far more than a shell mesh: the block of a million
  degrees of freedom has a factor of 14.2 GB, which with its matrices is more than the 16 GB that were free. The
  solver stopped those runs with a message naming what they needed; the [condensed path](condensation.md) factorises
  such a model part by part.

## Modes and buckling of a model whose factor does not fit

The Lanczos solver holds the factor of the shifted stiffness in memory. Two other solvers do without it, chosen by the
`eigenSolver` setting (`eigen_solver` in Python):

- **`substructuring`**: multilevel substructuring on the elimination tree of the model (Bennighof and Lehoucq, *An
  automated multilevel substructuring method for eigenspace computation in linear elastodynamics*, SIAM J. Sci.
  Comput. 25, 2004). The subtrees of the tree are reduced to their lowest modes, then the reduced problem is solved.
  It factorises no matrix of the whole model. Its roots are approximate: the lowest ones best, all within a few
  thousandths of the Lanczos roots at its default cut-off (`cutoffFactor` raises it).
- **`outOfCore`**: the Lanczos solver with its factor in scratch files. The same roots as in memory, the memory of the
  factor traded for disk space and for the time of its reads. The scratch files go to `scratchFolder` (`scratch_dir`
  in Python), by default the folder named by the `OOS_SCRATCH` environment variable, else a folder of the system's
  temporary one.

Both take the matrices from the elements, front by front: no matrix of the whole model is assembled. The outputs that
need one (the constraint forces, the modal effective mass, the grid point weight) are not produced, which the run says
in an information diagnostic. Both are refused with a condensation.

The first ten modes of the plate above, on 12 threads of the same machine (the sources that follow version 0.4.0,
measured on 2026-12-04; the difference is the largest relative difference of the ten eigenvalues from the Lanczos
solver in memory; a frequency differs by half of it):

| Solver | 1 000 008 DOF | 2 006 238 DOF | Difference |
| --- | --- | --- | --- |
| `lanczos` | 16 s, 5.6 GB | 57 s, 9.3 GB | reference |
| `substructuring` | 36 s, 2.9 GB | 81 s, 6.0 GB | 1.5 × 10⁻³, 2.6 × 10⁻³ |
| `outOfCore` | 72 s, 2.8 GB | 337 s, 5.2 GB | 4 × 10⁻⁹, 2 × 10⁻⁹ |

About half the memory for both at a million degrees of freedom, and 0.56 to 0.65 of it at two million, where the
Lanczos solver in memory already runs its factorisations in the order that holds less. In a buckling analysis the
static preload keeps its own factor in memory, which bounds the gain: 3.8 to 4.4 GB for 5.3 GB on the plate of a
million degrees of freedom, where the first factor takes 16 s (`lanczos`), 44 s (`substructuring`, 3 × 10⁻⁶ from it)
and 118 s (`outOfCore`).

## Settings that matter for size

| Setting | Python | JavaScript | C++ (`oos::api::AnalysisSettings`) |
| --- | --- | --- | --- |
| Threads | `run(..., threads=None)` | `run(model, analysis, { threads })` | `threads` (`AUTOMATIC_THREADS`) |
| Memory bound | `memory_bytes` | `memoryBytes` | `memoryBytes` |
| [Whether a run fits its memory](memory-estimate.md), before it runs | `model.estimate(...)` | `solver.estimate(model, analysis, settings)` | `estimateRun` |
| Eigenvalue solver of modes and buckling | `eigen_solver`, `scratch_dir`, `cutoff_factor` | `eigenSolver` | `eigenSolver` |
| [Condensed units](condensation.md) (Craig-Bampton for modes and buckling), or the path left to the solver (`"automatic"`) | `condensation`, `memory_mode`, `cache` | `condensation` | `condensation` |
| The units of the model: its components, or cut by the solver | `model_from_reader(deck, condensation="automatic")` | `modelFromReader(oor, deck, { condensation: "automatic" })` | `automaticUnitsOf(deck, model)` |
| Only some subcases | `subcases` | `subcases` | `subcases` |

The condensed path reduces the units of the model to their boundaries
and can keep them in a condensation cache, so that the units a run finds there unchanged are not condensed again
([large models by condensation](condensation.md)).

## Choosing a formulation for size

`ClassicFormulation`, the default, is the one to use for size: its shells carry six unknowns per grid point. The
`MixedHybridFormulation` resolves each element far more closely (88 unknowns for a quadrilateral at its default degree
4) and costs much more per element; it reaches a given accuracy with many fewer elements, which is where it pays.
`Parameter;MixedHybridDegree;Auto` lowers the degree of the regular elements. Compare the two at the same accuracy,
not on the same mesh ([comparing with another solver](comparing-solvers.md)).

Measured natively on twelve threads on the roof of Scordelis and Lo under its weight (a static analysis, the time of
the run and the sag of the free edge against the converged value):

| Shells | Mesh | Time | Error of the sag |
|---|---|---|---|
| `ClassicFormulation` quadrilaterals | 8 × 8 | 5 ms | 1.6 % |
| | 16 × 16 | 14 ms | 0.5 % |
| | 32 × 32 | 37 ms | 0.18 % |
| | 128 × 128 | 396 ms | 0.04 % |
| `MixedHybridFormulation` triangles, degree 2 | 4 × 4 | 7 ms | 1.6 % |
| | 8 × 8 | 15 ms | 0.1 % |
| degree 3 | 4 × 4 | 11 ms | 0.003 % |
| degree 4 (the default) | 4 × 4 | 15 ms | under 0.001 % |
| degree `Auto` | 4 × 4 | 13 ms | 0.005 % |
| | 8 × 8 | 30 ms | under 0.001 % |

An element of the mixed formulation costs 0.1 ms at degree 2, 0.2 ms at degree 3 and 0.3 ms at degree 4 on a mesh of
512 triangles, against 0.06 ms for a classic quadrilateral on a mesh of that size and 0.02 ms on a large one (2 to 5
times, and 4 to 13 times), and a mesh of 4 × 4 cells does what 128 × 128 classic ones do not reach. `Parameter;MixedHybridDegree;3` is the cheapest
way to an accuracy of 1e-4 on such a shell. The degree `Auto` starts at degree 3 and puts at degree 4 the cells whose
shape asks for it (the thin curved cells along the outline, the cells with transverse shear along the sides that
hold no rotation, the strongly distorted ones, those whose curvature exceeds their thickness), in one solve; `Parameter;MixedHybridDegreeAdaptation;Yes` adds a second solve that
enriches the cells the first one loads most.

## Reading the report of a run

Every result carries a `report`: the threads, the dense kernel family (`avx2`, `reference`, `wasm128`), the degrees of
freedom of the model and of the largest system factorised, the number of factorisations, the wall time of the run and
of each stage (statics: setup, assembly, loadBasis, factorisation, solve, recovery; modes: setup, assembly,
eigenvalues, recovery), the eigenvalue solver that ran, and the largest memory the run's budget held. The budget
counts the matrices, factors and tables the solver reserves; the process holds a little more.

## Limits

- One machine, shared memory, by design: the solver does not distribute a model over several machines. The memory of
  the machine bounds the factor of one part and of the interface on the [condensed path](condensation.md), and the
  factor of the model on the full path.
- WebAssembly: the module's memory is limited to 16 GB, and browsers often allow less.
- A static analysis and the preload of a buckling analysis hold their factor in memory (of the whole model on the
  full path, of each part and of the interface on the condensed path); the design sensitivities of modes and buckling
  use the Lanczos solver in memory.
