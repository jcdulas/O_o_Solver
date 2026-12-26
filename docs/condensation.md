# Large models by condensation

O_o_Solver solves a large model by parts, on one machine: the solver cuts the model into units from the structure of
its stiffness matrix, condenses them onto their boundaries several at a time on the threads of the machine, solves a
small interface problem that joins them, and recovers the interior of a unit only where results are asked. This is
its strategy for size, in place of distributing one factorisation of the whole model over several machines with MPI.
This page explains the method, what it costs in time and memory, and how to ask for it from JavaScript, Python and
C++.

The full path, one factorisation of the whole model, is the path of every analysis by default. The condensed path is
taken only by an analysis whose settings ask for it (`condensation`), on a model read with its units.

## The strategy

The cost of a direct solver does not come from the number of unknowns of a model but from the size of the factor of
its stiffness, which grows faster than the model. Two ways lead to a larger model:

- **Distributing one factorisation** over the nodes of a cluster, by message passing (MPI). The model stays whole;
  the factor is spread over the memory of many machines.
- **Dividing the model** so that no factor of the whole model is ever made. Each part is reduced to the unknowns of
  its boundary, exactly; the parts meet in an interface problem that holds those boundaries only; the interiors are
  found again afterwards, part by part.

O_o_Solver takes the second way. The parts are independent of one another once their boundaries are named, so they
are condensed side by side on the threads of one machine, and the memory in use at a time is that of the parts being
condensed, not that of the model. The method is exact in statics: the results are those of the full model to
round-off, not an approximation that a tolerance controls.

| | One factorisation distributed (MPI) | Condensation by parts (O_o_Solver) |
| --- | --- | --- |
| Machines | A cluster | One machine, every core |
| Who divides the model | A partitioner, between processes | The solver, from the elimination tree of the stiffness matrix |
| Largest factor in memory | That of the whole model, spread over the nodes | That of one part, or of a few parts side by side, and that of the interface |
| Parallel work | The fronts of one factorisation | The parts, each a factorisation of its own, then the interface and the recoveries |
| A change of one part | The whole factorisation again | That part condensed again; the others are read from the cache |
| Results of a static analysis | Those of the full model | Those of the full model, to round-off |

## The units: cut by the solver, or the components of the model

A unit of condensation is a set of elements reduced to its boundary. A model gets its units in one of two ways.

**Automatic units.** The solver analyses the structure of the stiffness matrix:

1. it builds the graph of the matrix, a node per grid point and an edge wherever two points are coupled: by an
   element, a rigid or interpolation element, a multipoint constraint or a fastener;
2. it orders the graph by nested dissection, which cuts the model by separators, the halves again, and so on, and
   makes the elimination tree of that order: the tree a factorisation of the whole model would follow;
3. it sizes every subtree: its interior factor and the working storage of its factorisation;
4. the units are the largest subtrees whose size fits a bound (`maxUnitBytes`), small neighbours merged while they
   fit; the top of the tree, above the units, is the interface problem.

The interface is then what a factorisation of the whole model would eliminate last: the automatic units follow the
full factorisation and stop it from being held in memory at once. A fastener or a rigid element whose points fall in
one unit is inside that unit. A model in one piece (a fuselage skin with its frames, a
solid block) is cut as readily as an assembly, and a model whose whole factor fits the bound is one unit, solved on
the full path.

Without a bound from the caller the solver sizes the units by the memory and by the threads:

- a unit takes at most a quarter of the memory of the run divided between the threads, and at least 16 MB;
- on several threads the bound is lowered to the largest one that gives two units a thread, and stays at least
  16 MB: the units of a wave are condensed side by side, one a thread, where units fewer than the threads are
  condensed one after the other, which is slower. A model too small to give two units a thread at 16 MB keeps the
  bound of the memory;
- on one thread the bound is that of the memory alone: a model whose factor fits it is one unit, on the full path.

The units of a model therefore follow the threads the model was read with (`threads`), and a bound from the caller
(`maxUnitBytes`) is taken as it is.

The solver decides which elements make each unit. The model library then says what each unit holds beside them (the
connections whose points are all in it), its boundary and its revision stamp, so that both libraries agree and a
[condensation cache](#reanalysis-the-condensation-cache) recognises a unit that has not changed.

**Components.** The units are the components of the model: the sets of elements joined through shared grid points, with
the rigid elements, interpolation elements, multipoint constraints, fasteners, springs and glued contacts between them
as connections. The elements of the [interface layer](comparing-solvers.md#the-interface-layer) that glues two
components, the default in `MixedHybridFormulation`, belong to one of the two, whose boundary takes the points of the
other under the layer. This suits an assembly whose parts are the natural units (a part that changes alone, a part whose
results are asked alone). A model of one component and no connection has one unit, and takes the full path.

Whatever the units, an analysis says which of them it condenses: all, those the plan recommends, or a list. The
model lists what each unit is made of, its elements and the grid points of its boundary, for a program that shows
the units or names some of them (`condensationUnitTable`, [below](#asking-for-it)).

## The method, step by step

1. **Plan.** Before any numerical work the solver analyses each unit symbolically with its boundary ordered last: its
   interior and boundary unknowns, the size of its interior factor and of its condensed stiffness, its operations and
   its memory peak, and the same for the interface problem. `"recommended"` keeps full the units whose condensed
   stiffness would hold more values than their interior factor. The memory plan of the run is made from these
   figures, and a run that cannot fit its memory budget is refused with a message before a unit is condensed.
2. **Boundaries kept small.** A rigid or interpolation element, or the side of a fastener, that ties a unit to the
   rest of the model is absorbed into its unit by a change of basis: the boundary then holds the reference point of
   the tie in place of all the grid points under it.
3. **Condensation of a unit.** The equations of the unit are factorised partially, its interior eliminated:
   K* = K_aa − K_ao K_oo⁻¹ K_oa on its boundary unknowns a, its interior unknowns o eliminated. Its loads are reduced
   on a basis of load patterns shared by all the load cases, so that the work does not grow with the number of cases.
   What is kept of a unit is light: K*, its reduced load patterns, its rigid-body mass properties.
4. **Scheduling.** The units are condensed in waves, by decreasing work: a large unit alone on every thread, the
   others side by side on one thread each, as many as the memory left admits. After a wave, the interior factor of a
   unit is kept for its recovery when the memory allows it, released otherwise and made again when needed.
5. **Interface problem.** The condensed stiffness of every unit, the elements of the units kept full and the
   connections are assembled into one system on the boundaries, and factorised. Its equations are ordered by the
   order that costs its factorisation the fewest operations among three the solver analyses symbolically: the
   boundary of each unit kept together, or the boundary points one by one, by nested dissection or by minimum
   degree. One by one the points of the deepest cuts of the model go first, as a factorisation of the whole model
   would take them: about half the operations on the interfaces measured. When its factor does not fit, each of
   its solves factorises it again, region by region, without keeping it.
6. **Recovery.** The interior of a unit is recovered from its boundary displacements,
   u_o = K_oo⁻¹ (f_o − K_oa u_a), only for the units an output request reaches. The equilibrium checks, the
   constraint forces and the grid point forces at the boundaries need no recovery.

All load cases of a constraint set share the condensation; the units are condensed once for every subcase.

## Normal modes, buckling and trim

- **Static aeroelastic trim** condenses its units statically, as statics does, with the results of the full path to
  round-off. The grid points of its splines stay on the boundaries of their units; its applied loads, thermal loads,
  enforced displacements and the force vectors of its variables are solved as the loads of a static subcase, on the
  interior points of the units too ([the condensed path of a trim](static-aeroelasticity.md#the-condensed-path)).
- **Normal modes and buckling** reduce each unit by the method of Craig and Bampton (*Coupling of substructures for
  dynamic analyses*, AIAA Journal 6, 1968): a unit keeps its boundary unknowns and its lowest fixed-interface modes,
  u_o = Ψ u_a + Φ q. The reduced eigenvalue problem is solved on the interface. Its roots approach those of the full
  model as more modes are kept; by default a unit keeps its modes below 20 times the highest frequency asked for, and
  `modeCount` asks for a number. In a buckling analysis the preload is condensed statically and the differential
  stiffness of each unit is projected on its basis.

## Memory

- Every large array is reserved in the memory budget of the run; the condensed path makes its memory plan first and
  says what the run needs before it starts. `estimate` gives that plan without running, beside the memory of the full
  path, and says which path fits ([will a run fit the memory?](memory-estimate.md)).
- `memoryMode` chooses what the run keeps: `"speed"` recovers every unit at once and keeps the interior factors
  that fit, `"low_memory"` recovers the units in sequence and builds the equations of a unit again at its recovery,
  `"auto"` takes the first that fits. Every mode gives the same results to the bit.
- A run reports the largest memory its budget held, the units condensed and kept full, and the size of the interface
  problem.

## Reanalysis: the condensation cache

A unit that has not changed is not condensed twice. With a condensation cache, each unit is looked up by a key made
of what its condensation reads (its elements, properties and materials, its boundary, its constraints, its load
patterns, the version of the solver): a unit found there takes its condensed stiffness and patterns from the cache
and is not condensed (its interior is factorised only when its results are recovered); a unit that changed is
condensed and stored. The results are the same bits either way. In a design loop that changes one panel, the run
condenses the units that hold that panel and solves the interface again.

A cache lives in memory, for the analyses of one process, or in a **folder**: its entries are then files too, one
per unit, and they outlive the process. A later run of the program, or another process working on the same model,
opens a cache on the same folder and reads from it the units that did not change. What is stored is light (the
condensed stiffness and the load patterns of a unit, never an interior factor). The folder has limits, which a
store enforces by removing the least recently used entries: the most its entries take (by default a fifth of the
free space of the disk), the most of it the Craig-Bampton modes take (half), and the age after which an entry that
was not used is removed (30 days). Several processes may share a folder: a store takes a lock on it. A cache says
what it holds (`info`), removes entries by kind, age or model (`clear`) and checks that its files read back
(`verify`).

## What it costs, and where it pays

Dividing a model is not free: each unit carries a dense condensed stiffness on its boundary, and recovering the
interior of a unit costs a second pass over it. The [condensation benchmark](benchmarks/condensation/README.md)
measures both paths on an assembly of 36 panels of `ShellQuad4` joined by fasteners, with 36 load cases (one force
per panel), and its [results](benchmarks/condensation/results.md) are published with their raw data. Measured on one
machine (Intel Core i5-12400F, 6 cores and 12 threads, 32 GB of memory, Windows 11, 12 threads, the sources that
follow version 0.3.0), at 969 624 degrees of freedom:

| Displacements asked | Path | Units | Time | Peak memory |
| --- | --- | ---: | ---: | ---: |
| On one panel | Full path | – | 11.8 s | 5.6 GiB |
| | Condensed, units cut by the solver | 28 | 11.4 s | 3.8 GiB |
| | Condensed, the panels as units | 36 | 12.2 s | 3.8 GiB |
| On every grid point | Full path | – | 12.1 s | 5.8 GiB |
| | Condensed, units cut by the solver | 28 | 16.5 s | 6.2 GiB |
| | Condensed, the panels as units | 36 | 17.2 s | 6.4 GiB |

At 363 096 degrees of freedom with the displacements of one panel, the units cut by the solver take 0.76 times the
time of the full path and 0.64 times its memory; at 95 256, the panels as units take 0.42 times its time. A plate of
160 000 `ShellQuad4` in one component (964 806 degrees of freedom, one load case, the displacements of every grid
point) takes 4.3 s and 4.0 GiB on the full path, 6.9 s and 5.1 GiB cut into 28 units (which takes 1.9 s more, when
the model is read), 9.8 s and 2.2 GiB with those units recovered in sequence (`"low_memory"`).

In the mixed hybrid formulation, whose elements cost more to build, a stiffened cylindrical panel (a skin, 7 frames and
14 stringers glued to it by `PointTie`, 2 532 quadrilaterals of degree 4, 230 602 unknowns, its weight, the
displacements of every grid point) takes 1.7 s on the full path and 2.3 s cut by the solver into its 27 units (measured
natively on the same machine, 12 threads, the sources that follow version 0.2.10); on six threads 2.0 s and 2.6 s in 13
units; on one thread 6.6 s on the full path, 7.9 s in 23 units of 40 MB, and 7.3 s with the units left to the solver,
which makes one unit there and takes the full path. The displacements of the two paths differ by 2e-8 of the largest
one.

What the measurements say:

- **Results asked on a part of the model**: only the units an output request reaches are recovered. The condensed
  path then takes about the time of the full path (0.4 to 1.0 times on the assembly) and a third less memory at a
  million degrees of freedom.
- **Results asked everywhere**: every unit is recovered, and the full path is 1.2 to 1.6 times faster when its factor
  fits the memory. The condensed path then takes less memory only in `"low_memory"`.
- **The factor of the whole model does not fit the memory**: the full path stops with a message; the units are
  bounded by `maxUnitBytes`, and the condensed path runs.
- **Reanalysis after a change**: the units that did not change come from the cache (35 of 36 panels after the
  thickness of one changed); the condensation is a small part of these runs, so the time gained is small (12.7 s to
  11.4 s at a million degrees of freedom with the displacements of one panel, 17.6 s to 17.5 s with those of every
  grid point).

The published [scaling tables](benchmarks/scaling/results.md) measure the full path.

## Letting the solver choose

`condensation: "automatic"` in the settings of a run leaves the choice of the path to the solver. It plans the
condensation of every unit, whose symbolic analyses count the operations and the memory of every factorisation before
any matrix exists, and takes:

- the **condensed path** when the estimated memory of the full path does not fit the memory budget of the run
  (the estimate of the full path that [`estimate`](memory-estimate.md) gives: the model, the matrices, the
  factorisation, the vectors and the result tables);
- the **full path** when it fits and is estimated faster by more than 1.5 times: the estimate of the condensed path
  adds, for each unit an output request reaches, the cost of recovering it;
- within that margin, the full path for a model of at most 100 000 degrees of freedom, the condensed path above;
- for normal modes and for a trim, the same rule on the size of the model and of its factor alone; for buckling, the
  condensed path only when the full factor does not fit.

The result says which path was taken and why, in a sentence (`condensation.path`, `condensation.pathChoice`). On the
benchmark above the solver takes the condensed path when the displacements of one panel are asked, and the full path
when they are asked everywhere. With the model's units cut by the solver and the path chosen by the solver, a caller
needs no knowledge of the model:

```python
model = model_from_reader(deck, condensation="automatic")
run = model.run("statics", condensation="automatic")
print(run["condensation"]["path"], "-", run["condensation"]["path_choice"])
```

## A design on the condensed path

The analyses of an optimisation take the condensed path too. A design point changes a few properties, and the units
that hold none of them are the same at every point: with a cache they are condensed once, at the first point, and
read from the cache afterwards; each point then assembles and solves the interface problem and recovers the units
its responses and its gradients read. The gradients are computed on the same reduced system.

The units of a design are those of the model, its components or the units the solver cuts. Which of them are
condensed follows the setting of a run, with one addition for the units a design variable drives (those that hold
an element of a designed property or material, or a grid point a shape variable moves):

- `"automatic"` (the solver chooses the path, by the size of the model and of its factor) and `"recommended"` keep
  the driven units full: a design point then changes no condensed unit;
- `"all"` or a list condense what they say: a driven unit given to the condensed path is condensed again at each
  design point. Condensed on its first fixed-interface modes (normal modes, or buckling with a `mode_count`), its
  modes are taken as fixed by the gradients, which are then not the rates of the eigenvalues of the reduced model: up
  to 14 % on a shape variable of a plate with 6 modes a unit, 3e-4 with 30. A point says so
  (`driven-unit-truncated`); a static condensation of the driven units, or keeping them full, has exact gradients.

Measured on three plates of 4 × 4 `ShellQuad4` joined by springs, the thickness of the middle one designed: the
static displacements and their gradients are those of the full path to round-off (a relative difference of 2e-11),
and so are a buckling factor and its gradient. Normal modes reduce the condensed units by Craig-Bampton, so the
roots and their derivatives are close, not equal: with the driven unit kept full the first two frequencies differ
by at most 5e-6 and their derivatives by 7e-6; with the driven unit condensed too, by 1e-5 and 2e-4. A trim keeps
the grid points of its splines on the boundaries of their units, and a driven unit given to the condensed path
sends its trim to the full path.

```python
cache = oo_solver.condensation_cache(folder="condensation-cache")
problem = oo_solver.prepare_optimization(deck, condensation="recommended", units="automatic", cache=cache)
print(problem.condensation["condensed_units"], problem.condensation["full_units"])
point = problem.evaluate(problem.initial_values)   # condenses the units the design does not drive
point = problem.evaluate(next_values)              # reads them from the cache
```

`problem.condensation` (JavaScript: `problem.info.condensation`; C++: `OptimizationProblem::condensation()`) says
what the plan decided: the units condensed and kept full, the size of the interface, the path and, when the solver
chose it, why.

## Asking for it

The model says what its units are; a run says which of them it condenses.

**JavaScript / WebAssembly**

```javascript
// The units of the model: "automatic" (the solver cuts it), or true for the components of the reader.
const model = solver.modelFromReader(oor, deck, { condensation: "automatic" });
console.log(model.condensationUnits()); // { unitCount, dofs, interfaceDofs, maxUnitBytes, largestUnitBytes }
const table = model.condensationUnitTable(); // { unitIds, elementCounts, elementUnits, elementIds, ... }
const cache = solver.condensationCache();    // or { folder: "/cache" }: its entries are files too
const run = solver.run(model, "statics", {
  condensation: { units: "recommended", memoryMode: "auto", cache },
});
console.log(run.condensation.condensedUnits, run.condensation.interfaceDofs);
```

`modelFromReader` takes `condensation: true`, `"components"`, `"automatic"` or
`{ units: "automatic", maxUnitBytes, memoryBytes, threads }`. `run` takes `condensation: "automatic"` (the solver
chooses the path), `"all"`, `"recommended"`, a list of unit IDs, or an object with `units`, `fullUnits`,
`retainedNodes`, `modeCount`, `memoryMode`, `cache` and `cacheModelTag`. `"modes"`, `"buckling"` and `"aeroelastic"`
take the same setting, and so do the settings of a design problem (`createOptimization`, `optimizationFromReader`).
The `condensation` entry of a result gives the units condensed and kept full (`condensedUnits`, `fullUnits`), the
size of the interface as the plan estimates it (`interfaceDofs`) and the boundary degrees of freedom of each condensed
unit as the run made it (`boundaryDofs`, in Python `boundary_dofs`): the size of its condensed stiffness, six a
boundary grid point of shells and three a boundary grid point of solids, whose rotations no element acts on.

`condensationCache` takes `{ memoryBytes, folder, maxBytes, recoveryMaxBytes, maxAgeSeconds }`; a cache gives
`statistics()`, `info()`, `clear(filter)`, `verify()` and `folder()`. The folder is one of the file system of the
WebAssembly module, which lives in memory unless the application mounts another one (`solver.core.FS`): a folder
outlives the cache object, and lets several cache objects share their units, but not the module. A cache on disk
that outlives the program is that of Python and C++.

**Python**

```python
from oo_solver import condensation_cache, model_from_reader

model = model_from_reader(deck, condensation="automatic")       # or condensation=True: the components
print(model.condensation_units)   # unit_count, dofs, interface_dofs, max_unit_bytes, largest_unit_bytes
table = model.condensation_unit_table()   # unit_ids, element_counts, element_units, element_ids, ...
cache = condensation_cache(folder="condensation-cache")   # without a folder: in memory
run = model.run("statics", condensation="recommended", memory_mode="auto", cache=cache)
print(run["condensation"]["condensed_units"], run["condensation"]["interface_dofs"])
```

`model_from_reader` takes `max_unit_bytes`, `memory_bytes` and `threads` with `condensation="automatic"`. `run` takes
`condensation` (`"automatic"`, `"all"`, `"recommended"` or a list of unit IDs), `full_units`, `retained_nodes`,
`mode_count`, `memory_mode`, `cache` and `cache_model_tag`; `prepare_optimization` takes the same arguments, with
`units` (`"components"` or `"automatic"`) and `max_unit_bytes` for the units of its model.
`condensation_cache` takes `memory_bytes`, `folder`, `max_bytes`, `recovery_max_bytes` and `max_age_seconds`; a cache
gives `statistics()`, `info()`, `clear(kind=, used_before=, model_tag=)`, `verify()` and `folder`.

**C++20**

```cpp
const auto model = oos::api::modelFromDeck(deck, {.condensation = true});
oos::api::AnalysisSettings settings;
// Leave unitSet out for the components of the model.
settings.condensation.unitSet = oos::api::automaticUnitsOf(deck, *model);
settings.condensation.units = oos::api::CondensedUnits::Automatic; // or All, Recommended, Listed
const auto run = oos::api::runAnalysis(*model, oos::api::Analysis::Statics, settings);
```

`automaticUnitsOf` takes `AutomaticUnitSettings` (`maxUnitBytes`, `memoryBytes`, `threads`); the units it gives
back say what the dissection found (`summary()`). An application that reads its model otherwise uses `oos::api::AutomaticUnits` directly: it lists
the groups of elements to ask the model library about, and makes the units from its tables.

```cpp
// A cache in a folder, shared by the runs of the program; the elements and the boundary of every unit.
settings.condensation.cache = oos::api::makeCondensationCache({.folder = "condensation-cache"});
const auto table = oos::api::condensationUnitTable(*model, settings.condensation.unitSet.get());
// The same condensation for the analyses of a design.
oos::api::OptimizationSettings design;
design.condensation.units = oos::api::CondensedUnits::Recommended;
design.condensation.cache = settings.condensation.cache;
const auto problem = oos::api::prepareOptimization(deck, design, {.condensation = true});
```

## Related paths

- **Superelements** (`runSuperelements`): the parts are separate models given by the caller, each reduced on its
  boundary, the residual structure solved with them, each part recovered. The shells of `ClassicFormulation` that meet
  at a boundary point share their normal across the models, as in the structure in one piece; a `ShellNormal` card of
  any of the models counts for all of them.
- **External units**: a zone of the model replaced by the condensed matrices of a local model the caller gives. The
  solver sees these matrices and not the local model: where the surface curves across the contour, the warning
  `external-unit-boundary-normals` asks for the normals of the surface there, by `ShellNormal` cards in both models.
- **Multilevel substructuring** (`eigenSolver: "substructuring"`): the modes of a model reduced on the elimination
  tree of the model, without units.

## What the condensed path does not give

- Normal modes: the modal effective mass and the constraint forces are not produced (the run says so).
- Buckling: the local buckling of the interior of a condensed unit is not checked beyond the modes it keeps; the run
  lists the condensed units in a warning.
- The stresses of the shells at grid points need every unit recovered together
  ([stresses at grid points](grid-point-stresses.md)).
- `Parameter;InertiaRelief;-2` is refused (the solver left the choice takes the full path).

## How it is tested

- [condensation](../wasm/test/cases/condensation.mjs): condensed statics against the full path for every kind of
  connection between two plates and every choice of units, in both element formulations; units kept full and
  retained points; Craig-Bampton modes and buckling against the full path; a condensed trim; the recovery in sequence
  and unit by unit; the units taken from the cache with the same bits. The automatic units: a plate of one component
  cut into 4 and into 23 units and two plates cut across their connections, against the full path; the same bits in
  every memory mode; Craig-Bampton modes on them; their stamps in the cache; a model that fits the bound as one unit;
  the mixed hybrid formulation, with the first condensed analysis of a model (which takes what the cut built) against
  the next ones. The path left to the solver: the full path of a small plate with the bits of a run
  without condensation, the condensed path when the full factor does not fit the memory, the rule of normal modes.
  What the units are made of; a cache in a folder read by a cache made later on the same folder, with the same
  bits, its listing and its clearing; a design on the condensed path against the full path, responses and
  gradients, in statics, normal modes and a trim, the units it takes from the cache and those it condenses again.
- [assemblies](../wasm/test/validation/assemblies.test.mjs): three assemblies of shells, bars, beams and connections
  through every path (full, condensed), with their equilibrium.
- The [Python test](../python/tests/smoke.py) runs the automatic units, the cache, the memory modes and the choice of
  the path from Python, and three plates joined by springs: the unit table, a cache in a folder read by a later
  cache, and a design on the condensed path against the full path, with the cache of a later problem.
- The [condensation benchmark](benchmarks/condensation/README.md) compares every path with the full path on the
  displacements of a panel, in every load case, at each size.
- The native checks cover the files and the locks of the condensation cache, and the bound of the automatic units:
  the units of a bound, the bound taken for a preferred count of units, the bound kept where the model is too small
  for the count ([testing](testing.md)).

The algorithms of the condensed path are described in the [reduction guide](../src/reduction/README.md) and the
[solutions guide](../src/solutions/README.md).
