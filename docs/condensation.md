# Large models by condensation

O_o_Solver solves a large model by parts, on one machine: the solver cuts the model into units from the structure of
its stiffness matrix, condenses them onto their boundaries several at a time on the threads of the machine, solves a
small interface problem that joins them, and recovers the interior of a unit only where results are asked. This is
its strategy for size, in place of distributing one factorisation of the whole model over several machines with MPI.
This page explains the method, what it costs in time and memory, and how to ask for it from JavaScript, Python and
C++.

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
the full path. Without a bound from the caller, a unit takes at most a quarter of the memory of the run divided
between the threads, and at least 16 MB.

The solver decides which elements make each unit. The model library then says what each unit holds beside them (the
connections whose points are all in it), its boundary and its revision stamp, so that both libraries agree and a
[condensation cache](#reanalysis-the-condensation-cache) recognises a unit that has not changed.

**Components.** The units are the components of the model: the sets of elements joined through shared grid points,
with the rigid elements, interpolation elements, multipoint constraints, fasteners, springs and glued contacts
between them as connections. This suits an assembly whose parts are the natural units (a part that changes alone, a
part whose results are asked alone). A model of one component and no connection has one unit, and takes the full
path.

Whatever the units, an analysis says which of them it condenses: all, those the plan recommends, or a list.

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
   connections are assembled into one system on the boundaries, ordered so that the boundary of each unit stays
   together, and factorised. When its factor does not fit, its solves are streamed region by region without it.
6. **Recovery.** The interior of a unit is recovered from its boundary displacements,
   u_o = K_oo⁻¹ (f_o − K_oa u_a), only for the units an output request reaches. The equilibrium checks, the
   constraint forces and the grid point forces at the boundaries need no recovery.

All load cases of a constraint set share the condensation; the units are condensed once for every subcase.

## Normal modes, buckling and trim

- **Static aeroelastic trim** condenses its units statically, as statics does, with the results of the full path to
  round-off.
- **Normal modes and buckling** reduce each unit by the method of Craig and Bampton (*Coupling of substructures for
  dynamic analyses*, AIAA Journal 6, 1968): a unit keeps its boundary unknowns and its lowest fixed-interface modes,
  u_o = Ψ u_a + Φ q. The reduced eigenvalue problem is solved on the interface. Its roots approach those of the full
  model as more modes are kept; by default a unit keeps its modes below 20 times the highest frequency asked for, and
  `modeCount` asks for a number. In a buckling analysis the preload is condensed statically and the differential
  stiffness of each unit is projected on its basis.

## Memory

- Every large array is reserved in the memory budget of the run; the condensed path makes its memory plan first and
  says what the run needs before it starts.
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

## What it costs, and where it pays

Dividing a model is not free: each unit carries a dense condensed stiffness on its boundary, and recovering the
interior of a unit costs a second pass over it. The [condensation benchmark](benchmarks/condensation/README.md)
measures both paths on an assembly of 36 panels of `ShellQuad4` joined by fasteners, with 36 load cases (one force
per panel), and its [results](benchmarks/condensation/results.md) are published with their raw data. Measured on one
machine (Intel Core i5-12400F, 6 cores and 12 threads, 32 GB of memory, Windows 11, 12 threads, the sources that
follow version 0.2.8), at 969 624 degrees of freedom:

| Displacements asked | Path | Units | Time | Peak memory |
| --- | --- | ---: | ---: | ---: |
| On one panel | Full path | – | 11.8 s | 5.7 GiB |
| | Condensed, units cut by the solver | 16 | 12.3 s | 3.8 GiB |
| | Condensed, the panels as units | 36 | 15.8 s | 4.1 GiB |
| On every grid point | Full path | – | 11.9 s | 6.0 GiB |
| | Condensed, units cut by the solver | 16 | 18.4 s | 6.1 GiB |
| | Condensed, the panels as units | 36 | 21.2 s | 6.9 GiB |

At 363 096 degrees of freedom with the displacements of one panel, the units cut by the solver take 0.83 times the
time of the full path and 0.60 times its memory; at 95 256, the panels as units take 0.56 times its time. A plate of
160 000 `ShellQuad4` in one component (964 806 degrees of freedom, one load case, the displacements of every grid
point) takes 3.6 s and 4.1 GiB on the full path, 8.2 s and 4.6 GiB cut into 16 units, 13.8 s and 3.2 GiB cut into
64 units recovered in sequence (`"low_memory"`).

What the measurements say:

- **Results asked on a part of the model**: only the units an output request reaches are recovered. The condensed
  path then takes about the time of the full path (0.6 to 1.3 times on the assembly) and a third less memory at a
  million degrees of freedom.
- **Results asked everywhere**: every unit is recovered, and the full path is 1.5 to 2.3 times faster when its factor
  fits the memory. The condensed path then takes less memory only in `"low_memory"`.
- **The factor of the whole model does not fit the memory**: the full path stops with a message; the units are
  bounded by `maxUnitBytes`, and the condensed path runs.
- **Reanalysis after a change**: the units that did not change come from the cache (35 of 36 panels after the
  thickness of one changed); the condensation is a small part of these runs, so the time gained is small (15.9 s to
  14.6 s at a million degrees of freedom).

The published [scaling tables](benchmarks/scaling/results.md) measure the full path.

## Letting the solver choose

`condensation: "automatic"` in the settings of a run leaves the choice of the path to the solver. It plans the
condensation of every unit, whose symbolic analyses count the operations and the memory of every factorisation before
any matrix exists, and takes:

- the **condensed path** when the estimated memory of the full path does not fit the memory budget of the run;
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

## Asking for it

The model says what its units are; a run says which of them it condenses.

**JavaScript / WebAssembly**

```javascript
// The units of the model: "automatic" (the solver cuts it), or true for the components of the reader.
const model = solver.modelFromReader(oor, deck, { condensation: "automatic" });
console.log(model.condensationUnits()); // { unitCount, dofs, interfaceDofs, maxUnitBytes, largestUnitBytes }
const cache = solver.condensationCache();
const run = solver.run(model, "statics", {
  condensation: { units: "recommended", memoryMode: "auto", cache },
});
console.log(run.condensation.condensedUnits, run.condensation.interfaceDofs);
```

`modelFromReader` takes `condensation: true`, `"components"`, `"automatic"` or
`{ units: "automatic", maxUnitBytes, memoryBytes, threads }`. `run` takes `condensation: "automatic"` (the solver
chooses the path), `"all"`, `"recommended"`, a list of unit IDs, or an object with `units`, `fullUnits`,
`retainedNodes`, `modeCount`, `memoryMode`, `cache` and `cacheModelTag`. `"modes"`, `"buckling"` and `"aeroelastic"`
take the same setting.

**Python**

```python
from oo_solver import condensation_cache, model_from_reader

model = model_from_reader(deck, condensation="automatic")       # or condensation=True: the components
print(model.condensation_units)   # unit_count, dofs, interface_dofs, max_unit_bytes, largest_unit_bytes
cache = condensation_cache()
run = model.run("statics", condensation="recommended", memory_mode="auto", cache=cache)
print(run["condensation"]["condensed_units"], run["condensation"]["interface_dofs"])
```

`model_from_reader` takes `max_unit_bytes`, `memory_bytes` and `threads` with `condensation="automatic"`. `run` takes
`condensation` (`"automatic"`, `"all"`, `"recommended"` or a list of unit IDs), `full_units`, `retained_nodes`,
`mode_count`, `memory_mode`, `cache` and `cache_model_tag`.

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

## Related paths

- **Superelements** (`runSuperelements`): the parts are separate models given by the caller, each reduced on its
  boundary, the residual structure solved with them, each part recovered.
- **External units**: a zone of the model replaced by the condensed matrices of a local model the caller gives.
- **Streamed statics** (`streamed`): the full path without a factor of the whole model, solved region by region
  ([large models](large-models.md)).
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
  the mixed hybrid formulation. The path left to the solver: the full path of a small plate with the bits of a run
  without condensation, the condensed path when the full factor does not fit the memory, the rule of normal modes.
- [assemblies](../wasm/test/validation/assemblies.test.mjs): three assemblies of shells, bars, beams and connections
  through every path (full, condensed, streamed), with their equilibrium.
- The [Python test](../python/tests/smoke.py) runs the automatic units, the cache, the memory modes and the choice of
  the path from Python.
- The [condensation benchmark](benchmarks/condensation/README.md) compares every path with the full path on the
  displacements of a panel, in every load case, at each size.
- The native checks cover the files and the locks of the condensation cache ([testing](testing.md)).

The algorithms of the condensed path are described in the [reduction guide](../src/reduction/README.md) and the
[solutions guide](../src/solutions/README.md).
