# Modal analysis and design sensitivities in JavaScript, Python and C++

The `oo-solver` distribution runs the C++ solver in the CPython process. It uses
the native CPU kernel selection and takes its model from the separately installable
`oo-model` package. JavaScript, Python and C++ use the same analysis kernels.

## Analyses

Run `python -m pip install oo-solver==0.10.5` to get the Solver and its `oo-model` dependency. For a development build from adjacent checkouts, run `python -m pip install ../O_o_Model .` from the Solver directory.
Extract `frequency-8.oos` from the [benchmark inputs](https://github.com/jcdulas/O_o_Solver/raw/refs/heads/main/docs/benchmarks/structural-comparison-inputs.zip). All three examples give about **28.7583 Hz** for the first bending mode.
Initialize `reader = await loadOoModel()` and `solver = await loadOosSolver()` with the module imports in [Getting started](getting-started.md).
This benchmark uses the optional OOS adapter. For C++, add [O_o_OOS](https://github.com/jcdulas/O_o_OOS) to the application build after finding `oo-solver`, and include `<oor/formats/oos.hpp>`, `<oos/api/ModelFromDeck.hpp>` and `<oos/api/Analyses.hpp>`. In Node.js, copy the downloaded input into the model module with `reader.writeFile("/work/frequency-8.oos", await readFile("frequency-8.oos"))` after importing `readFile` from `node:fs/promises`. The [in-memory example](getting-started.md#run-linear-statics) supplies the deck entirely through API calls.

**JavaScript / WebAssembly**

```javascript
const deck = reader.readModel("/work/frequency-8.oos");
const model = solver.modelFromReader(reader, deck, { elementFormulation: "MixedHybridFormulation" });
try {
  const modes = solver.run(model, "modes", { threads: 1 });
  const firstHz = modes.eigenvalues[0].rows[0].cycles;
  console.log(firstHz);
} finally {
  model.delete(); deck.delete();
}
```

**Python**

```python
from oo_model import read_model
from oo_solver import model_from_reader

deck = read_model("frequency-8.oos")
model = model_from_reader(deck, formulation="MixedHybridFormulation")
modes = model.run("modes", threads=1)
first_hz = modes["eigenvalues"][0]["rows"]["cycles"][0]
print(first_hz)
```

**C++20**

```cpp
// Link the optional OOS adapter (oor::oos) and oos::api.
const auto deck = oor::formats::oos::read("frequency-8.oos");
const auto model = oos::api::modelFromDeck(deck, {.elementFormulation = "MixedHybridFormulation"});
const auto modes = oos::api::runAnalysis(*model, oos::api::Analysis::Modes, {});
std::cout << modes.eigenvalues.at(0).rows.at(0).cycles << '\n';
```

Build the snapshot once for repeated solves. The Model exports immutable Arrow batches;
the Solver takes ownership of the Arrow buffers through their C release callbacks.
The nodal and element tables contain read-only NumPy views over the native result storage.
Retaining a view keeps its result allocation alive. Use `array.copy()` to keep a small
subset while releasing a much larger run. The solve releases the Python GIL.
The `threads` argument selects the native thread count; left out, the run takes every core of the machine, with the
same results as on one thread. The `report` entry of a result says what the run cost: `threads`, the dense `kernel`
family, the degrees of freedom (`dofs`, `solved_dofs`), the `factorisations`, the wall time (`seconds`) and the time of
each stage (`stages`), and the largest memory the solver's budget held (`peak_budget_bytes`). Its `laminate_shear`
lists the transverse shear stiffness of each laminate property and the shear factor it amounts to
([laminated shells](composites.md#section-of-the-laminate)).

`memory_bytes` bounds the memory of a run (0, the default: what the machine has left); a run that would need more stops
with a message ([large models](large-models.md)). Between the
analyses of a process the solver keeps the large blocks it released, within 1 GB and without raising the peak
memory of the process, for the next analysis to take them again: `oo_solver.kept_memory()` says what it holds,
`set_kept_memory_limit(bytes)` bounds it (0 keeps nothing), `set_kept_memory_beyond_peak(True)` lets the kept blocks
add to the memory in use (faster for analyses run again and again, for up to the limit more memory) and
`release_kept_memory()` gives it back ([memory kept between analyses](large-models.md#memory-kept-between-analyses)).

`condensation` solves a model by parts ([large models by condensation](condensation.md)). The model says what its
units are: `model_from_reader(deck, condensation="automatic")` lets the solver cut it from the structure of its
stiffness matrix (`max_unit_bytes` bounds a unit, and without it the solver sizes the units by the memory and by the
`threads`, two units a thread where the model allows; `model.condensation_units` says what it found), and
`condensation=True` takes the components of the model. A run says which units it condenses:
`model.run("statics", condensation="automatic")` leaves the solver the choice between the full path and the condensed
path, `"recommended"`, `"all"` or a list of unit IDs name the units, with `full_units`, `retained_nodes`, `mode_count`
(the modes a unit keeps in `modes` and `buckling`), `memory_mode` (`"speed"`, `"auto"` or `"low_memory"`, with the
same results) and `cache=oo_solver.condensation_cache()`, which keeps the units between runs. The result's
`condensation` entry gives the units condensed and kept full, the size of the interface, the boundary degrees of
freedom of each condensed unit (`boundary_dofs`: the size of its condensed stiffness), the `path` taken and, when the
solver chose it, why (`path_choice`). `model.condensation_unit_table()` lists the elements and the boundary grid
points of every unit (`unit_ids`, `element_counts`, `boundary_counts`, then one row per element in `element_units`
and `element_ids`, and one per boundary point in `boundary_units` and `boundary_node_ids`), to name units in
`condensation` or `full_units`.

`oo_solver.condensation_cache(folder="condensation-cache")` keeps the units in files as well: a cache opened later
on the same folder, by another run of the script or by another process, reads from it the units that did not
change. `max_bytes`, `recovery_max_bytes` and `max_age_seconds` bound the folder (by default a fifth of the free
space of the disk, half of it for the Craig-Bampton modes, and 30 days without use). A cache gives `statistics()`
(hits in memory and on disk, misses and their causes), `info()` (what it holds), `clear(kind=, used_before=,
model_tag=)`, `verify()` (the files that do not read back) and `folder`.

`model_from_reader(deck, formulation="MixedHybridFormulation", formulation_geometry={...})` gives the geometry
declarations of the mixed hybrid formulation from the program, added to those of the cards of the deck: `smooth_edges`
and `sharp_edges` (`(g1, g2)` or `(g1, g2, element)`), `raw_edges`, `raw_elements`, `line_continuations`, `line_ends`,
and `normals`, the normal of the surface at the grid points of a mesh made on a known geometry, as `(g, nx, ny, nz)`
or `(g, nx, ny, nz, element)` for one side of a fold. The normals are optional
([getting started](getting-started.md), [specification](mixed-hybrid-formulation-spec.md), section 4.4). The
[example](examples/declared_normals.py) computes them from the equation of a torus for a distorted mesh, and
[curved shells](comparing-solvers.md#curved-shells-the-normals-of-the-surface) says when they change the results.

`corner_results=True` adds the corner rows of the shells to the stress, strain and force tables whatever the model
asks, `False` keeps their centre rows only ([stresses at grid points](grid-point-stresses.md)).

`eigen_solver` chooses the eigenvalue solver of `modes` and `buckling`: `"lanczos"` (the default), `"substructuring"`
(approximate roots with a fraction of the memory) or `"out_of_core"` (the roots of `"lanczos"` with the factor in
scratch files of `scratch_dir`, by default a folder of the temporary one). `cutoff_factor` raises the accuracy of the
substructuring. The `report` names the solver that ran in `eigen_solver`
([large models](large-models.md#modes-and-buckling-of-a-model-whose-factor-does-not-fit)).

`model.run` shows the warnings and the information of the analysis through Python's `warnings` module, as
`oo_solver.SolverWarning` and `oo_solver.SolverInformation` (a subclass of it); they stay in the `diagnostics` of the
result. They say how the solver read the model where another program may read it otherwise: a soft support whose edge
layer the mesh does not resolve, forces left at grid points of mixed shells, a laminate whose shear factor is not 5/6,
shells computed in the classic formulation ([comparing with another solver](comparing-solvers.md)). Python shows a
given message once per calling line. To silence the information, or everything:

```python
import warnings
warnings.simplefilter("ignore", oo_solver.SolverInformation)   # or oo_solver.SolverWarning for both
```

The analysis names are `statics`, `modes`, `buckling` and `aeroelastic`. Result groups
include `nodal_tables`, `element_tables`, `grid_point_forces`, `eigenvalues`, `envelopes` and
`diagnostics`. Normal modes give `modal_effective_masses`, one entry per subcase that asks for
`ModalEffectiveMassOutput`: the `rows` of its modes (`participation`, `effective_mass`, `effective_weight`, `fraction`
and `fraction_sum`, each for T1, T2, T3, R1, R2, R3), their totals, and the 6 × 6 arrays `rigid_body_mass` and
`effective_mass_matrix`. `grid_point_weight` holds the mass, the centres of gravity and the inertia of the model when
`Parameter;WeightReferenceNode` is given, and `None` otherwise. Trim runs also expose pressures, box forces, box moments and trim variables, and, for the subcases
that ask for them, the divergence dynamic pressures (`run["aeroelastic"]["divergence"]`: see
[Static aeroelasticity](static-aeroelasticity.md)).

A static run takes `envelopes=[("displacements", "t3", "absMax"), ...]`: for each table kind and quantity, the
extreme over the load cases (`"max"`, `"min"` or `"absMax"`) and the subcase that gives it, row by row, in the
`envelopes` of the result; `keeps_case_tables=False` leaves out the per-case tables of these kinds. It takes
`external_units=[{"zone": {"id", "elements", "boundary"}, "labels", "stiffness", "mass"}]` too: a zone of elements
replaced by the matrices of a local model condensed onto the contour of the zone, one row and column per label
`(grid, component)`, each boundary point a grid ID or `(grid, "123456")`.

Before a run, `model.estimate("statics", memory_bytes=...)` says whether the run fits its memory, with the same
arguments as `run`: the smallest memory each path needs (`full`, `condensed`), the path the run takes, its verdict
(`fits`) and what to do (`advice`), found without assembling nor factorising anything
([will a run fit the memory?](memory-estimate.md)).

`model.check_support("statics")` lists what the solver takes of the model (`supported`), what it
refuses (`refusals`: a run would stop on them) and what it will not use (`ignored`); `model.surface_edges()` gives
what the mixed hybrid formulation read at every edge of the surface (its two grid points, its state, where the state
comes from and the angles measured); `model.table_names()` the tables the model was read with.
`oo_solver.element_formulations()` lists every element card with its formulations, the default first, and
`oo_solver.version()` the name and version of the solver.

`oo_solver.run_superelements(residual, [{"id": 1, "model": part, "boundary": [(part_point, residual_point), ...]}],
"statics")` runs statics or normal modes on a residual structure with superelements upstream of it: each part is a
model of its own, reduced on its boundary and recovered. The result gives the tables of each superelement, the
residual structure (0) first.

## External optimization

Use the in-memory rod from [Getting started](getting-started.md#run-linear-statics). Add the following design cards to the deck before releasing it. Response 10 is the axial displacement and variable 1 is its section area. All three examples return a displacement of 0.015 and a derivative of −0.0075 at area 2.
The C++ examples use [single_block_product.hpp](examples/single_block_product.hpp) to copy one row-major product block into a vector. Set the block size to the requested number of directions or weight rows.

The optimizer owns the proposed points. Each evaluation retains its native solution
for subsequent derivative calls.

The analyses of a design take the [condensed path](condensation.md#a-design-on-the-condensed-path) with the
`condensation` setting of a run: `optimizationFromReader(api, deck, {}, { condensation: "recommended" })`,
`prepare_optimization(deck, condensation="recommended", cache=cache)` or `OptimizationSettings::condensation`. The
units are the components of the model, or the units the solver cuts (`units="automatic"`, or a model read with
`condensation: "automatic"`); those a design variable drives stay full under `"recommended"` and `"automatic"`, and
with a cache the others are condensed at the first design point only.

**JavaScript / WebAssembly**

```javascript
deck.addCards([
  { type: "DesignVar", fields: [1, "AREA", 2, 0.5, 5] },
  { type: "DesignPropRelationLinear", fields: [1, "RodProp", 1, "area", null, null, null, 1, 1] },
  { type: "DesignRespStructural", fields: [10, "TIP", "Displacement", null, null, 1, null, 2] },
]);
const problem = solver.optimizationFromReader(api, deck);
const point = problem.evaluate(problem.metadata().initialValues);
try {
  const tip = point.values().responses.find(r => r.id === 10).values[0];
  const gradient = point.gradients().responses.find(r => r.id === 10).values[0];
  console.log(tip, gradient);
  const directionalChange = point.jvp([1]);
  const weightedGradient = point.vjp({ responses: { 10: [1] } });
} finally {
  point.delete(); problem.delete();
}
```

**Python**

```python
from oo_solver import optimization_from_reader

deck.add_card("DesignVar", [1, "AREA", 2., 0.5, 5.])
deck.add_card("DesignPropRelationLinear", [1, "RodProp", 1, "area", None, None, None, 1, 1.])
deck.add_card("DesignRespStructural", [10, "TIP", "Displacement", None, None, 1, None, 2])
problem = optimization_from_reader(deck, analysis="statics")
x = problem.initial_values
point = problem.evaluate(x)
tip = point.responses[10]              # response ID from this model
jacobian = point.gradients()["responses"][10]
directional_change = point.jvp([1.0] * len(x))
weighted_gradient = point.vjp({10: [1.0]})  # for a single-item response
print(tip[0], jacobian[0, 0])
```

**C++20**

```cpp
// Continue with the rod's deck, Field, integer() and real() from Getting started.
const auto text = [](std::string s) { return Field{Field::Kind::Text, 0, 0., s}; };
const oor::api::CardInput design[] = {
    {"DesignVar", {integer(1), text("AREA"), real(2), real(.5), real(5)}},
    {"DesignPropRelationLinear", {integer(1), text("RodProp"), integer(1), text("area"),
                             {}, {}, {}, integer(1), real(1)}},
    {"DesignRespStructural", {integer(10), text("TIP"), text("Displacement"), {}, {}, integer(1), {}, integer(2)}}
};
oor::api::insertCards(*deck, design);
const auto problem = oos::api::prepareOptimization(deck);
const auto point = problem->evaluate(problem->problem().initialValues());
const auto gradient = point->gradients({.responseIds = {10}});
std::cout << point->evaluation().responses.at(0).values.at(0) << " "
          << gradient.responses.at(0).values.at(0) << '\n';
const std::array direction{1.0};
SingleBlockProduct jv, jt;
const oos::design::ProductWeights weights{.rows = 1, .weights = {{10, {1.0}}}};
const auto forward = point->jvp(direction, 1, 1, jv);
const auto adjoint = point->vjp(weights, 1, jt);
```

`problem.variables` lists the independent IDs, labels and bounds in design-vector order.
`point.objective` is the raw objective. `point.constraints` exposes bounds and normalized
values (feasible at or below zero). The gradient report counts field and full-analysis
perturbations. JVP concatenates response items in the order of `point.responses`.
VJP takes one weight per item of each selected response and returns a design-space
gradient. These products avoid constructing the dense Jacobian.

## Build and publish

Build with Python 3.10 or later, a C++20 compiler, CMake 3.25 or later and Ninja.
From a source checkout run `python -m pip wheel --no-deps . -w dist`.
Install the Model wheel before testing the Solver. Run
`python python/tests/smoke.py` against the installed pair.

The **Python wheels** workflow builds CPython 3.10–3.14 wheels for Linux x86-64
and Windows x64, tests the installed distributions and creates the source archive.
Configure a PyPI trusted publisher for this repository, workflow
`python-wheels.yml` and environment `pypi`. Run the workflow with publishing enabled
when releasing a new version. Release the matching Model first so pip can install
the Solver dependency during verification. The default workflow run only builds artifacts.
