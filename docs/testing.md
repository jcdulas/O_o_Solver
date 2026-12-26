# Fast input combination tests

How O_o_Solver is tested and validated: more than 3 000 fast input combination cases, derivative checks against
differences of complete analyses, more than 900 validation tests against closed-form solutions and published values,
and native checks of the kernels, run by the continuous integration on every change.

Run the built Model and Solver packages with a Memory64-capable Node.js runtime:

```bash
node wasm/test/run.mjs
OOS_SOLVER_DIST=build/wasm-threads/dist node wasm/test/run.mjs
```

On PowerShell, set `$env:OOS_SOLVER_DIST` before the second command. `OOR_READER_DIST` selects a different Model
package; its default is `../O_o_Model/build/wasm/dist`. The ordinary `node --test --test-concurrency=1 wasm/test/*.test.mjs` entry point
also runs the complete suite.

## One second per case

Model, Solver and the optional threading probe initialize once in a reusable worker, before tests start. Each
input combination has a **900 ms watchdog in its parent process**, plus the test runner's **1,000 ms timeout**.
The watchdog terminates the worker even when synchronous WASM blocks its event loop. Focused tests have a 1,000 ms
timeout, and the full-suite command runs test files sequentially to avoid resource contention. Separate regression tests
deliberately block workers in JavaScript and in an infinite WASM loop, and check that both are interrupted.

The budget includes parsing the tiny model, exporting its tables, support checks, calculation, assertions,
cleanup and the message round trip. Initial module loading is setup, reported as part of the suite's total elapsed
time rather than charged to the first case. A timeout fails the suite; later cases fail immediately if their worker
has been terminated. A slow case is never silently skipped or accepted as a numerical refusal.

The command writes `build/test-results/wasm.json` or `build/test-results/wasm-threads.json`: every test name, status
and duration, the ten slowest tests, maximum duration, failures and any duration reaching one second. It exits with
a nonzero status for a numerical failure or an exceeded limit. `OOS_TEST_RESULTS` changes the report directory.
The separate worker-pool tests create their pools during module setup and give each test a 1,000 ms timeout.

These limits are those of a developer's machine. A slower or shared machine sets `OOS_TEST_TIME_FACTOR` (a number of
at least 1): the watchdog, the ceiling of each test and the limit of the report are multiplied by it, so that a case
that hangs is still interrupted.

To investigate one input without running the entire matrix:

```bash
node wasm/test/run.mjs --test-name-pattern="line matrix element=Tube2 load=gravity"
```

## Derivative checks

The [derivative coverage guide](derivatives.md) describes which paths these suites exercise. Each case compares
small, independently perturbed analyses or gradients with the native derivative; product checks also compare
direct/adjoint results, symmetry and Jacobian/Hessian actions where applicable.

| Suite | Main checks |
| --- | --- |
| [Bar and beam derivatives](../wasm/test/cases/beam-derivatives.mjs) | Section/material first and mixed rates, release maps, lumped/coupled mass, thermal sources, span loads, loaded end results and mixed loaded/unloaded batches |
| [Modal derivatives](../wasm/test/cases/modal-derivatives.mjs) | Mode-selected fields, normalization, bordered derivatives and root/field Hessian products |
| [Buckling derivatives](../wasm/test/cases/buckling-derivatives.mjs) | Mechanical preload tangents, load sharing, simple-root curvature and shell geometric stiffness |
| [Buckling under the whole preload](../wasm/test/cases/preload-stiffness.mjs) | Lateral buckling of strips, eccentric columns and frames of bars, shells and solids against closed forms |
| [Prestress and pressures](../wasm/test/cases/prestress.mjs) | Modes of beams, strings and plates in tension, a constant preload in buckling, a ring under a pressure that follows it or not, on every path |
| [Rotating structures](../wasm/test/cases/rotating-structures.mjs) | A mass on a rotating rod and turning blades of beams, shells and solids against closed forms, on every path |
| [Designs of preloaded structures](../wasm/test/cases/design-preloads.mjs) | The gradients of modes, load factors and mode shapes under a prestress, a constant preload, pressures that follow and a rotation, against differences of whole analyses |
| [Plane and axisymmetric loads](../wasm/test/cases/plane-loads.mjs) | Thermal loads free and held, a thick cylinder under a pressure and a temperature |
| [Solid materials](../wasm/test/cases/solid-materials.mjs) | The orthotropic solid material against Hooke's law |
| [Mesh error](../wasm/test/cases/mesh-error.mjs) | The estimate of the mesh error against the error of the stresses of a thick cylinder |
| [Warping of beams](../wasm/test/cases/beam-warping.mjs) | The twist, the warping torque and the buckling loads of an I section with restrained warping |
| [Transition solids](../wasm/test/cases/transition-solids.mjs) | The solids with some of their mid-side grid points |
| [Messages of a run](../wasm/test/cases/run-messages.mjs) | Parameters that no analysis reads, the twist of `Bar2`, negative eigenvalues, buckling without a load factor or with factors below zero |
| [Interface layer](../wasm/test/cases/glue-layer.mjs) | What the layer of a glued contact says and refuses; the condensed path and a superelement against the whole model, the gradients against differences, the point tie of plates a design thins and of a superelement, the balance of its forces in the modes, an external unit in the place of a glued plate |
| [Trim derivatives](../wasm/test/cases/trim-derivatives.mjs) | Structural/trim fields, stability coefficients, support accelerations and mass-dependent loads |
| [Trim design](../wasm/test/cases/trim-design.mjs) | Trims with a weighting of the forces, given pressures, controller vectors (forces on the structure or on the aerodynamic mesh), schedules, thermal loads, enforced displacements and slender bodies below and above Mach 1 (below, also with a weighting of their forces); divergence pressures (analytic spring case and differences); Hessian products of each |

For example, run the bar/beam cases with the same watchdog as the full suite:

```bash
node wasm/test/run.mjs --test-name-pattern="analytic (bar sizing|beam)"
```

The timing report records the tested revision's local execution. Use representative models to assess larger
optimization workloads; the small derivative fixtures verify formulas and interactions.

## Review regression cases

Each case of these suites guards one defect a review of the code found, on a model small enough to be checked by
hand. They run in the fast suite with its watchdog.

| Suite | Main checks |
| --- | --- |
| [Expansion of the rigid elements](../wasm/test/cases/rigid-expansion.mjs) | A plate, its stars, bars and interpolation growing freely; held, the condensed path against the full path; the gradients of a design |
| [Input and assembly](../wasm/test/cases/review-assembly.mjs) | Selected constraint, multipoint constraint, load and temperature sets that no card defines; a pressure written as a line load; the thermal expansion of a rigid element; a non-structural mass by property card; the system of a beam spline |
| [Elements](../wasm/test/cases/review-elements.mjs) | The transverse shear of a laminate whose plies leave their shear moduli blank, of a `ShellQuad8` without shear material and of a ply |
| [Solutions](../wasm/test/cases/review-solutions.mjs) | Enforced displacements subcase by subcase on the full path and in a trim, the grouping of the subcases of a superelement run, the default preload of a buckling subcase, a buckling range below zero, the normals of a curved surface cut into superelements or by the contour of an external unit |
| [Condensation](../wasm/test/cases/review-reduction.mjs) | The cache key of a unit whose shells share their normals, the element tables of a model with an external unit |
| [Design](../wasm/test/cases/review-design.mjs) | The gradients of modes with a selected mass set, differenced Hessian-vector products at bounds, a mass fraction by property, an objective that is one item of its response, refused responses |
| [JavaScript interface](../wasm/test/cases/review-bindings.mjs) | The grid point forces of a study archive, option objects with a key the interface does not have, a deleted design problem |

Four more suites of the fast suite state their values by hand:

| Suite | Main checks |
| --- | --- |
| [Laminated shells](../wasm/test/cases/composites.mjs) | The coupling of a symmetric stack whose ply heights are not exact in binary, the transverse shear of a stack of equal plies, the failure indices and strength ratios of the four criteria, the warning of a failure theory without strengths, the transverse shear of an `AnisoMat2D` ply in each formulation |
| [Eigenvalue solvers](../wasm/test/cases/eigen-solvers.mjs) | The roots of normal modes and buckling by the Lanczos solver with its factor in scratch files and by multilevel substructuring against the Lanczos solver in memory, the solver named in the report, the refusals of the setting, and the estimate of the memory of a run with each solver (a run passes in it) |
| [Stresses at grid points](../wasm/test/cases/grid-point-stresses.mjs) | The stresses of the six shell cards at their grid points in both formulations against a uniform stress on a tilted, distorted patch (the axes of the rows of each family) and against the hoop stress of a ring, the sectors at a junction, a property change, a fold and a declared sharp edge, the sets of the requests, the corner rows by formulation, describer and run setting, the note of the run, the paths that give no such table |
| [Eigenvalue derivatives](../wasm/test/cases/eigen-derivatives.mjs) | The gradient of a repeated root of normal modes and of a repeated buckling factor (the split roots along the increasing variable, the preload included, by every method) against closed forms and one-sided differences of the analysis, the gradients of the roots and load factors of a laminated plate along its ply thicknesses under both conventions of the transverse shear in both formulations, the refusal of another eigenvalue solver by a design problem |

The native checks (`checks/`, built with `-DOOS_BUILD_NATIVE_CHECKS=ON`) cover what the package does not reach from
JavaScript: the block Lanczos solver at the edges of its request, the pivot test and the out-of-core solve of the
factor, the order of the tasks of the factorisation (the postorder against the parallel order, the same bits), the
files and locks of the condensation cache, the bound of the automatic units for a preferred count of units, the
supports of the mixed hybrid shells, the reading of their surfaces on a thread pool against one thread (the same
bits), what a shell part keeps of its elements, the working blocks the threads of a pool keep and the large blocks
kept between analyses, the transverse shear modulus of a ply and the footprint weights of a fastener.

The checks of the C++ bridge to the model library ([native/checks/](../native/checks/BridgeChecks.cpp), built with
`-DOOS_WITH_MODEL=ON -DOOS_BUILD_NATIVE_CHECKS=ON`) make their decks in memory through the model library and run
what a C++ program calls: `modelFromDeck` and the statics of a rod against FL/(EA); `automaticUnitsOf` on a plate cut
into several units, condensed against the full path, with the path left to the solver and the plate as one
component; `estimateRun` on that plate, whose full path and condensed path each pass in their estimate, the
condensed one refused a byte below; the units of a snapshot released since, given to the analyses of another snapshot of the deck; the
normals of a surface given by `DeckOptions::formulationGeometry` to the mixed hybrid shells;
`prepareOptimization` with the tip displacement of the rod and its derivative; a condensation cache in a folder
(`makeCondensationCache`), whose units a later cache reads from the files with the same displacements;
`condensationUnitTable` on the automatic units and on the components; the condensed path of a design
(`OptimizationSettings::condensation`) on three plates joined by springs, the designed plate kept full, with the
response and the gradient of the full path on the components and on automatic units. The build also compiles the
[C++ example](examples/memory_plate.cpp) of the guides. Install the model library without its file adapters
(`cmake -S ../O_o_Model -B build/model -DOOR_FORMATS= -DOOR_BUILD_TESTS=OFF -DCMAKE_INSTALL_PREFIX="$PWD/build/model-sdk"`,
then build and `cmake --install build/model`), configure the solver with `-DCMAKE_PREFIX_PATH="$PWD/build/model-sdk"`,
and run `oos_bridge_checks` and `oos_memory_plate_example`. The `Native` workflow does this in a second job, against the
main branch of the model library.

## Validation of the mixed hybrid formulation

The [structural benchmark comparison](structural-benchmark-comparison.md) reports both formulations on the same meshes,
the closest results observed under refinement, and commercial solver values with their sources. The input files and replay are included,
and the WebAssembly workflow replays them on every build ([replays of the benchmarks](#replays-of-the-benchmarks)).

The [thin-plate solid benchmark](thin-plate-solid-bending.md) reports measured deflection and surface stress errors
for tetrahedra and hexahedra, with model files for replaying the degree and mesh refinements.

The benchmarks of `MixedHybridFormulation` against closed forms and classical values
([specification](mixed-hybrid-formulation-spec.md), sections 13.3 and 13.6) are a separate suite without a time
limit, in [wasm/test/validation](../wasm/test/validation):

```bash
node --test wasm/test/validation/*.test.mjs
```

| File | Main checks |
| --- | --- |
| `shell-statics` | Plates, the Scordelis-Lo roof, the pinched cylinder and hemisphere, the twisted beam, folded sections, laminates, offsets, pressure vessels, thermal loads, patch tests and invariance |
| `shell-dynamics` | Frequencies of plates, cylinders and rings, buckling of plates and cylinders, inertia relief, stiffened panels, masses, springs and moments at grid points of shells |
| `lines` | Frames, trusses, shear deformation, tapered beams, offsets, pin flags, distributed and thermal loads, frequencies and buckling of beams |
| `solids` | Patch tests, beams, thick cylinders and spheres, every load, anisotropy, near incompressibility, frequencies and buckling, for the four shapes with and without mid-side nodes |
| `declared-normals` | Irregular meshes of a torus and of a doubly sinusoidal surface under pressure, computed with the normals read from the mesh and with the normals of the surface declared by `ShellNormal` records, against a fine regular mesh (the Python example `docs/examples/declared_normals.py`, its first case, is run by `python/tests/smoke.py`) |
| `mixed-meshes` | Shells on faces of solids, fins, lines along edges of solids and of shells; a plate continued by solids in bending and in tension, on meshes of the solids refined along and through the thickness (the ties of the shell over its thickness) |
| `assemblies` | Three assemblies through every path (full, condensed), equilibrium of the tables, invariance, determinism, robustness of the input |
| `classic-shells` | The `ShellQuad4`, `ShellTria3`, `ShellQuad8` and `ShellTria6` of `ClassicFormulation` ([shell-quad4-formulation.md](shell-quad4-formulation.md), [shell-tria3-formulation.md](shell-tria3-formulation.md), [shell-quad8-tria6-formulation.md](shell-quad8-tria6-formulation.md)): each case with quadrilaterals and with two triangles per quadrilateral (three ways of cutting; two for the `ShellTria6`): a cantilever strip in bending, in torsion and bent in its plane, plates under a pressure, the Scordelis-Lo roof, the pinched hemisphere, frequencies of a plate; the twisted beam, the free thermal expansion of a quarter cylinder; the normals shared or given at the grid points, the drilling factor, the notice of an inertia on a shell normal, the warning of a load path through the drilling stabilisation (a moment about the normal on one grid point, a bar attached at one grid point), the modes of a ring with the coupled mass; the corner rows of the `ShellQuad4` (the `CornerResults` describer: its centre and four grid points, the centre alone without it, and the centre alone for the `ShellTria3`; a strip pulled, bent in its plane, bent by end moments and by a tip force; a block of load cases against each case alone; the hoop force of a cylinder under pressure on flat and on warped elements); the bounds are the measured closeness of the triangles to the quadrilateral, and the measured values of the quadratic elements |
| `fasteners` | The `Fastener` and `Weld` elements in both formulations, on synthetic joints: one fastener between two plates (its six stiffnesses, its force table, a rigid motion), where it pierces the shells (grid point, inside, side, near a corner; `ShellQuad4`, `ShellTria3`, `ShellQuad8`, `ShellTria6`, flat and warped), every way of locating it and its axes, the refused forms, a lap joint against the model of two bars joined by springs, two skins riveted together between the separate and the monolithic plate (statics, modes, buckling), two concentric cylindrical skins, a stringer fastened to a skin, the forms of the `Weld` card against its short beam, one joint written with a `Fastener`, a `Weld` and a `Bushing` tied by hand over the footprint of the fastener, a temperature rise, a flange bolted to a skin along one of its edges (fasteners against springs between the grid points); the cases the `MixedHybridFormulation` does not meet are marked `todo` with their measured values |
| `glue` | The glued contact of shells in both formulations, on synthetic joints: two plates glued with a gap between their mid-surfaces follow a rigid motion; a strip in two parts glued end to end by its rotations is the strip in one piece and a web glued on a skin is the web meshed with it, in both formulations (the edges between glued grid points tied along their length in the MixedHybridFormulation); what the glue says of the rotations it cannot tie (the face of a solid); small joints against their closed forms (a cantilever and a simply supported beam of two glued layers, a lap splice in bending and in tension, a web glued on a rigid skin, a plate glued on a solid under a uniform strain, two blocks of solids glued end to end); the same joints held by an interface layer (`GlueMethod`, the default in the MixedHybridFormulation; the others name the point tie), a coarse plate on a fine one held both ways, against the plate in one piece; the six rigid body modes of solids glued by faces whose mesh lines are curved |
| `classic-stiffened-panel` | The `Bar2`, `Beam2` and `Rod2` of `ClassicFormulation` on shells that are not plane: a twisted stiffened panel (skin of `ShellQuad4` and `ShellTria3`, stringers, frames and edge caps as line elements with offsets along the normal of the skin) against the same panel with webs of shells, with a thin and a thick skin; the axis of a section given by its type and dimensions (the neutral axis of a `Bar2` on a `BarShapeProp`, the shear centre of a `Beam2` on a `BeamShapeProp`) |

The static bracket comparison uses three classical meshes with 2, 4 and 8 subdivisions per solid-cell edge.
Under pressure with three point supports, the plate-corner displacement is 0.25768, 0.25362 and 0.28996 mm,
respectively. The coarse mixed mesh gives 0.21756 mm. The first two classical results agree within 2%, but
the third breaks that apparent convergence. The 5% accuracy check applies when every successive reference
pair agrees within 2%. The factor-of-1.5 check still applies when the final reference pair agrees within 20%.

The cases that do not meet their criterion are listed with their reason in `known-limits.mjs` and reported as "todo":
no criterion is loosened. The model files of the suite carry the declarations of their geometry as a preprocessor
writes them (`SurfaceEdge`, `SurfaceFacet`, `SurfaceLine` records, or `Parameter;GeometryDeclarations;Given`: the
helpers `surfaceRecords` and `prepared` of `support.mjs`); the program only chooses the formulation.
`node wasm/test/helpers/untimed.mjs [suite ...] [--match text]` runs the cases of the fast
suite without its watchdog, for a machine busy with something else.

## Replays of the benchmarks

The values that [the structural benchmark comparison](structural-benchmark-comparison.md) and
[the thin-plate solid benchmark](thin-plate-solid-bending.md) give are kept in `docs/benchmarks`, with their model
files: `structural-comparison-results.json` to one millionth of each target, `thin-plate-results.json` to 1e-4
percentage points. The replays compute every one again, name every value that moved and fail then:

```bash
python -m zipfile -e docs/benchmarks/structural-comparison-inputs.zip build/structural-comparison-inputs
node docs/benchmarks/replay-structural-comparison.mjs
python -m zipfile -e docs/benchmarks/thin-plate-inputs.zip build/thin-plate
node docs/benchmarks/replay-thin-plate.mjs
```

A change that moves a value on purpose writes the values that moved with `--write`
(`node docs/benchmarks/replay-structural-comparison.mjs --write`) and gives the page the new values in the same
commit. The figures of the validation suite that the documentation quotes are checked by their test in the same way:
`declared-normals.test.mjs` holds the errors of the declared normals that `comparing-solvers.md`, the specification
and the Python example give, and fails when one moves.

## Continuous integration

Two workflows run on a push to `main` and on a pull request that change the sources.

`WebAssembly` builds the package, then runs on it:

- the fast suite (`node wasm/test/run.mjs`, then the numerical derivative and worker pool tests), with
  `OOS_TEST_TIME_FACTOR` at 10 for the shared runners; its timing report is kept as the `O_o_Solver-test-timings`
  artifact;
- the validation suite, its files dealt to four runners by their rank in `wasm/test/validation`;
- the [replays of the benchmarks](#replays-of-the-benchmarks) of the documentation, on the single-threaded package.

All load the O_o_Model package of the `wasm-latest` release of the O_o_Model repository
(`.github/scripts/fetch-reader-package.sh`), so a change that needs a change of the reader passes once the reader's
own change is on its main branch. The releases of the package are published only when both suites and the replays
pass.

`Native` builds the libraries with GCC 12, the oldest compiler the sources are written for, with the warnings as
errors, and runs the native checks (`checks/`).

## Coverage domains

Numerical values and model sizes are unbounded, so no finite suite can enumerate every possible input. The suite
exhaustively enumerates the declared finite Cartesian domains below, and preserves the existing focused tests of
optimization, modes, formulations and worker lifetime. Inputs are generated deterministically from original small
models; no random sample replaces a declared combination.

The [external study cases](../wasm/test/cases/studies.mjs) additionally exercise SOL 101/103/105/144, full-analysis
and native gradients, auxiliary shape directions, coupled material constants, named Model result queries and
accepted-point archives. [Numerical derivative tests](../wasm/test/numerical-derivatives.test.mjs) cover bounds,
discrete variables, output layout changes and memory limits. [Worker pool tests](../wasm/test/worker-pool.test.mjs)
cover independent package memories, parallel points and termination/replacement of a worker blocked in synchronous
JavaScript. Run these standalone tests with `node --test --test-concurrency=1 wasm/test/*.test.mjs` in addition to `node wasm/test/run.mjs`.

| Matrix | Domains | Cases |
| --- | --- | ---: |
| Line elements | 5 elements × 4 loads × 5 NSM states × 2 mass formulations × 2 unit scales × 2 constraint forms × 2 selection scopes | 1,600 |
| Added property mass and load boundaries | 5 elements × 5 NSM states × 2 property masses × 2 inertial loads × 3 signs | 300 |
| Point constraints and scaling | 5 elements × 3 loads × 2 signs × 2 moduli × 2 lengths | 120 |
| Surface elements | 7 elements × 2 loads × 5 NSM states × 2 mass formulations × 2 unit scales | 280 |
| Solid patch tests | 4 topologies × 2 interpolation orders × 2 signs × 2 moduli × 2 mass settings | 64 |
| Connectors | 9 families × 2 load signs | 18 |
| Concentrated masses | 6 families × 2 masses × 2 unit scales | 24 |
| Load combinations | direct/single/nested × 2 loads × 5 NSM states × 2 scopes | 60 |
| Multipoint constraints | equation/union × 2 loads × 5 NSM states × 2 scopes | 40 |
| Combined subcases | 2 scopes × 3 first mass choices × 3 second mass choices × all/selected output | 36 |
| Unsupported selections | 5 selections × 2 scopes × 2 loads × 2 mass choices | 40 |
| Invalid NSM | 5 elements × 2 loads × 5 invalid inputs | 50 |
| Thread counts and NSM | 5 elements × 5 NSM states × available counts among 1/2/4/8 | 25–100 |

The five NSM states are absent, present but unselected, direct selection, target list and union. The four primary
loads are point force, gravity, uniform temperature and imposed element deformation. Additional cases cover
node-directed force and acceleration. Constraint sets use lists or unions; a separate matrix checks individual
point constraints. Selections appear locally or are inherited from global Case Control.

All **31 element card types** currently returned by `elementFormulations()` have an executable fixture. A registry
guard fails when a new family lacks a fixture, and a separate guard checks the primary Cartesian count. Linear and
quadratic solids and higher-order shells are included. Invalid inputs check their specific refusal diagnostics,
including unsupported nonlinear/dynamic requests and undistributed lumped NSM.

The independent oracles are axial extension `F L / (E A)`, thermal expansion, prescribed extension, uniform gravity,
spring extension `F/K`, scalar frequency squared `K/M`, and constant-stress patch solutions `u = stress*x/E`.
Shell NSM under gravity is also compared with an equivalent material density. Existing tests retain direct/adjoint
gradient and Hessian checks. Small models check correctness and interactions; these are not large-model performance
benchmarks or exhaustive tests of every material, contact option, control command or mesh geometry.

The [output stations of the bars](../wasm/test/cases/bar-stations.mjs) (`Bar2Stations`) are checked on a cantilever of
two `Bar2`: the rows at the ends and at the stations of a bar, listed or equally spaced, against the moment of the
beam; under a distributed load; in a block of load cases; with an output set; a station beyond the end of its bar
(refused) and a card that names no bar (a warning).

Implementations live in `wasm/test/cases/`; the worker, watchdog and shared runtime are in `wasm/test/helpers/`.
