# O_o_Solver

A linear finite element solver for statics, normal modes, buckling and static aeroelastic trim, with design
sensitivities, for Python, JavaScript (in a browser or Node.js) and C++20. Its sparse direct solver, eigenvalue solver
and dense kernels are written in the project; an analysis runs on every core of the machine, gives the same results on
any number of threads, and reports what it cost. An application builds a model with O_o_Model, passes it to the Solver
and reads the results as arrays.

[![Native](https://github.com/jcdulas/O_o_Solver/actions/workflows/native.yml/badge.svg)](https://github.com/jcdulas/O_o_Solver/actions/workflows/native.yml)
[![WebAssembly](https://github.com/jcdulas/O_o_Solver/actions/workflows/webassembly.yml/badge.svg)](https://github.com/jcdulas/O_o_Solver/actions/workflows/webassembly.yml)
[![Python wheels](https://github.com/jcdulas/O_o_Solver/actions/workflows/python-wheels.yml/badge.svg)](https://github.com/jcdulas/O_o_Solver/actions/workflows/python-wheels.yml)
[![PyPI](https://img.shields.io/pypi/v/oo-solver)](https://pypi.org/project/oo-solver/)

**[Documentation](https://jcdulas.github.io/O_o_Solver/)** ·
**[Questions and answers](https://jcdulas.github.io/O_o_Solver/docs/questions-and-answers.html)** ·
**[Performance results](https://jcdulas.github.io/O_o_Solver/docs/benchmarks/scaling/results.html)** ·
**[Large models by condensation](https://jcdulas.github.io/O_o_Solver/docs/condensation.html)** ·
**[Large models](https://jcdulas.github.io/O_o_Solver/docs/large-models.html)** ·
**[Benchmark comparison](https://jcdulas.github.io/O_o_Solver/docs/structural-benchmark-comparison.html)** ·
**[Comparing with another solver](https://jcdulas.github.io/O_o_Solver/docs/comparing-solvers.html)** ·
[Composites](https://jcdulas.github.io/O_o_Solver/docs/composites.html) ·
[Preloads](https://jcdulas.github.io/O_o_Solver/docs/preloads.html) ·
[Derivative coverage](https://jcdulas.github.io/O_o_Solver/docs/derivatives.html) ·
[Static aeroelasticity](https://jcdulas.github.io/O_o_Solver/docs/static-aeroelasticity.html) ·
[External aeroelastic coupling](https://jcdulas.github.io/O_o_Solver/docs/external-aeroelastic-coupling.html) ·
[API reference](https://jcdulas.github.io/O_o_Solver/docs/api.html)

## What it does

| Area | What the solver offers |
| --- | --- |
| Analyses | Linear statics with any number of load cases (SOL 101), normal modes (SOL 103), linear buckling (SOL 105), static aeroelastic trim and divergence with a doublet lattice below Mach 1 and panels of constant pressure above (SOL 144: thermal and enforced loads, scheduled and redundant control surfaces, user-defined aerodynamics of a trim variable); condensed components and superelements |
| Preloads | Normal modes of a prestressed structure; buckling, with a constant preload beside the load that grows; pressures that follow the surface they act on; centrifugal forces, their stiffening and their softening ([preloads](https://jcdulas.github.io/O_o_Solver/docs/preloads.html)) |
| Elements | Shells of three, four, six and eight nodes, shear panels, tetrahedra, pentahedra, pyramids and hexahedra, rods, tubes, bars, beams, springs, bushings, gaps, masses, fasteners and welds, rigid and interpolation elements, which may expand with the temperature. Solids take any of their mid-side nodes; an open section takes its [restrained warping](https://jcdulas.github.io/O_o_Solver/docs/beam-warping.html). [Plane stress and plane strain](https://jcdulas.github.io/O_o_Solver/docs/plane-elements.html) elements, [axisymmetric solids](https://jcdulas.github.io/O_o_Solver/docs/axisymmetric-elements.html) and a [curved beam](https://jcdulas.github.io/O_o_Solver/docs/curved-beam.html). All in a classic formulation; the shells, solids, rods, tubes, bars and beams also in a [mixed hybrid formulation](https://jcdulas.github.io/O_o_Solver/docs/mixed-hybrid-formulation-spec.html) that stays accurate on coarse and distorted meshes |
| Materials | Isotropic (`IsoMat`), with constants that depend on the temperature of each element (`IsoMatTemperature`); orthotropic and anisotropic for shells (`OrthoMat2D`, `AnisoMat2D`) and solids (`OrthoMat3D`, `AnisoMat3D`) |
| Composites | [Laminated shells](https://jcdulas.github.io/O_o_Solver/docs/composites.html) (`CompProp`) in both formulations: classical lamination theory with the transverse shear of the stack, ply stresses, strains, failure and bond indices (four criteria), ply thicknesses as design variables with their derivatives |
| Design sensitivities | Sizing and shape variables; analytic derivatives of displacements, stresses, mass, natural frequencies, buckling load factors and trim results by the direct method or the adjoint method (the solver takes the one with the fewest solves); Jacobian-vector, vector-Jacobian and Hessian-vector products for external optimizers ([coverage and methods](https://jcdulas.github.io/O_o_Solver/docs/derivatives.html)); thousands of stress and buckling constraints aggregated into one by a Kreisselmeier-Steinhauser function or a p-norm, at one adjoint solve per subcase ([aggregated constraints](https://jcdulas.github.io/O_o_Solver/docs/optimization.html#aggregated-constraints)) |
| Checks of the model | A model that cannot be computed is refused with the card, its ID and the field: a material without stiffness, a four-node shell with a re-entrant corner, an undefined set, an invalid parameter ([input checks](https://jcdulas.github.io/O_o_Solver/docs/static-inputs.html)). Messages tell what makes a result doubtful: a load on a component without stiffness, the deflection of a very slender bar held by the automatic constraint, warped shells, section values that look written in the wrong field, a parameter no analysis reads ([what a run tells](https://jcdulas.github.io/O_o_Solver/docs/comparing-solvers.html#what-a-run-tells)) |
| Quality of the results | Stresses at grid points with their discontinuity between elements, and an estimate of the [error of the mesh](https://jcdulas.github.io/O_o_Solver/docs/grid-point-stresses.html#the-error-of-the-mesh); modal effective masses and grid point weight |
| Strategy for size | A large model is solved by parts on one machine, not distributed over a cluster with MPI: the solver cuts the model into units from the structure of its stiffness matrix (or takes the components of the model), condenses them onto their boundaries side by side on every core, joins them in a small interface problem and recovers the interiors where results are asked. No factor of the whole model, the results of the full model to round-off in statics, Craig-Bampton for modes and buckling, and a cache that condenses again only what changed; asked by the `condensation` setting of an analysis (the full path is the default), from JavaScript, Python and C++ ([large models by condensation](https://jcdulas.github.io/O_o_Solver/docs/condensation.html)) |
| Parallelism | Shared-memory threads on one machine for the assembly, the factorisation, the solves, the eigenvalue solvers, the recovery, the derivatives and the condensation of the components, with the same results on any number of threads ([threads](https://jcdulas.github.io/O_o_Solver/docs/threading.html)) |
| Large models | A supernodal multifrontal LDLᵀ with nested-dissection ordering, AVX2 kernels, and a block Lanczos eigensolver with Sturm checks; multilevel substructuring or a factor in scratch files for the modes of a model whose factor does not fit the memory; every core by default. On a six-core desktop computer, the statics of a shell model of two million degrees of freedom take about 10 s, its first ten modes about a minute ([measured scaling](https://jcdulas.github.io/O_o_Solver/docs/large-models.html)) |
| Memory | Every large array of a run is reserved in a memory budget, and a run that would exceed it stops with a message instead of swapping. `estimate` says before the run how much memory each path needs and whether the run fits: at most 17 % above the smallest memory the runs of the benchmark were measured to pass in, on the full path ([will a run fit the memory?](https://jcdulas.github.io/O_o_Solver/docs/memory-estimate.html)) |
| Interfaces | Python (results as NumPy arrays without copies), JavaScript/WebAssembly (a single-threaded and a shared-memory package), C++20 (vcpkg) |
| Validation | More than 900 validation tests against closed-form solutions and published values, more than 3 000 input combination cases and more than 250 native kernel checks, run by the continuous integration on every change ([testing](https://jcdulas.github.io/O_o_Solver/docs/testing.html)); a published [benchmark comparison](https://jcdulas.github.io/O_o_Solver/docs/structural-benchmark-comparison.html) |

## Measured performance

The full path (the [condensed path](https://jcdulas.github.io/O_o_Solver/docs/condensation.html) has its own
measurements). Measured with the sources that follow oo-solver 0.3.0 on a
desktop computer (Intel Core i5-12400F, 6 cores and 12 threads, 32 GB of memory), on 12 threads, with the time on one
thread in parentheses and the peak memory of the process:

| Model of `ShellQuad4` | Degrees of freedom | Linear statics | Normal modes (first 10) | Buckling (first factor) |
| --- | ---: | --- | --- | --- |
| Square plate | 1 000 008 | 4.4 s (13.8 s), 4.0 GB | 14 s (44 s), 5.6 GB | 16 s (48 s), 5.3 GB |
| Cylinder | 2 003 968 | 10.1 s (34.3 s), 7.8 GB | 52 s (117 s), 9.4 GB | 81 s (206 s), 10.8 GB |
| Wing box | 1 028 400 | 4.3 s (15.2 s), 4.8 GB | 21 s (62 s), 7.0 GB | 32 s (85 s), 6.8 GB |

Every size from 10 000 to 2 000 000 degrees of freedom, a block of solid elements and the check of each run against a
closed-form value are in the [published results](https://jcdulas.github.io/O_o_Solver/docs/benchmarks/scaling/results.html);
the [scaling benchmark](https://jcdulas.github.io/O_o_Solver/docs/benchmarks/scaling/README.html) generates its models
and runs with the packages of PyPI, on any machine. Version 0.8.0 has reduced the memory of the normal modes since these
measurements.

## Install

| Interface | Install |
| --- | --- |
| JavaScript / WebAssembly | Extract the [Model ZIP](https://github.com/jcdulas/O_o_Model/releases/download/v0.7.3/O_o_Model-wasm.zip) and [Solver ZIP](https://github.com/jcdulas/O_o_Solver/releases/download/v0.11.3/O_o_Solver-wasm.zip) into `model/` and `solver/`, respectively, next to your script. Use Node.js 24+ or a browser with Memory64 support. |
| Python | Run `python -m pip install oo-solver==0.11.3` to get the Solver and its `oo-model` dependency. |
| C++20 | Build version 0.11.3 [from the sources](#c-from-the-sources) and link `oos::api`. The [O_o vcpkg registry](https://github.com/jcdulas/O_o_vcpkg) has version 0.2.3, with a [CMake example](https://github.com/jcdulas/O_o_vcpkg/tree/main/examples/rod). |

Each [release](https://github.com/jcdulas/O_o_Solver/releases) also holds `O_o_Solver-wasm-threads.zip`, the
shared-memory WebAssembly package whose analyses run on several threads ([threading guide](https://jcdulas.github.io/O_o_Solver/docs/threading.html)).

Version 0.11.3 takes its models from version 0.7.3 of O_o_Model. The notes of each release say which results change for
existing models and which models are now refused: read them before moving to a new version.

### C++ from the sources

With a C++20 compiler, CMake 3.25 or later and Ninja, install both libraries in one folder (`sdk` here):

```bash
git clone --branch v0.7.3 --depth 1 https://github.com/jcdulas/O_o_Model.git
git clone --branch v0.11.3 --depth 1 https://github.com/jcdulas/O_o_Solver.git
cmake -S O_o_Model -B build/model -G Ninja -DCMAKE_BUILD_TYPE=Release -DOOR_BUILD_TESTS=OFF -DOOR_FORMATS= -DCMAKE_INSTALL_PREFIX="$PWD/sdk"
cmake --build build/model --target install
cmake -S O_o_Solver -B build/solver -G Ninja -DCMAKE_BUILD_TYPE=Release -DOOS_WITH_MODEL=ON -DCMAKE_PREFIX_PATH="$PWD/sdk" -DCMAKE_INSTALL_PREFIX="$PWD/sdk"
cmake --build build/solver --target install
```

Configure the application with `-DCMAKE_PREFIX_PATH` set to that folder, and link the solver in its `CMakeLists.txt`:

```cmake
find_package(oo-solver 0.11.3 CONFIG REQUIRED)
target_link_libraries(my_application PRIVATE oos::api)
```

Applications can link an external optimizer to the [JavaScript, Python or C++ evaluation API](https://jcdulas.github.io/O_o_Solver/docs/optimization.html). The [client benchmark](https://jcdulas.github.io/O_o_Solver/docs/benchmarks/optimizer-api/README.html) exercises all three interfaces on identical inputs.

## Couple an external aerodynamic solver

Couple a structural model to an external aerodynamic solver. Prepare the transfer once per model geometry.

| Operation | JavaScript / WebAssembly | Python | C++20 |
| --- | --- | --- | --- |
| Prepare the coupling | `const t = model.aeroTransfer()` | `t = model.aero_transfer()` | `oos::api::AeroCoupling t(snapshot)` |
| Apply box forces and solve SOL 101 | `const s = t.solveStatic(1, f)` | `s = t.solve_static(1, f)` | `auto s = t.solveStatic(1, f)` |
| Project SOL 103 modes onto boxes | `const m = t.solveModes(2)` | `m = t.solve_modes(2)` | `auto m = t.solveModes(2)` |
| Project new forces onto the retained modes | `m.modalBasis.generalizedLoads(f)` | `m["modal_basis"].generalized_loads(f)` | `m.modalBasis->generalizedLoads(f)` |
| Reuse the SOL 101 preload in SOL 105 | `t.solveBuckling(2, s.preload)` | `t.solve_buckling(2, s["preload"])` | `t.solveBuckling(2, *s.preload)` |

Here `f` contains one signed normal force per box in the order reported by the transfer. The external solver reads the box displacements and slopes after each static solve and controls convergence. SOL 144 provides the built-in trim calculation. The [four-box RBE3 wing example](https://jcdulas.github.io/O_o_Solver/docs/external-aeroelastic-coupling.html) includes complete calls in all three languages, handle lifetimes and numerical results.

## Run linear statics

Build a two-node rod in memory. Its length is 3, its area is 2, and its Young’s modulus is 1000. A force of 10 at the free end gives an axial displacement of `FL/(EA) = 0.015`. All three examples find the displacement by node ID.

**JavaScript / WebAssembly**

```javascript
import { loadOoModel } from "./model/index.js";
import { loadOosSolver } from "./solver/index.js";

const api = await loadOoModel();
const solver = await loadOosSolver();
const deck = api.createModel();
let snapshot;
try {
  deck.setSolution("LinearStatics");
  deck.caseControl.global.set("SinglePointConstrSelection", 1);
  deck.caseControl.global.set("DisplacementOutput", "All");
  deck.caseControl.addSubcase(1, { commands: [{ name: "StaticLoadSelection", value: 2 }] });
  deck.addCard({ type: "Node", fields: [1, null, 0, 0, 0] });
  deck.addCard({ type: "Node", fields: [2, null, 3, 0, 0] });
  deck.addCard({ type: "Rod2", fields: [1, 1, 1, 2] });
  deck.addCard({ type: "RodProp", fields: [1, 1, 2] });
  deck.addCard({ type: "IsoMat", fields: [1, 1000, null, 0.3, 1] });
  deck.addCard({ type: "SinglePointConstrList", fields: [1, 123456, 1] });
  deck.addCard({ type: "SinglePointConstrList", fields: [1, 23456, 2] });
  deck.addCard({ type: "PointForceLoad", fields: [2, 2, 0, 10, 1, 0, 0] });
  deck.applyDefaults();
  snapshot = solver.modelFromReader(api, deck);
  const result = solver.run(snapshot, "statics");
  const u = result.nodalTables.find(table => table.kind === "displacements");
  console.log(u.values[6 * u.ids.indexOf(2)]); // 0.015
} finally {
  snapshot?.delete();
  deck.delete();
}
```

**Python**

```python
from oo_model import create_model
from oo_solver import model_from_reader

deck = create_model()
deck.set_solution("LinearStatics")
deck.set_case_control([
    {"name": "SinglePointConstrSelection", "fields": ["1"]},
    {"name": "DisplacementOutput", "fields": ["All"]},
    {"name": "SubcaseStart", "fields": ["1"]},
    {"name": "StaticLoadSelection", "fields": ["2"]},
])
deck.add_card("Node", [1, None, 0., 0., 0.])
deck.add_card("Node", [2, None, 3., 0., 0.])
deck.add_card("Rod2", [1, 1, 1, 2])
deck.add_card("RodProp", [1, 1, 2.])
deck.add_card("IsoMat", [1, 1000., None, 0.3, 1.])
deck.add_card("SinglePointConstrList", [1, 123456, 1])
deck.add_card("SinglePointConstrList", [1, 23456, 2])
deck.add_card("PointForceLoad", [2, 2, 0, 10., 1., 0., 0.])
deck.apply_defaults()
snapshot = model_from_reader(deck)
result = snapshot.run("statics")
u = next(table for table in result["nodal_tables"] if table["kind"] == "displacements")
print(u["values"][u["ids"].tolist().index(2), 0])  # 0.015
```

**C++20**

```cpp
#include <oor/api/CardEdits.hpp>
#include <oor/api/ControlEdits.hpp>
#include <oos/api/Analyses.hpp>
#include <oos/api/ModelFromDeck.hpp>

#include <cmath>
#include <iostream>

using Field = oor::model::FieldValue;
Field integer(int value) { return {Field::Kind::Integer, value, 0., {}}; }
Field real(double value) { return {Field::Kind::Real, 0, value, {}}; }

int main()
{
    auto deck = oor::api::Deck::createModel();
    oor::api::setSolution(*deck, "LinearStatics");
    const oor::api::ControlRecord controls[] = {
        {"SinglePointConstrSelection", {"1"}}, {"DisplacementOutput", {"All"}},
        {"SubcaseStart", {"1"}}, {"StaticLoadSelection", {"2"}}
    };
    oor::api::setCaseControl(*deck, controls);
    const oor::api::CardInput cards[] = {
        {"Node", {integer(1), {}, real(0), real(0), real(0)}},
        {"Node", {integer(2), {}, real(3), real(0), real(0)}},
        {"Rod2", {integer(1), integer(1), integer(1), integer(2)}},
        {"RodProp", {integer(1), integer(1), real(2)}},
        {"IsoMat", {integer(1), real(1000), {}, real(0.3), real(1)}},
        {"SinglePointConstrList", {integer(1), integer(123456), integer(1)}},
        {"SinglePointConstrList", {integer(1), integer(23456), integer(2)}},
        {"PointForceLoad", {integer(2), integer(2), integer(0), real(10), real(1), real(0), real(0)}}
    };
    oor::api::insertCards(*deck, cards);
    deck->applyDefaults();
    const auto snapshot = oos::api::modelFromDeck(deck);
    const auto result = oos::api::runAnalysis(*snapshot, oos::api::Analysis::Statics, {});
    for (const auto& table : result.tables.nodalTables)
        if (table.kind == "displacements")
            for (std::size_t row = 0; row < table.rowCount(); ++row)
                if (table.ids[row] == 2)
                {
                    const double displacement = table.values[6 * row];
                    std::cout << "Axial displacement at node 2: " << displacement << '\n';
                    return std::abs(displacement - 0.015) < 1e-12 ? 0 : 1;
                }
    std::cerr << "Missing displacement at node 2\n";
    return 1;
}
```

JavaScript transfers typed tables between the Model and Solver WASM memories. Python and C++ transfer Arrow buffers within one process. The result arrays are available to the caller immediately after the solve.

All three interfaces support `statics` (SOL 101), `modes` (SOL 103), `buckling` (SOL 105) and `aeroelastic` (SOL 144). They use the same classic and mixed element kernels.

The three interfaces also offer the condensed path with its automatic units, a condensation cache in memory or in a folder, the condensed path of a design, external units and superelements. The [API reference](https://jcdulas.github.io/O_o_Solver/docs/api.html) describes these advanced analysis settings and the native Python entry points.

## Documentation

[Optimization with JavaScript, Python and C++](https://jcdulas.github.io/O_o_Solver/docs/optimization.html): native design interfaces and derivatives.
[External optimization](https://jcdulas.github.io/O_o_Solver/docs/external-optimization.html): SOL 101, 103, 105 and 144 studies, full-analysis derivatives,
workers and accepted-point archives.
[Bar and beam derivatives](https://jcdulas.github.io/O_o_Solver/docs/beam-derivatives.html): analytic section, material, mass and recovery rates.

**[Read Sphinx documentation](https://jcdulas.github.io/O_o_Solver/)** · [Architecture with diagrams](https://jcdulas.github.io/O_o_Solver/docs/architecture.html) · [Documentation index](https://jcdulas.github.io/O_o_Solver/)

The Documentation workflow publishes the HTML site and provides a downloadable archive.
See [read, download and build instructions](https://jcdulas.github.io/O_o_Solver/docs/documentation.html).

## Shell elements

ShellQuad4 is the four-node shell of [docs/shell-quad4-formulation.md](https://jcdulas.github.io/O_o_Solver/docs/shell-quad4-formulation.html) (directors
at the nodes, enhanced membrane strains and curvatures, transverse shear tied at the mid-sides with its residual
bending flexibility, a stabilised rotation about the normal), and ShellTria3 the same element brought to three nodes
([docs/shell-tria3-formulation.md](https://jcdulas.github.io/O_o_Solver/docs/shell-tria3-formulation.html)), so that two triangles on the grid points of a
quadrilateral behave closely to it; that document gives the measured closeness and its limits. ShellQuad8 and
ShellTria6 are the shells with a director at each node on the quadratic shape functions
([docs/shell-quad8-tria6-formulation.md](https://jcdulas.github.io/O_o_Solver/docs/shell-quad8-tria6-formulation.html)), with the same conventions: the
normals shared at the grid points, the stabilised rotation about the normal, the free thermal dilatation; the
eight-node element with uniform reduced integration, the six-node element with tied transverse shears and membrane
strains. All are written from methods of the open literature, cited in the documents; the choices of this project
are listed in [src/elements/README.md](https://jcdulas.github.io/O_o_Solver/src/elements/README.html).

## Element formulations

Each element card can have several formulations. `ClassicFormulation` is the default for every current
card. A choice applies to all elements of one card type. The model sets it with
`Parameter;ShellQuad4Formulation;ClassicFormulation`, or with a global
`SubcaseParameter;ShellQuad4Formulation;ClassicFormulation` before the first subcase.

A program can override that choice with
`solver.modelFromReader(oor, model, { elementFormulations: { ShellQuad4: "ClassicFormulation" } })`.
In Python and C++, set the per-card choice in the deck before calling `model_from_reader(deck)` or `oos::api::modelFromDeck(deck)`, respectively.
Card names must match `solver.elementFormulations()` exactly. Unknown cards and unavailable formulations
are reported before a calculation. Details: [src/elements/README.md](https://jcdulas.github.io/O_o_Solver/src/elements/README.html).

`MixedHybridFormulation` is chosen for the whole model, never for one card: every shell, line and solid card takes it
together, with `Parameter;ElementFormulation;MixedHybridFormulation` or
`solver.modelFromReader(oor, model, { elementFormulation: "MixedHybridFormulation", formulationGeometry: {...} })`.
In Python use `model_from_reader(deck, formulation="MixedHybridFormulation")` and in C++ use `oos::api::modelFromDeck(deck, {.elementFormulation = "MixedHybridFormulation"})`. Both read geometry declarations from the deck, and take those of the program too (`formulation_geometry`, `DeckOptions::formulationGeometry`).
Its shells and solids read their geometry from the mesh. The model's `ShellNormalAngle` decides where the surface
folds, and the declarations correct it edge by edge (`formulationGeometry`, or the `SurfaceEdge`, `SurfaceFacet` and
`SurfaceLine` cards of the deck: smooth, sharp and raw edges, raw elements, mesh lines); a declaration is mandatory,
and an empty one says that the angle decides every edge. A mesh made on a known geometry can also give the normal of
the surface at its grid points (`formulationGeometry.normals`, or `ShellNormal` cards): optional, and an irregular
mesh of a doubly curved surface is then computed as a regular one; a run whose normals read from the mesh disagree
says so (`normals-read-from-mesh`, or the warning `mesh-coarse-for-curvature` when they disagree by more than a tenth
of a degree), and
[curved shells](https://jcdulas.github.io/O_o_Solver/docs/comparing-solvers.html#curved-shells-the-normals-of-the-surface)
gives the recipe. `Model.surfaceEdges()` gives what was read at every edge. It
takes every path: full, condensed, external units, superelements and the design derivatives.
See [docs/mixed-hybrid-formulation-spec.md](https://jcdulas.github.io/O_o_Solver/docs/mixed-hybrid-formulation-spec.html).

## Layout

| Folder | What |
| --- | --- |
| `include/oos/<module>/`, `src/<module>/` | the library, in modules that each use only the ones before them: `base` → `linalg` → `input` → `elements` → `assembly` → `reduction` → `aero` → `output` → `solutions` → `design` → `api` |
| `python/` | Native Python extension, public package and installed-wheel tests |
| `wasm/` | the WebAssembly module: the embind interface (`src/Bindings.cpp`), the JavaScript wrapper (`js/`), its Node.js test (`test/`) |
| `native/` | the bridge that takes a model from O_o_Model in C++ (`modelFromDeck`) |
| `checks/` | the native checks of the element and linear algebra kernels |
| `cmake/` | compiler warnings, the dense kernel families and the installed CMake package |
| `docs/` | the user guides, the element formulations, the benchmarks and the table package format |

Each module but `api` has a `README.md` in `src/<module>/` that says what it holds and where to start reading.

## Build

For the JavaScript distribution, use the WebAssembly build below. For a Python wheel, see the [native build and installation guide](https://jcdulas.github.io/O_o_Solver/docs/python.html#build-and-publish).

For the shared-memory build, use the `wasm-threads` preset and [threading guide](https://jcdulas.github.io/O_o_Solver/docs/threading.html).

Native (Windows: MSYS2 UCRT64 first on the PATH, `C:\msys64\ucrt64\bin`; Linux: GCC 12 or later):

```bash
cmake --preset release
cmake --build build/release -j
```

The `Native` workflow makes this build with GCC 12 and runs the native checks of the element kernels
(`-DOOS_BUILD_NATIVE_CHECKS=ON`, `build/release/checks/oos_native_checks`).

WebAssembly (64-bit WebAssembly, Memory64: Node.js 24 or a browser that supports it; the Emscripten SDK on the PATH):

```bash
emcmake cmake -S . -B build/wasm -G Ninja -DCMAKE_BUILD_TYPE=Release -DOOS_BUILD_WASM=ON -DOOS_WARNINGS_AS_ERRORS=OFF
cmake --build build/wasm -j
node --test --test-concurrency=1 wasm/test/*.test.mjs      # needs the O_o_Model package built in ../O_o_Model/build/wasm/dist
```

The [fast input combination tests](https://jcdulas.github.io/O_o_Solver/docs/testing.html) enforce a one-second ceiling per case. Use
`node wasm/test/run.mjs` for a compact summary and a JSON timing report.

The package is in `build/wasm/dist` (`oos_solver_core.js`, `.wasm`, `index.js`, `index.d.ts`, `package.json`).
The `WebAssembly` workflow builds it on every push to `main` that changes the sources, runs the test suites and the
[replays of the benchmarks](https://jcdulas.github.io/O_o_Solver/docs/testing.html#replays-of-the-benchmarks) of the
documentation on it (see [continuous integration](https://jcdulas.github.io/O_o_Solver/docs/testing.html#continuous-integration))
and, when they pass, publishes it as
`O_o_Solver-wasm.zip` in two [releases](https://github.com/jcdulas/O_o_Solver/releases): `wasm-latest`, a pre-release
that follows the branch, and one release kept for each version of `wasm/package.json` (`v0.11.3`, ...), made by the
first build of that version and not changed afterwards; the newest of these is the latest release of the repository.
Raise the version in `wasm/package.json` to keep a new one. Each run also keeps the package 90 days as its
`O_o_Solver-wasm` artifact.

The default WebAssembly build runs on its calling thread. The `wasm-threads` variant enables shared-memory
workers through the same C++ thread pool. Both variants factorise with the dense kernels written on the 128-bit vector
instructions of WebAssembly, which give the bits of the portable reference kernels.

## Licence

MIT, see [LICENSE](https://github.com/jcdulas/O_o_Solver/blob/main/LICENSE). The legal choices behind the project are in [LEGAL.md](https://jcdulas.github.io/O_o_Solver/LEGAL.html).
