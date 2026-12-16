# O_o_Solver documentation

O_o_Solver is an open-source linear finite element solver for statics, normal modes, buckling and static aeroelastic trim, with multithreaded sparse direct and eigenvalue solvers and analytic design sensitivities by the direct and adjoint methods, for Python, JavaScript (WebAssembly) and C++20. An application builds a deck with O_o_Model, passes it to the Solver and reads result arrays directly.

**[Published documentation](https://jcdulas.github.io/O_o_Solver/)** · [JavaScript / WASM releases](https://github.com/jcdulas/O_o_Solver/releases) · [Python wheels on PyPI](https://pypi.org/project/oo-solver/) | [C++ packages for vcpkg](https://github.com/jcdulas/O_o_vcpkg)

## At a glance

| Question | Answer |
| --- | --- |
| Performance | Measured and published: on a six-core desktop computer, the statics of a shell model of one million degrees of freedom take about 4.5 s and 4.0 to 4.8 GB, of two million about 10 s and 7.8 to 9.1 GB; the first ten normal modes of one million take 14 to 21 s ([large models](docs/large-models.md), [all results](docs/benchmarks/scaling/results.md)) |
| Large models | Solved by parts on one machine: the solver cuts the model into units from the structure of its stiffness matrix, condenses them onto their boundaries side by side on every core and joins them in a small interface problem; a unit that has not changed is read from a cache. No factor of the whole model, exact in statics, and no MPI by design ([large models by condensation](docs/condensation.md)) |
| Parallelism | The threads of one machine, shared memory, the same results on any number of threads ([threads](docs/threading.md)) |
| Gradients | Analytic, by the direct or the adjoint method, for displacements, stresses, mass, natural frequencies, buckling load factors and trim results; Jacobian-vector, vector-Jacobian and Hessian-vector products ([derivative coverage](docs/derivatives.md)); stress and buckling constraints aggregated by a Kreisselmeier-Steinhauser function or a p-norm ([aggregated constraints](docs/optimization.md#aggregated-constraints)) |
| Validation | More than 900 validation tests against closed-form solutions and published values, run on every change ([testing](docs/testing.md)); a [benchmark comparison](docs/structural-benchmark-comparison.md) of 86 measurements on ten classical problems |

More in the [questions and answers](docs/questions-and-answers.md).

## Start here

- [Getting started](docs/getting-started.md): install the packages and run the same example in JavaScript, Python and C++.
- [JavaScript, Python and C++ analysis examples](docs/python.md) cover modal frequencies and optimization gradients.
- [Project overview](README.md): capabilities, repository layout and build commands.
- [API reference](docs/api.rst): JavaScript, Python and C++ operations, TypeScript declarations and C++ headers.
- [Threads](docs/threading.md): the native thread count, the shared-memory WebAssembly package and browser Workers.
- [Large models by condensation](docs/condensation.md): the strategy for size, a model cut into units by the solver
  and solved by parts on one machine, the units condensed on every core.
- [Large models](docs/large-models.md): the sparse direct and eigenvalue solvers, the settings that matter for size and
  the measured scaling.
- [Will a run fit the memory?](docs/memory-estimate.md): the estimate of the memory of a run before it runs, path by
  path, with its verdict and what to do when the run does not fit.
- [Comparing with another solver](docs/comparing-solvers.md): what to align before reading a difference of results or
  of run time, and what to give the solver, such as the normals of a curved surface the mesh was made on.
- [Stresses at grid points](docs/grid-point-stresses.md): the corner rows of the shells, their stresses at the grid
  points and the discontinuity that tells where a mesh is too coarse.
- [Composites](docs/composites.md): laminated shells, ply results and their design variables.
- [Preloads](docs/preloads.md): buckling, modes of a prestressed structure, a constant preload beside a load that
  grows, pressures that follow the surface.
- [Static aeroelasticity](docs/static-aeroelasticity.md): the trim, its loads, scheduled and redundant control
  surfaces, user-defined aerodynamics of a trim variable, and the divergence dynamic pressures.
- [Couple an external aerodynamic solver](docs/external-aeroelastic-coupling.md) with SOL 101, 103 and 105, or use the built-in SOL 144 trim. The RBE3 wing example gives results for JavaScript, Python and C++.
- [External optimizer API for JavaScript, Python and C++](docs/optimization.md) covers retained points, batched derivatives and CSR callbacks.
- [External optimization](docs/external-optimization.md): SOL 101, 103, 105 and 144 studies, workers and archives.
- [Derivative coverage](docs/derivatives.md): analytic paths, numerical fallbacks and diagnostic reports.
- [Architecture with diagrams](docs/architecture.md): module dependencies, data ownership and execution flow.
- [Module guide](docs/modules.md): implementation structure and detailed technical guides.
- [Download or build the documentation](docs/documentation.md): published site, HTML archives and local builds.

## Detailed guides

- [Scaling benchmark](docs/benchmarks/scaling/README.md): time and memory against model size and thread count, with
  the generated models and the script that measures them.
- [Condensation benchmark](docs/benchmarks/condensation/README.md): the condensed path against the full path on an
  assembly of panels joined by fasteners, and what the solver chooses.
- [Memory estimate benchmark](docs/benchmarks/memory-estimate/README.md): the estimate of the memory of a run beside
  the smallest memory the run was measured to pass in.
- [Structural benchmark comparison](docs/structural-benchmark-comparison.md) compares both formulations across shells, solids, vibration and buckling with analytical targets and published commercial results.
- [Thin-plate bending with solid elements](docs/thin-plate-solid-bending.md) compares element degree, mesh
  distortion and the number of layers against a three-dimensional elasticity solution.
- [Element names](docs/naming.md): shared roots, implementation roles and compatibility.
- [Table packages](docs/table-package.md): model-to-solver data contract.
- [Bar and beam derivatives](docs/beam-derivatives.md): native sizing rates and their solution paths.
- [Four-node shell](docs/shell-quad4-formulation.md), [three-node shell](docs/shell-tria3-formulation.md) and
  [eight-node and six-node shells](docs/shell-quad8-tria6-formulation.md): the formulations of ShellQuad4,
  ShellTria3, ShellQuad8 and ShellTria6.
- [Plane elements](docs/plane-elements.md): the plane stress and plane strain elements of three, four, six and eight
  grids; [axisymmetric elements](docs/axisymmetric-elements.md): the solids of revolution of three, four, six and
  eight grids; [curved beam](docs/curved-beam.md): the circular arc of the flexibility method; [warping of open
  sections](docs/beam-warping.md): the torsion of a `Beam2` whose ends cannot warp.
- [Native element derivative API](docs/element-derivative-api.rst): live C++ contexts and derivative facets.
- [Elements](src/elements/README.md), [assembly](src/assembly/README.md) and [reduction](src/reduction/README.md).
- [Analysis solutions](src/solutions/README.md), [output](src/output/README.md) and [design](src/design/README.md).

## Model and Solver

| Project | Responsibility |
| --- | --- |
| [O_o_Model](https://github.com/jcdulas/O_o_Model/blob/main/index.md) | Model records, model queries and result storage |
| [O_o_Solver](https://github.com/jcdulas/O_o_Solver/blob/main/index.md) | Model snapshots, finite element analyses and result arrays |

JavaScript transfers typed table packages between the two WASM memories. Python and C++ pass Arrow buffers within the same process. The Solver returns arrays of results to the caller.

~~~{toctree}
:hidden:
:maxdepth: 2
:caption: User guide

docs/getting-started
docs/questions-and-answers
docs/python
docs/threading
docs/condensation
docs/large-models
docs/memory-estimate
docs/benchmarks/memory-estimate/README
docs/benchmarks/memory-estimate/results
docs/benchmarks/scaling/README
docs/benchmarks/scaling/results
docs/benchmarks/condensation/README
docs/benchmarks/condensation/results
docs/comparing-solvers
docs/grid-point-stresses
docs/composites
docs/static-inputs
docs/preloads
docs/static-aeroelasticity
docs/external-aeroelastic-coupling
docs/testing
docs/structural-benchmark-comparison
docs/thin-plate-solid-bending
README
docs/table-package
docs/naming
~~~

~~~{toctree}
:hidden:
:maxdepth: 2
:caption: Optimization and derivatives

docs/optimization
docs/benchmarks/optimizer-api/README
docs/external-optimization
docs/derivatives
docs/beam-derivatives
docs/modal-derivatives
docs/coupled-derivatives
~~~

~~~{toctree}
:hidden:
:maxdepth: 2
:caption: Reference and development

docs/api
docs/element-derivative-api
docs/architecture
docs/modules
docs/mixed-hybrid-formulation-spec
docs/shell-quad4-formulation
docs/shell-tria3-formulation
docs/shell-quad8-tria6-formulation
docs/plane-elements
docs/axisymmetric-elements
docs/curved-beam
docs/beam-warping
src/output/sections/README
docs/documentation
LEGAL
~~~
