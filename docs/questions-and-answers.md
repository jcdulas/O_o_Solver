# Questions and answers

Short answers to the questions asked most often about O_o_Solver, each with the page that holds the detail: its
published performance figures, how it solves a large model without MPI, whether its gradients use the adjoint method,
how it is validated and where the results of its benchmarks are.

## Are performance figures published?

Yes. The [scaling benchmark](benchmarks/scaling/README.md) measures the wall time and the peak memory of linear
statics, of the first ten normal modes and of the first buckling factor on four models refined from 10 000 to
2 000 000 degrees of freedom, on one thread and on every core. Its [results](benchmarks/scaling/results.md) are
published size by size with their [raw data](benchmarks/scaling/results.json), and [Large models](large-models.md)
comments them.

These tables measure the full path; the condensed path has its own
[measurements](condensation.md#what-it-costs-and-where-it-pays). Measured with the sources that follow oo-solver 0.3.0 on a desktop computer (Intel Core i5-12400F, 6 cores
and 12 threads, 32 GB of memory, Windows 11), on 12 threads, with the time on one thread in parentheses:

| Model of `ShellQuad4` | Degrees of freedom | Linear statics | Normal modes (first 10) | Buckling (first factor) |
| --- | ---: | --- | --- | --- |
| Square plate | 1 000 008 | 4.4 s (13.8 s), 4.0 GB | 14 s (44 s), 5.6 GB | 16 s (48 s), 5.3 GB |
| Cylinder | 2 003 968 | 10.1 s (34.3 s), 7.8 GB | 52 s (117 s), 9.4 GB | 81 s (206 s), 10.8 GB |
| Wing box | 1 028 400 | 4.3 s (15.2 s), 4.8 GB | 21 s (62 s), 7.0 GB | 32 s (85 s), 6.8 GB |

A block of 317 952 degrees of freedom of `SolidHexa` takes 5.1 s in statics (20.2 s on one thread) and 5.3 GB. Every
run of the benchmark is also checked against a closed-form value, so the tables give the accuracy of each model with
its time. The scripts generate their models and use only the packages published on PyPI: anyone can run them again
on another machine.

## How does it solve a very large model? Does it use MPI?

By condensation, on one machine, and without MPI: this is the strategy of the project for size, not a missing
feature. The solver cuts the model into units from the structure of its stiffness matrix (the subtrees of the
elimination tree of a nested dissection that fit a memory bound, two units a thread where the model allows),
condenses them onto their boundaries several at a time on the threads of the machine, solves a small interface
problem that joins them, and recovers the interior of a unit only where results are asked
([large models by condensation](condensation.md)). An analysis takes this path when its settings ask for it
(`condensation`); without them it takes the full path, one factorisation of the whole model:

- a model in one piece is cut as readily as an assembly; the components of the model can be the units instead;
- no factor of the whole model is made: the memory in use is that of the units being condensed and of the interface;
- the method is exact in statics and in trim (the results of the full model to round-off); normal modes and buckling
  use the Craig-Bampton reduction, whose roots approach those of the full model as more modes are kept;
- a unit that has not changed is read from a condensation cache: a reanalysis condenses only what changed;
- the memory plan of the run is made before any work, and the run chooses what to keep in memory within its budget;
- it is asked the same way from JavaScript, Python and C++.

It pays when the factor of the whole model does not fit the memory and when results are asked on a part of the
model: on an assembly of a million degrees of freedom with 36 load cases and the displacements of one panel asked,
the condensed path takes the time of the full path (11.4 s for 11.8 s) and a third less memory (3.8 GiB for
5.6 GiB). With results asked everywhere on a model whose factor fits the memory, the full path is 1.2 to 1.6 times
faster. `condensation: "automatic"` leaves the choice to the solver, which says what it took and why
([what it costs](condensation.md#what-it-costs-and-where-it-pays),
[condensation benchmark](benchmarks/condensation/results.md)).

A solver that distributes one factorisation over a cluster with MPI and this one do not divide the work the same way:
compare them on the same structure and the same results, with the machine each one needs.

## Can I know whether a run fits the memory before running it?

Yes. `estimate` takes the arguments of a run and answers without running it: it builds the model of the analysis and
analyses its factorisations symbolically, assembles and factorises nothing, and gives the smallest memory each path
needs (the full path, and in statics the condensed path), whether the run fits the memory it may use, and what to do
when it does not, such as the path or the memory mode that fits. It takes the time of the first stage of a run. Its
estimates are published beside the smallest memory the same runs were measured to pass in
([will a run fit the memory?](memory-estimate.md)).

## Does it run in parallel?

It runs on the threads of one machine, with shared memory.

- The assembly, the sparse factorisation, the solves, the eigenvalue solvers, the recovery of the results and the
  design derivatives all run on a thread pool ([threads](threading.md)).
- An analysis run from Python or C++ uses every core by default; `threads` asks for another count.
- JavaScript has two WebAssembly packages: one that runs on its calling thread, one that runs on shared-memory
  workers.
- The results are the same on any number of threads.
- On 12 threads of the machine above, a static analysis of one to two million degrees of freedom runs 3.2 to 3.8
  times faster than on one thread, an eigenvalue analysis of a million 2.5 to 3.8 times.
- On the condensed path the units are condensed side by side, one thread each, a large one on every thread.

For a model whose factor does not fit the memory, the solver cuts it into units and condenses them
([large models by condensation](condensation.md)), and normal modes and buckling have two other eigenvalue solvers:
multilevel substructuring, and the Lanczos solver with its factor in scratch files ([large models](large-models.md)).

## Are the gradients computed by the adjoint method?

Yes. The design sensitivities are solved by the direct method or by the adjoint method, on the factor the analysis
already has ([derivative coverage](derivatives.md#direct-and-adjoint-methods)):

- **direct method**: one solve per design variable;
- **adjoint method**: one solve per response, whatever the number of design variables;
- **chained adjoint**: one solve per response that is an equation of other responses;
- by default the solver counts the solves of each and takes the fewest.

Thousands of stress or buckling constraints become one with an
[aggregate](optimization.md#aggregated-constraints): a Kreisselmeier-Steinhauser function or a p-norm of every item
of a response, a built-in function of the `DesignRespCombined` card, whose gradient is one chained adjoint solve per subcase.

`vjp` (a vector-Jacobian product, the reverse mode an external optimizer asks for) takes one adjoint solve per
weighted sum of responses, `jvp` (a Jacobian-vector product) one direct solve per direction
([optimization API](optimization.md#derivative-interfaces)).

The eigenvalue responses have analytic derivatives too:

- **natural frequencies and eigenvalues of normal modes**: from the mode itself, with no further solve;
- **buckling load factors**: from the buckling mode, with the sensitivity of the preload solved by the direct or the
  adjoint method;
- **displacements, forces, stresses and strains of a selected mode**: by an adjoint solve on a bordered system of
  that mode ([modal derivatives](modal-derivatives.md));
- **static aeroelastic trim**: trim variables, stability coefficients and structural fields
  ([coupled derivatives](coupled-derivatives.md)).

Hessian-vector products are available for the four analyses. The report of every gradient says which parts were
analytic and which were differenced.

## How is it validated? What are the results compared with?

- More than 900 validation tests against closed-form solutions and published values, more than 3 000 input
  combination cases and more than 250 native checks of the element and linear algebra kernels, run by the continuous
  integration on every change ([testing](testing.md)).
- The [structural benchmark comparison](structural-benchmark-comparison.md) runs ten classical problems (curved
  shells, solids, a vibration and a buckling problem) on 41 meshes with both element formulations: 86 measurements,
  each against its analytical target and beside the values that commercial solvers publish in their verification
  manuals.
- The [thin-plate study](thin-plate-solid-bending.md) compares solid elements with a three-dimensional elasticity
  solution.
- The derivatives are checked against differences of complete analyses, and the direct and adjoint methods against
  each other ([testing](testing.md#derivative-checks)).

The references are closed-form solutions and published values. The project runs no other solver: a comparison with
one is made by its user, and [comparing with another solver](comparing-solvers.md) lists what to align first.

## Where are the results and the files to reproduce them?

| Results | Page | Files |
| --- | --- | --- |
| Time and memory against size and threads | [Solver scaling](benchmarks/scaling/results.md) | [raw data](benchmarks/scaling/results.json), [models](benchmarks/scaling/models.py), [runner](benchmarks/scaling/run.py) |
| The condensed path against the full path on an assembly | [Condensation benchmark](benchmarks/condensation/results.md) | [raw data](benchmarks/condensation/results.json), [model](benchmarks/condensation/models.py), [runner](benchmarks/condensation/run.py) |
| Accuracy on classical problems | [Structural benchmark comparison](structural-benchmark-comparison.md) | the model files, the numerical results and the replay script are downloaded from that page; every build replays them ([testing](testing.md#replays-of-the-benchmarks)) |
| Solid elements in thin-plate bending | [Thin-plate bending with solid elements](thin-plate-solid-bending.md) | the model files, the results and the replay script are downloaded from that page; every build replays them ([testing](testing.md#replays-of-the-benchmarks)) |
| The same optimization run from the three interfaces | [Optimizer API benchmark](benchmarks/optimizer-api/README.md) | its scripts are in that folder |

## The mesh was made on a CAD geometry or from an equation. Can the solver use it?

Yes, through the normals. The shells of `MixedHybridFormulation` compute on a smooth surface that the solver reads
from the grid points; that reading is exact on planes, spheres and cylinders and approximate elsewhere, most of all
on irregular meshes. A program that has the geometry gives the normal of the surface at the grid points
(`formulationGeometry.normals`, `formulation_geometry` in Python, `ShellNormal` records in a model file), and the
solver computes on these normals. On irregular meshes of a torus and of a doubly sinusoidal surface the
displacements are then 10 to 50 times nearer to those of a fine mesh. The normals are optional, and the classic
shells take the same records as their directors.
A run whose normals read from the mesh disagree says so (the information `normals-read-from-mesh`).
[Comparing with another solver](comparing-solvers.md#curved-shells-the-normals-of-the-surface) says when the normals
change the results (distorted meshes of doubly curved surfaces) and when they do not (plates, spheres, cylinders), how
to compute them and what to avoid, with an [example](examples/declared_normals.py);
[getting started](getting-started.md) shows the three forms, and section 4.4 of the
[specification](mixed-hybrid-formulation-spec.md) gives the rules and the measures.

## Which analyses, elements and interfaces does it have?

Linear statics, normal modes, linear buckling and static aeroelastic trim; shells, solids, bars, beams, springs,
fasteners, rigid and interpolation elements, laminated composites; Python, JavaScript (WebAssembly, in a browser or
Node.js) and C++20. The [project overview](../README.md) lists them, and [getting started](getting-started.md) runs
the same example in the three languages.

## What is the status of the project?

O_o_Solver is open source under the MIT licence. Its versions are numbered 0.x and its Python package is
classified as beta: a new version may change results, and its release notes say which. Each version is published as
[a release on GitHub](https://github.com/jcdulas/O_o_Solver/releases) (the WebAssembly packages) and as
[`oo-solver` on PyPI](https://pypi.org/project/oo-solver/) (wheels for Linux and Windows, Python 3.10 to 3.14).
The C++ library is built [from the sources](../README.md#c-from-the-sources); a
[vcpkg registry](https://github.com/jcdulas/O_o_vcpkg) has its version 0.2.3. The sources, the tests and the
benchmark files are in the [repository](https://github.com/jcdulas/O_o_Solver).
