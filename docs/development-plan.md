---
orphan: true
---

# Development plan: defects to correct and features to add

The defects found in O_o_Solver by comparing it with code_aster and with closed forms in linear statics (SOL 101),
normal modes (SOL 103) and linear buckling (SOL 105), and the features worth adding, in the order proposed to do them.

Status: every item of the two parts is done (December 2026), in the sources that follow version 0.7.0. The sections
from [Basis of the plan](#basis-of-the-plan) on are the proposal as it was written; this first section says what came
out of it.

## What was done

| Item | Result | Checked by |
| --- | --- | --- |
| 1.1 | Not needed: lot 3 was done with it | |
| 1.2 to 1.7 | The messages of [comparing solvers](comparing-solvers.md#what-a-run-tells); the parameter `Bar2TorsionalInertia` gives a `Bar2` the inertia of its section about its axis | [run messages](../wasm/test/cases/run-messages.mjs) |
| 2.1 | An **eight**-point rule with positive weights for the stiffness of the ten-node tetrahedron | Positive eigenvalues up to $\nu = 0.4999$ with curved edges |
| 2.2 | The modal effective masses and the grid point weight in Python | Python smoke tests |
| 3.1 to 3.3 | Every force of the preload in the differential stiffness of bars and beams, in both formulations, with its derivatives | Lateral buckling under a tip force, under a uniform moment and of a right-angle frame within 0.5 % of the closed forms ([preload stiffness](../wasm/test/cases/preload-stiffness.mjs)) |
| 4.1 to 4.3 | The stresses of the integration points in the differential stiffness of shells and solids, with its derivatives | A beam in bending with one element through its depth within 7 % of the critical moment |
| 5.1, 5.2 | Modes and buckling about the state of a static subcase, on both paths ([preloads](preloads.md)) | Strings, beams, plates and columns against closed forms ([prestress](../wasm/test/cases/prestress.mjs)) |
| 5.3 | The load stiffness of the pressures that follow their surface, in buckling and in prestressed modes | A ring under an external pressure: $3EI/R^3$, and $4EI/R^3$ when the pressure keeps its direction |
| 5.4 | The differential stiffness of the offsets of bars and beams under every `OffsetDefinition` | A column loaded through an offset |
| 5.5 | The materials at the temperature of each element | A bar with a temperature gradient |
| 6.1 | Thermal loads of the plane and axisymmetric elements, tractions on the sides of the axisymmetric ones | A thick cylinder ([plane loads](../wasm/test/cases/plane-loads.mjs)) |
| 6.2 | `OrthoMat3D`, in both formulations | Hooke's law ([solid materials](../wasm/test/cases/solid-materials.mjs)) |
| 6.3 | The thermal expansion of the rigid elements, in statics on the full and the condensed paths, in a trim and in a design | A free structure without stress; the condensed path against the full one ([rigid expansion](../wasm/test/cases/rigid-expansion.mjs)) |
| 6.4 | Solids with any of their mid-side nodes | A pulled bar ([transition solids](../wasm/test/cases/transition-solids.mjs)) |
| 6.5 | An [estimate of the mesh error](grid-point-stresses.md#the-error-of-the-mesh) per element and per subcase | The error of the stresses of a thick cylinder |
| 6.6 | Less memory in normal modes and buckling (below) | [Memory estimate benchmark](benchmarks/memory-estimate/results.md) |
| 6.7 | The [warping of `Beam2`](beam-warping.md) | Twist, warping torque and buckling loads of an I section ([beam warping](../wasm/test/cases/beam-warping.mjs)) |

A second round took the points this plan had left open:

| Subject | Result | Checked by |
| --- | --- | --- |
| Softening of a rotating structure | $-\omega^2 M$ across the axis, in prestressed modes and in buckling ([preloads](preloads.md#rotating-structures)) | A mass on a rotating rod, exactly; turning blades ([rotating structures](../wasm/test/cases/rotating-structures.mjs)) |
| Design derivatives of a prestress, of a constant preload and of the load stiffness | The gradients of eigenvalues, load factors and mode shapes ([preloads](preloads.md#in-a-design)) | Differences of whole analyses ([designs of preloaded structures](../wasm/test/cases/design-preloads.mjs)) |
| Expansion of the rigid elements | On every path but superelements, external units and a load basis handed over | As 6.3 |
| Tractions on the edges of the plane elements | `AxisymTractionLoad`, the record of the axisymmetric ones, on their edges ([plane elements](plane-elements.md)) | A pressure around an element of each shape |
| Stresses of the warping of a beam | The bimoment, from which they follow where the sectorial coordinate is known ([beam warping](beam-warping.md#the-stresses-of-the-warping)) | The closed form of a cantilever |
| A compressed factor | Measured, not taken (below) | |

### Where the work departed from the proposal

- **2.1.** The four-point rule is positive, but exact for the degree 2 only, and the patch test of an element with curved
  edges needs the degree 3. The rule taken has eight points of positive weights and that degree.
- **3.1.** The first factor of the 3D frame is 9.02, not the 8.7 of code_aster, whose beams leave the torque of the
  preload out of their differential stiffness. Without that term O_o_Solver gives its value.
- **6.6.** The profile showed that the basis of the eigenvalue solver was held during the factorisation, where nothing
  reads it, and that the store of the eigenvectors was five times too large for ten modes. Both are now held when they
  are used. Ten modes of the plate of a million degrees of freedom take 5.1 GB instead of 6.0 GB on the same machine,
  in the same time, with the same results; the smallest memory they run in went from 5.3 to 4.6 GB (estimates). More
  than half of what is left is the factor itself.
- **A compressed factor.** Each block of 128 × 128 terms below the diagonal of the large panels would be kept as a
  product of low rank, at a tolerance relative to the factor. The ranks measured on the factors of two families:

  | Model | Equations | Factor | Left at $10^{-6}$ | at $10^{-8}$ | at $10^{-10}$ |
  | --- | --- | --- | --- | --- | --- |
  | Curved plate, `ShellQuad4` | 241 200 | 563 MB | 82 % | 87 % | 90 % |
  | Curved plate, `ShellQuad4` | 1 001 232 | 2 743 MB | 74 % | 79 % | 83 % |
  | Cube, `SolidHexa` | 104 544 | 936 MB | 89 % | 95 % | 99 % |

  At $10^{-8}$, with a refinement of the solution to recover the digits lost, a million equations would save 0.6 GB of a
  peak of 5.1 GB. The cost is another factorisation and other solves, and results that are no longer the same to the
  bit. The out-of-core factor and the condensed path already run the models that do not fit, so it was not done. The
  gain grows with the size of the model: to be measured again for models of several million equations.

### Defects found on the way, corrected

- The eigenvalue solver could give a spurious load factor for a buckling problem whose two matrices are indefinite.
- From Python, a material with temperature tables was read without them and without a word. The tables are now read, and
  a model that has them without their data is refused.
- The shape derivatives of `ShellQuad4`, `ShellTria3`, `ShellQuad8` and `ShellTria6` left out the shells around a grid
  point that moves, whose shared normals turn with it: 10 % of the gradient of a displacement on a curved shell.
- In `MixedHybridFormulation`, an edge of shells between two points of one rigid element did not take its thermal
  expansion.

### What changes in the results of existing models

A new minor version is proposed, with this list in its notes:

- buckling factors of models whose bars or beams carry moments, shear forces or torque, or have offsets; of models whose
  shells or solids carry stresses that vary inside an element; and of models under pressure, unless
  `Parameter;FollowerStiffness;No` keeps its direction;
- buckling factors of rotating structures, whose centrifugal forces now grow with the displacements, under the same
  parameter; the load factors of a design problem under pressure, which did not follow it;
- normal modes of a model whose subcase selects a static subcase: its prestress was ignored;
- statics, modes and buckling of the ten-node tetrahedra with curved edges;
- gradients of a design that moves the grid points of curved shells;
- the table of the forces of `Beam2`, which has one more column, `bimoment`, its last;
- `IsoMatTemperature` materials of a structure whose temperature varies: each element takes its own.

### What remains

| Subject | State |
| --- | --- |
| Gyroscopic (Coriolis) forces of a rotating structure | Not taken: they ask for a complex eigenvalue solution |
| Expansion of the rigid elements with superelements, external units or a load basis handed over | Refused with a message |
| Second derivatives under a prestress, a constant preload or a rotation | By differences of gradients |
| Warping stresses among the stresses of a beam | The property does not give the sectorial coordinate of its points |

## Basis of the plan

The comparison ran oo-solver 0.7.0 and code_aster 17.4.0 on the same meshes, with a closed form as the arbiter wherever
one exists. Unless said otherwise, a value below is for `ClassicFormulation`.

What agrees, and needs no work:

| Topic | Result |
| --- | --- |
| Statics of a 3D frame of bars; quadratic solids under gravity, rotation and a thermal gradient, with the coupled mass | $10^{-11}$ to $10^{-12}$ between the two solvers |
| Frequencies of solids with the coupled mass, `SolidHexa` with 8 nodes apart | Four to five identical digits. The `SolidHexa` with 8 nodes is closer to beam theory than that of code_aster (+0.6 % against +20 % on a cantilever) |
| Ply stresses, interlaminar shear stresses, the four failure criteria | Equal to the laminate theory and to the formulas of the criteria |
| `RigidInterpolation`, with weights and rotations | $10^{-14}$ between the two solvers; the exact relation to $10^{-16}$ |
| Glued contact: solids with non-matching meshes, plates glued face to face | Five identical digits (solids with 20 nodes); 0.995 to 1.004 of the composite beam (plates) |
| Fasteners: a lap joint with nine fasteners | The share of each row within 3 points. The elongation differs by 4 to 6 %, 1 % or less once the footprint of the fastener is reduced to a point |
| Modal effective masses | Within 0.06 kg for a structure of 78.8 kg |

Sizes used below: **S**, a local change; **M**, several modules; **L**, a project of its own.

## Part 1: defects

| | Defect | Measured | Message given |
| --- | --- | --- | --- |
| D1 | Buckling of `Bar2` and `Beam2`, in both formulations: the differential stiffness holds the axial force only, without the moments, the shear forces and the Wagner term | Lateral-torsional buckling of a cantilever: no root found, for an exact 2108 N (code_aster 2108 N; the same beam in `ShellQuad4` 2129 N). A 3D frame: first factor 34.9, against 8.7 in code_aster | None |
| D2 | SOL 103 ignores `StaticSubcaseSelection`, the request of a prestress, even when it names a subcase that does not exist | Bar in tension: 11.7 Hz for an exact 23.5 Hz | None |
| D3 | `SolidTetra` with 10 nodes, curved edges and $\nu \ge 0.499$: the five-point rule of the stiffness has a negative weight | Negative eigenvalues on a well supported structure | None in SOL 103; statics stops on a pivot |
| D4 | Buckling of the shells and solids: the differential stiffness takes the stress of the element centre alone | One element through the depth of a beam in bending: 0.64 of the critical load. `SolidHexa` with 20 nodes and full integration: 1.14 on a mesh where its reduced integration gives 1.007 | None |
| D5 | `Bar2` has no torsional inertia about its axis | The torsion mode at 567 Hz does not exist (`Beam2` and `MixedHybridFormulation` have it) | None |
| D6 | Python gives neither the modal effective masses nor the grid point weight, which C++ and JavaScript give | No table in the result | None |
| D7 | `MixedHybridFormulation`: forces at the grid points of solids are concentrated forces, and the run does not say so | Displacement at the loaded grid points up to 1.64 times the exact one (`SolidHexa` with 8 nodes); 1.00001 with a pressure | None (the shells have `point-forces-on-shells`) |
| D8 | The parameter `FollowerStiffness`, `Yes` by default in O_o_Model, is never read | A ring under external pressure buckles at $4EI/R^3$, for an exact $3EI/R^3$ when the pressure follows the wall: 33 % on the unsafe side | None |

The value 8.7 of the 3D frame in D1 has no closed form: it comes from code_aster alone, and is to be confirmed with a
model of shells. The cantilever has one.

### Lot 1: no wrong result without a message

| # | Action | Where | Size |
| --- | --- | --- | --- |
| 1.1 | Warn when bars or beams carry bending or torsion in the preload of a buckling analysis (D1), until lot 3 | `BucklingSolution`, `BeamDifferential` | S |
| 1.2 | Warn when a buckling analysis finds no root | `BucklingSolution` | S |
| 1.3 | Refuse `StaticSubcaseSelection` in SOL 103 (D2), until item 5.1 | `ModesSolution` | S |
| 1.4 | Report an eigenvalue of normal modes that is clearly negative (D3) | `ModesSolution` | S |
| 1.5 | Give the solids of `MixedHybridFormulation` the message of the shells (D7) | `LoadVectorBuilder` | S |
| 1.6 | Say that `Bar2` has no torsional inertia where bars alone hold the torsion (D5) | `ModesSolution` | S |
| 1.7 | Report every selection and parameter given in the model that the analysis does not read (D2, D8) | `RunCatalog` | M |

Item 1.7 treats the common cause: a request the solver does not know is dropped without a word. The list
`IGNORED_PARAMETERS` of `RunCatalog.cpp` is empty today.

Acceptance: each case of the table of defects gives its message, and the sound models of the validation suite give no
new one.

### Lot 2: ten-node tetrahedron and Python results

- **2.1 Four-point rule for the stiffness of the `SolidTetra` with 10 nodes (S, D3).** `SolidIntegrationRules` already
  has this rule, whose weights are all positive. It is exact for a straight element. The recovery of the stresses from
  the points has to be checked, and `ELEMENT_FORMULATION_VERSION` raised. Acceptance: positive eigenvalues up to
  $\nu = 0.4999$ with curved edges; unchanged results with straight edges.
- **2.2 Modal effective masses and grid point weight in Python (S, D6).** Acceptance: the values of the JavaScript
  package.

An independent computation of the curved mesh of D3 confirms the cause: at $\nu = 0.4999$ the lowest eigenvalue of the
stiffness is $-1.75 \times 10^5$ with five points, and $+61$ with four.

### Lot 3: buckling of bars and beams

The most serious defect: it overestimates the strength.

| # | Action | Size |
| --- | --- | --- |
| 3.1 | Add the terms of the moments, of the shear forces and of Wagner to `beamEndDifferentialStiffness` (D1). Sources: the bar of NASTRAN-95 (`mis/dbar.f`), which has them, and the textbooks of matrix structural analysis | M |
| 3.2 | Do the same in the lines of `MixedHybridFormulation` | M |
| 3.3 | Extend the analytic derivatives of `BeamSizing`, which assume a matrix proportional to the axial force | M |

Acceptance:

- lateral-torsional buckling under a tip force (2108 N) and under a uniform moment (3300 N·m) within 1 %;
- unchanged Euler loads;
- a 3D frame against the same frame in shells;
- the derivatives against differences of complete analyses.

Risk: where bars meet at an angle, the moments of the preload turn with the joint, and the plain element matrix does not
keep their equilibrium. The frame tests this point; the treatment is to be chosen from the literature before coding.

### Lot 4: stresses of the integration points in the differential stiffness

| # | Action | Size |
| --- | --- | --- |
| 4.1 | Solids: `buildInitialStressStiffness` takes the stress of each integration point instead of that of the centre (D4) | M |
| 4.2 | Shells: the membrane resultants of each integration point in `addMembraneDifferentialStiffness` (D4) | M |
| 4.3 | The derivatives of both with a design variable and with the preload | M |

`MixedHybridFormulation` does not have this defect: it gives 1.02 to 1.04 on the same meshes.

Why the centre is not enough: in a fully integrated `SolidHexa` with 20 nodes, the shear force read from the centre
stresses is 0.92 of the applied one along the beam, and up to 1.25 of it beside the clamped end.

Acceptance: the beam in bending between 0.95 and 1.06 of the critical load with one element through the depth, and a
`SolidHexa` with 20 nodes that converges as the mesh is refined.

## Part 2: features

### High priority

| # | Feature | Why | What exists already | Size |
| --- | --- | --- | --- | --- |
| 5.1 | Normal modes of a prestressed structure (SOL 103) | Parts in tension, under pressure or in rotation | The preload and the differential stiffness of SOL 105 | M |
| 5.2 | Constant preload and variable load in buckling: $(K + K_d^{const} + \lambda K_d^{var})\,\phi = 0$ | A fixed pressure or temperature, then a load that grows | The same computation as 5.1. `StaticSubcaseSelection` names one subcase today: O_o_Model needs a second selection, with a new data contract | M |
| 5.3 | Load stiffness of a pressure that follows the surface (SOL 105, then 5.1) (D8) | Cylinders and fuselages | The matrices of the mixed shells and solids are written, those of the solids are covered by native checks, and no analysis calls them. The facet receives the displacements of the preload, not its loads | M to L |
| 5.4 | Differential stiffness of bars with offsets under the default `OffsetDefinition` | Stiffened panels | Refused today with a message; `ElemOffsetZ` is the way around | M |
| 5.5 | Temperature-dependent materials at the temperature of each element | Structures with hot zones | The tables are read; one temperature is taken for the whole run | M |

code_aster has 5.1, 5.2 and 5.5. It has no following pressure in its linear buckling either: it takes its nonlinear
analysis for it.

### Medium priority

| # | Feature | Size |
| --- | --- | --- |
| 6.1 | Thermal loads and pressures on the plane and axisymmetric elements | M |
| 6.2 | The orthotropic solid material `OrthoMat3D`, turned into an `AnisoMat3D` | S |
| 6.3 | Thermal expansion of the rigid elements | M |
| 6.4 | Solids with some of their mid-side nodes, for transitions between meshes | M |
| 6.5 | An indicator of the mesh error, from the jumps of stress between elements | M |
| 6.6 | Less memory for normal modes, starting with a profile | M to L |
| 6.7 | Warping of `Beam2` (`warpingPointA`, `warpingPointB`), for open sections, after lot 3 | L |

Item 6.6 comes from this measurement, on a plate of one million degrees of freedom with six cores of the same virtual
machine, code_aster with its faster setting:

| Analysis | O_o_Solver | code_aster |
| --- | --- | --- |
| Statics | 6.5 s, 4.4 GB | 11.7 s, 2.9 GB |
| Ten modes | 20.4 s, 6.5 GB | 56.2 s, 2.5 GB |
| Buckling | 25.7 s, 6.4 GB | 59.4 s, 2.9 GB |

### Left aside for now

Damped and gyroscopic modes, fluid-structure coupling, cyclic symmetry, Fourier harmonics, fracture mechanics and
fatigue: code_aster has them, but each is a large project away from the present use of the solver. Fatigue belongs to a
post-processing tool.

## Proposed order

1. Lots 1 and 2: quick, with little risk.
2. Lot 3, then lot 4. Items 5.1 to 5.4 rest on the differential stiffness, which has to be right first.
3. Items 5.1 and 5.2 together, then 5.4, 5.3 and 5.5.
4. The medium priority items as they are needed. Item 6.2 can be done at any time.

## Rules for every lot

- Each correction comes from mechanics and a published source. No value is tuned to another solver.
- Each lot brings its tests against a closed form, its documentation, and the check of the design derivatives it touches.
- A change of an element matrix raises `ELEMENT_FORMULATION_VERSION`, so that the condensation cache is not reused.
- Both formulations are checked, on the full path and on the condensed path.

## Decisions to take

| # | Question | Proposal |
| --- | --- | --- |
| 1 | Torsional inertia of `Bar2` (D5): change the default or add a parameter? | A parameter, the default unchanged: the present choice follows the convention of the input format |
| 2 | Lots 3 and 4 change buckling factors already published. Which version? | A new minor version, with a note that says which models change |

## What the comparison did not cover

- The fasteners were not compared with a detailed solid model of the joint: code_aster has no fastener element, and the
  joint was built there with springs.
- The buckling time of a block of solids was not compared: code_aster found two of the three roots asked for and stopped.
- SOL 144, the design derivatives and the superelements were outside its scope.
