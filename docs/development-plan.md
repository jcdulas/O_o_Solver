---
orphan: true
---

# Development plan: defects to correct and features to add

The defects found in O_o_Solver by comparing it with code_aster and with closed forms in linear statics (SOL 101),
normal modes (SOL 103) and linear buckling (SOL 105), and the features worth adding, in the order proposed to do them.

Status: proposal of December 2026. Nothing listed here is done yet.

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
