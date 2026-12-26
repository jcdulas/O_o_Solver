# Mixed hybrid element formulation: implementation specification

Status: accepted, 15 November 2026, implemented on the branch `mixed-hybrid-formulation`. The owner's decisions are
recorded in section 15.

This document specifies how to add a second formulation of the shell, line and solid cards to O_o_Solver, ported
from a reference implementation in Rust. It says what the formulation computes, what the solver must gain to carry
it (unknowns that do not belong to grid points), how each card, load, support and output maps onto it, how the port
is verified, and in which order to build it.

## 1. Scope

### 1.1 What is added

A formulation named `MixedHybridFormulation` (section 15, decision 1), for these cards:

| Group | Cards |
|---|---|
| shells | `ShellQuad4`, `ShellTria3`; `ShellQuad4Drilling`, `ShellTria3Drilling` (the same element: this formulation has no drilling rotation); `ShellQuad8`, `ShellTria6` (their corners make the element, each mid-side node given fixes the curve of its edge: section 4.1) |
| line elements | `Rod2`, `Rod2InlineSection`, `Tube2`, `Bar2`, `Beam2` |
| solids | `SolidTetra`, `SolidPyramid`, `SolidPenta`, `SolidHexa`, each with or without its mid-side nodes |

The three groups are one formulation: a line element on an edge of shells takes its displacement from them, and a
solid that shares an edge or a face with a shell or a line follows it there. The formulation is chosen for the whole
model by one switch (section 4.5): every card of the table then takes it together.

While the switch is on, the cards not listed keep their own formulation and connect to the new elements through the
grid points (section 5.4): the springs, bushings, gaps and masses. The fasteners, welds and glued contacts that pierce
an element of the new formulation use its point interpolation facet (section 5.10). `ShearPanel4` has no counterpart
and is refused (`unsupported-card`).

### 1.2 Analyses

| Analysis | Phase (section 14) |
|---|---|
| SOL 101, full path | 2 (shells), 4 (lines), 5 (solids) |
| SOL 103, full path | 3 |
| SOL 105, full path | 3 |
| SOL 144, and inertia relief in SOL 101 | 3 |
| condensed path, components and superelements | 6 |
| design points, sensitivities and optimization | 6 |

### 1.3 Not in scope

- The nonlinear statics of the reference (incremental loading, large rotations). Only its second variation is used,
  as the differential stiffness of SOL 105.
- The other shell element of the reference crate (its covariant element), and that crate's own analysis, solver and
  storage.
- Any change to what `ClassicFormulation` computes: a model that selects no card in the new formulation runs exactly
  the code it runs today, bit for bit (section 13.5).

## 2. Reference implementation

The formulation exists and is validated in the Rust crate `covquad` (repository `ElementsFormulation`, private). The
port reproduces its mathematics; it is verified by the analytic checks of section 13, not by a comparison number by
number (section 15, decision 9).

The reference is the crate at commit `9f55f0b` (15 November 2026, branch `main`), the first that holds the solids of
every shape (document 35 of the crate). A later commit of the crate becomes the reference only when this line is
changed.

| Reference file | What it holds | Document of the crate |
|---|---|---|
| `src/tdnns/space.rs` | reference spaces of the shell (displacement, shear, edge rotation, moments, Regge membrane strains), dual bases, tables per shape and degree | 34, section 4 |
| `src/tdnns/element.rs` | geometry of a shell element (rational map and its derivatives), section law, linear element, loads, resultants | 34, sections 2 to 4, 6 |
| `src/tdnns/nonlinear.rs` | value-gradient-Hessian scalar, nonlinear strain measures, second variation (geometric stiffness) | 34, sections 2.5, 7 |
| `src/tdnns/line.rs` | line elements on shell edges and alone: kinematics, mixed hybrid core, section state | 34, section 8.1 |
| `src/volume.rs` | solid kernel of every shape: spaces, face and edge functions, element functions, stiffness, mass, interior fields, stresses, geometric stiffness | 35, and 28 |
| `src/tdnns/solid.rs` | solids in the analysis: edges and faces, skin, mid-side nodes, ties with shells and lines, supports, loads, load stiffness of following pressures | 35, 34 section 8.2 |
| `src/tdnns/analysis.rs` | numbering, supports, ties, loads, condensation of the interior, static, modal and buckling solutions, inertia relief | 34 |
| `src/model.rs` (`Topology`, `Reconstruction`), `src/surface.rs` | reading of the shell surface from the mesh: edge curves, rational patches, normals at the grid points | 25, 26, 34 section 9 |
| `src/section.rs`, `src/line.rs` (`LineSection`) | section laws of shells (A, B, D, transverse shear, thermal, plies) and line elements | 32, 27 |
| `src/analysis.rs` (`solid_skin`, `edge_held`) | skin of the solids, supports read along edges | 28, 34 section 5 |

The documents of the crate are the derivations and the measurements; this document does not repeat them. Read
document 34 (shells and lines) and document 35 (solids) before starting.

Rules of this repository that apply to the port (CLAUDE.md, LEGAL.md): neutral card names everywhere; the methods
cited by their publications (section 16), never by a program that implements them; English; plain C++20 readable by
an intermediate developer; the module layering.

## 3. The formulation in brief

k is the polynomial degree of the shell displacement: 4 (the lowest degree that passes the validation of the
reference), or the 2 or 3 the model parameter `MixedHybridDegree` gives, or the degree chosen for each shell
when it is `Auto` (section 3.1; section 15, decision 7), p = k − 1. The counts of this document are those of k = 4. A
quadrature has at most 2k + 4 Gauss points per direction in a shell element and on its edges (the rule of the
reference; the matrices of each shell are integrated on the rule its shape needs, section 6), and d + 4 in a solid (d
the degree of its stresses). The integrands of an element that is not affine are rational: these rules converge on
them exponentially.

### 3.1 Shells

The shell of Neunteufel and Schöberl in its TDNNS form [1-3, 6]. The displacement u is continuous (H1). The
transverse shear γ is a tangent field with tangential continuity. The bending moments m lie in the
Hellan-Herrmann-Johnson space, are normal-normal continuous and are eliminated in each element. The rotation about
each edge is the hybrid unknown. The membrane strains are interpolated in the Regge space, which removes membrane
locking.

| Unknown | Triangle | Quadrilateral | Shared |
|---|---|---|---|
| u, three components | P_k / W | Q_k / W | grid values, edge moments 3 (k − 1) per edge, interior |
| γ | P_p² | Q_(p,p+1) × Q_(p+1,p) | k per edge (shared between two elements, held at junctions), interior |
| edge rotation a | P_p per edge | P_p per edge | k per edge, one value for all the elements of the edge |
| m | P_p symmetric | quadrilateral HHJ space | eliminated in the element |
| membrane strain | P_p symmetric | Regge space of the quadrilateral | interpolated, no unknown |

- Geometry: the surface of an element is a rational patch X = N / W read from the mesh (section 4.4). W is 1 at the
  corners; on an edge, W is the denominator of that edge's conic, the same from both elements. The displacement is
  P / W with P in Q_k or P_k (rational isoparametric). Cylinders and spheres meshed along their parallels and
  meridians are then exact, and rigid motions are in the space.
- Constant states: on an element that is not affine, the three reference constants of the Regge and HHJ spaces are
  replaced by the constant states of a frame of the element. The frame is carried by minimal rotation (document 34,
  section 4.3); without this the patch tests fail on distorted elements.
- Element stiffness: K = K_0 + (G + C)ᵀ M_σ⁻¹ (G + C), with M_σ the compliance on the moment space, G the hybrid
  pairing of the moments with the curvature, and C the membrane-bending coupling, partially mixed (document 34,
  section 3.2). M_σ is equilibrated and factorised: K = Yᵀ Y with Y = L⁻¹ S (G + C). A section that couples
  membrane and bending adds the remainder of its coupling (section 3.8; not in the reference).
- Joints: at an edge of one element γ · t is free unless supported. At an edge of two elements,
  γ_L · t_L + γ_R · t_R = 0. At an edge of three or more elements, γ · t = 0 for each. These rules do not depend on
  the orientation of the elements.
- Sections without transverse shear flexibility (the third material blank): γ = 0 exactly (the HHJ plate), no
  penalty.
- Offsets: the unknowns stay on the surface of the grid points; the section acts on the strains of the offset
  surface, read with the kinematics of the parallel surfaces (section 3.7; not in the reference).
- Mass: ½ ∫ (I0 |u̇|² + 2 I1 u̇ · β̇ + I2 |β̇|²) dA, consistent.
- Degrees of the shells: every shell has the degree of the model, or its own when `MixedHybridDegree` is `Auto`
  (`ShellDegreeChoice`). Auto starts at degree 3. Let h be the square root of the affine area, s the maximum normal departure,
  and t the minimum corner thickness. A cell with h > 4t and s > t/64 takes degree 4 on the exterior outline.
  A relative departure above 0.20 triggers enrichment on every cell (it was 0.05 on the cells that are not thin and
  curved until the measures below). A cell with s > t always takes degree 4. These dimensionless cutoffs set the
  layout, in one solve. Measured against 16 × 16 regular quadrilaterals of degree 4, on 8 × 8 cells: the row of thin
  curved cells along the outline (30 triangles of 128) takes the error of the pinched cylinder from 3.2 % at degree 3
  to 0.85 %, against 0.82 % with every cell at degree 4, and that of the roof of Scordelis and Lo with transverse
  shear from 0.26 % to 0.18 %, against 0.17 %; on the pinched hemisphere (s > t) nearly every cell takes degree 4,
  which the 0.23 % of degree 3 against 0.04 % justify. A moderate distortion predicts little: with the grid points
  moved by 0.3 of a cell, the membrane of Cook is off by 0.068 % at degree 3 and 0.026 % at degree 4, and by 0.070 %
  with the 35 cells of 64 that a limit of 0.10 would enrich; a clamped plate and the twisted beam are within
  0.011 % at degree 3, where the limit of 0.05 put 52 and 58 cells of 64 at degree 4.
  A cell with transverse shear also takes degree 4 along a side of the outline that carries an **edge layer**: a
  side whose grid points hold no rotation in any constraint of the model (a soft support, which holds the deflection
  alone, or a free side), when the cell is larger than the layer, which is one thickness wide (√area above 1.5
  thicknesses for a quadrilateral, 0.6 for a triangle). A side whose two grid points hold a rotation is hard
  supported, clamped or on a symmetry plane and has no layer; the constraints are read whatever set a subcase
  selects, since the degrees are chosen once for the model. Measured on a square plate under pressure, softly
  supported, against cells of degree 4 with a row one thickness wide along the sides, at a thickness of a twentieth
  of the side: 8 × 8 quadrilaterals are off by 0.26 % at degree 3, 0.042 % at degree 4 and 0.042 % with the 28
  cells of the outline at degree 4; 8 × 8 triangles by 0.63 %, 0.15 % and 0.15 %. On free sides the same, on errors
  of 0.01 to 0.05 %; on the membrane of Cook, whose three free sides take the row, 8 × 8 quadrilaterals go from
  0.051 % to 0.020 % against 0.019 % at degree 4. With hard supports every degree is exact to 1e-5 and no cell is
  enriched. At a thickness of a hundredth of the side the row gives the result of degree 4 too, but neither
  resolves the layer (0.39 % left on 8 × 8 quadrilaterals): the row of elements one thickness wide of section 3.6
  remains the answer there, and `edge-layer-not-resolved` says so. The outline includes cuts along symmetry planes. Shape alone cannot bound displacement or stress error. The departure
  is the largest sampled distance between the surface and that map, over the square root of the area
  (zero for a flat parallelogram and for a flat triangle, about an eighth of the angle of an arc). One construction
  gives every configuration of degrees: an element has a degree k for its inside and the degree n_e ≤ k of each of its
  edges (the lowest of those of its shells), and with n_e = k on every edge it is the element of degree k. What an
  edge of a lower degree takes out of the element is a bundle for each order between n_e and k: the displacement (3
  functions), the shear and the rotation of the edge, two moments and two membrane strains, the same on both
  sides, so that the unknowns of the edge are shared one for one and no constraint is needed between the shells. The
  moments left are those that do no work on the functions of the displacement and of the rotation taken out
  (`momentTransitionSpace`): without this condition they would outnumber the deflections and the element would be too
  stiff in bending. The membrane space retains the interpolated strains of the admissible displacements and the
  complement orthogonal to the strains of the full displacement space. Its interpolation functionals annihilate the
  strain directions of the removed edge functions (`membraneTransition`). This construction uses only the interior
  and edge degrees for every shape, curvature and thickness. The constant states, rigid motions and strains of
  quadratic displacements stay exact on a flat element. The shells that share an edge with solids keep the degree of the model: the ties of
  section 3.4 read as many functions on the edge of the shell as on that of the solid. The lines on an edge of the
  shells take the degree of the edge. Solids and lines alone have the degree of the model.
- With the model parameter `MixedHybridDegreeAdaptation` set to `Yes` (`No` by default), Auto also adapts the
  degrees to the loads in full linear statics, at the price of a second solve: on a small model that costs more than
  a uniform degree 4 (the roof of Scordelis and Lo in 32 triangles on twelve threads: 45 ms with it, 19 ms without,
  23 ms at degree 4 and 14 ms at degree 3), so that it is asked, not assumed. It then tests the loaded solution on every edge still at degree 3.
  On each side it projects the difference between the kinematic and hybrid rotations on Legendre modes 0 through 3
  using five Gauss points and the rational edge measure. Mode 3 probes the additional quartic rotation. On a
  smooth interior edge without a stiffener it also sums the membrane work of the two sides on the added
  displacement trace (1 - z^2)(5z^2 - 1)/W, with z in [-1,1]. Each load case scales the angular defect by its
  kinematic scale and the force defect by its membrane force scale. The larger ratio ranks each edge. Both
  incident cells are marked for the highest scores carrying half the sum of squares, including ties. Scores
  below the relative noise floor of 1e-6 are discarded.
  For cubic shear-flexible shells the solver also tests director equilibrium inside the cell on the pilot surface.
  The two triangular and eight quadrilateral test fields belong to the quartic element's shear space and vanish on
  every side. Their residual is the applied director work minus the work of the recovered bending moments on the
  covariant symmetric gradient and the transverse shear forces on the director. Thermal moments and the first and
  second mass moments under affine acceleration enter this balance. The work of the local correction is
  `rᵀ K⁻¹ r`, with the bending and shear stiffness integrated on these modes. Cells carrying half the correction
  work above the numerical floor are marked, including ties. The union with the edge marks over the requested cases
  gives one final layout. Kirchhoff and membrane-only cells use the trace checks. Inertia relief uses the trace checks,
  and combined cases inherit the interior marks of their constituent solves. When a degree changes the solver releases
  the pilot and solves again. These indicators rank cells for enrichment. Their values give no bound on a point result.
  The full static result lists the final degree-4 element IDs in `selectedQuarticShells`. Analyses that need a fixed
  layout use the geometric selection, including normal modes, buckling, trim, condensed statics, and
  statics with external units or superelements.
  On the regular 8 x 8 Scordelis-Lo quarter roof, the cubic, Auto and quartic sags are 0.30126215, 0.30152496
  and 0.30152544. Auto starts with 28 quartic cells, adds six after the pilot solve and uses 4,590 equations.
  The bending moment difference against the uniform quartic centre and corner rows is 0.155%.
  On the 8 x 8 pinched hemisphere with a hole, geometry selects degree 4 throughout and Auto takes one solve.
  Both cases are in `wasm/test/validation/shell-statics.test.mjs`.
- Geometric stiffness: the second variation of the nonlinear energy at u = 0 with the stresses of the preload. It
  includes the membrane forces, the moments in the elements and the moments at the kinks (folds), the bending and the
  kinks measured with the director of the shell (section 9).

### 3.2 Line elements

Document 34, section 8.1.

- On an edge of shells, a line element has no displacement of its own. Its axis is the trace of the first shell of
  the edge, and its rotation is θ = a_T t + t × du/ds (the edge rotation of the shells, and the slope of the trace).
- Alone on an edge (no shell has it), the line carries the unknowns of that edge. Its displacement is linear between
  its two grid points plus k − 1 functions s (1 − s) P_l(2s − 1) per component. Its twist ψ is a polynomial of degree
  p (k unknowns).
- The moments of the line are a vector polynomial of degree k, eliminated on the edge. At each end, the rotation Λ of
  the lines at the grid point is the hybrid unknown; these are the rotation components of the grid point
  (section 5.4).
- Shear flexibility enters through the complementary energy of V = t × dM/ds. In each bending plane a
  positive shear factor gives compliance 1/(kGA). An omitted or zero factor gives exactly zero shear
  compliance. The section still carries shear force in equilibrium and retains its rotary inertia in
  dynamics. The axial strain stays primal.
- The edge moment is transported to the section axis using the full force resultant. For an offset **o**, the
  section moment is **M** − **o** × (**N** + **V**), where **N** is the axial force vector. The neutral-axis offset
  remains part of the axial and bending section law. The axis length per unit edge length is μ = |t + do/ds|.
  The section axes follow the tangent of the displaced axis. Axial, shear, bending and torsional compliance
  use the force and moment resolved in that frame. Material mass follows the neutral axis, and the
  station-dependent non-structural mass follows its own centre of gravity.
- For a shear-flexible or eccentric beam, the section rotation interpolates the hybrid end rotations and the
  integral of the recovered section curvature between them. The same rotation drives rotary inertia, translation
  of eccentric mass, and the virtual work of applied couples and offset line loads. The geometric stiffness uses
  the recovered axial force, and the moments and the shear forces of the preload on the rotations of the section
  (lateral buckling): the second-order work of a moment **M** on a rotation **θ** that varies along the axis is
  −½ **M** · (**θ** × d**θ**/ds), that of a shear force **V** across the tangent **t** is −½ (**θ** · **V**)(**θ** · **t**).
  A rotation vector gives both, so that lines meeting at an angle share it.

### 3.3 Solids

Document 35, and document 28 for the principle.

- The six stress components are unknowns of the element, of degree d = 4 in the space of the shape. They are put in
  equilibrium weakly against interior fields (bubbles) and eliminated (hybrid stress element in the sense of Pian [8]).
- The displacement of the boundary has degree 4. It is carried by three translations per grid point and by functions
  shared on edges and faces, written from the grid point IDs so that every element of an edge or face sees the same
  functions.

| Shape | Space of degree n | Bubble factor | Boundary fields, n = 4 |
|---|---|---|---|
| tetrahedron | P_n | 256 L0 L1 L2 L3 | 102 |
| pyramid | rational space of Bergot, Cohen and Duruflé [7] | 4 q² (1 − a²)(1 − b²)(1 + z) | 150 |
| pentahedron | P_n(triangle) ⊗ P_n(z) | 27 L0 L1 L2 (1 − z²) | 198 |
| hexahedron | Q_n | (1 − x²)(1 − y²)(1 − z²) | 294 |

- Every space has P_n on its triangular faces and Q_n on its quadrilateral faces: two elements of any shapes that
  share a face are conforming there.
- Functions of an element: the functions of its space whose traces are the face functions, taken level by level
  (each in the smallest space holding its traces, of least norm there; document 35, section 3.2). This makes a
  straight element exactly the map of its corner grid points.
- Modal analyses: each element keeps three interior fields as unknowns, the answer of its interior to a uniform
  acceleration (document 28, section 3.5). Static and buckling analyses do not have them.
- Geometric stiffness: ∫ σ : ∇u ∇v on the boundary fields with the bubbles eliminated.

### 3.4 Ties

Where the groups meet, some unknowns follow others (document 34, section 8.2; document 35, section 3.5). A tie is a
linear relation: dependent unknown = combination of independent unknowns.

1. An edge of the solids that is an edge of shells: its functions follow the trace of the shell, by the L2 projection
   of that trace less the linear part of its two grid points. Where none of the shells of the edge lies on a face of
   the solids (a plate that continues the solids, a fin that stands on them), the trace of the shell is instead that
   of the mean of the skin of the solids over the thickness of the shell (below).
2. A face of the solids covered by a shell (a triangle, a quadrilateral, or half of a quadrilateral whose diagonal is
   an edge of the solids): its functions follow the displacement of the shell, by the same projection less what the
   grid points and the edges carry.
3. A line alone on an edge of the solids: its displacement functions follow those of the solid edge.
4. The rotation about an edge of shells or of lines alone that solids have, where a shell of the edge does not lie
   on a face of the solids (a fin standing on a block, a beam along its edge): the edge rotation unknowns follow the
   rotation of the fibre of that shell read on the skin of the solids over its thickness (below); for the lines
   alone, and where the skin does not hold the fibre, half the curl of the solids, averaged over the solids of the
   edge.
5. At a grid point of line elements, the rotation of the lines in a direction where they have no stiffness (a rod; a
   bar bending in one plane) is written on the other components.
6. A line alone that ends at a grid point of shells where no line lies on a shell edge: its rotation Λ is the mean
   rotation of the shells at their corners there.

A line alone that ends at a single grid point of a solid is pinned there: its Λ is its own.

**A shell on solids, over its thickness** (not in the reference, whose solids "are not told the thickness of the
shell": its tie 1 takes the trace of the solids on the line of the edge and its tie 4 their mean rotation there, so
that the force and the moment of the shell enter the solids as a force and a couple on a line, under which a
continuum gives way the more the finer its mesh: section 12). At each point X(s) of the edge the fibre of the shell is
the segment X + z n, n the normal of the shell and z from z0 − h / 2 to z0 + h / 2 (h the thickness, z0 the offset of
the section). The displacement u of the skin of the solids is read along it: each point is placed on the face of the
skin that holds it (the point of the face closest to it, within 1e-6 h), and the fibre is cut where it crosses the
sides of the faces, each piece taking a five-point Gauss rule, so that the integrals below are those of the skin
itself, a polynomial on each face. Then:

- tie 4: θ · t = ∫ (z − z̄) u · (t × n) dz / ∫ (z − z̄)² dz, the least squares slope of the displacement across the
  fibre (a rotation ω moves the fibre by z ω × n, and (ω × n) · (t × n) = ω · t). It is the moment of the
  displacement of the fibre about its middle: the couple M of the shell enters the solids as the traction
  12 M z / h³, linear over the thickness. For a uniform strain it is the rotation of the fibre, the mean rotation
  plus the shear between the fibre and the conormal. It is read where the skin holds at least a quarter of the
  fibre at every point of the edge rule;
- tie 1: the moments of the displacement of the edge of the shell are those of the mean of the skin over the fibre,
  q(l, c) = ∫ W ū_c P_l(2s − 1) ds with ū = (1 / h) ∫ u dz: the force of the shell enters the solids as a traction
  uniform over the thickness. The relation is written on the functions of the edge of the solids, as tie 1 is
  (their share of the mean inverted). It applies where no shell of the edge lies on a face of the solids, the skin
  holds the whole fibre at every point of the edge, and the section has no offset.

Both pass a rigid motion exactly, and tie 1 a uniform strain; in a uniform strain tie 4 reads the rotation of the
fibre, that of the surface the shell stands on, where the reference's has the mean rotation of the solids (they
differ by the shear between the fibre and the conormal). Where the skin curves across the fibre, its mean over the
thickness is not its value on the line of the edge: under a curvature κ of the solids, a fin stands ν κ h² / 24 off
the line of its foot (the anticlastic curvature of the face under it), a displacement of order (h / L)² of the
bending's (2.5e-6 on the fin of the validation suite). They need the fibre in the skin: a shell whose normal at the
edge is not tangent to the skin of the solids (an oblique fin), or whose edge is inside the solids, keeps the ties
on the line. Measured on a strip of solids continued by shells (`wasm/test/validation/mixed-meshes.test.mjs`): the
tip deflection under a pressure and the stiffness in tension are those of the beam to 1e-5 with 4 × 1 × 2, 8 × 1 × 2,
8 × 1 × 4 and 12 × 1 × 6 solids; on the line they were 1.26, 1.41, 2.08 and (16 × 1 × 6) 3.82 times the deflection, and
0.932 to 0.896 of the stiffness.

### 3.5 Unknowns at k = 4

| Where | Unknowns |
|---|---|
| grid point | 3 translations; 3 rotations where line elements are (otherwise section 5.4) |
| shell edge | 9 displacement moments, 4 shear, 4 rotation |
| shell quadrilateral interior | 51 |
| line-alone edge | 9 displacement, 4 twist |
| solid edge | 9 |
| solid face | 9 (triangle), 27 (quadrilateral) |
| solid interior fields (modal only) | 3 per element |

A large regular quadrilateral mesh has 37 unknowns per element once the shell interiors are eliminated, and 88 with
them. The solver keeps the interiors among the unknowns of the system it factorises (section 15, decision 6): the
degrees of freedom a run reports are the 88, and no setting eliminates them in the element. The factorisation takes
them first, each a leaf of its elimination tree, so that their elimination costs the operations it would cost in
the element; what they add is their columns in the factor and in the assembled matrices. Counted on the symbolic
factor of the whole model: with the interiors the factor of 2 532 quadrilaterals with transverse shear (a stiffened
panel, 218 176 free unknowns, 89 044 without them) holds 1.8 times the values (53 against 30 million) for 1.3 times
the operations; that of 4 608 triangles without transverse shear (138 624 unknowns, 97 152 without them) 1.2 times
the values for 1.06 times the operations.

What eliminating them in the element would give was measured without changing the solver, by condensing each
interior alone (the condensed path on units of one element each, every other unknown kept on the boundaries: a
static condensation in statics and in a trim, and a Guyan reduction of the mass and of the differential stiffness in
normal modes and in buckling, no fixed-interface mode kept). On a cantilever plate of 1 × 2.2, clamped at its root,
in `ShellQuad4` and `ShellTria3` with transverse shear and in `SolidTetra` (one cell through the thickness), against
the full path:

| Analysis | `ShellQuad4` | `ShellTria3` | `SolidTetra` |
|---|---|---|---|
| Statics, displacements | 3e-9 | 2e-9 | no interior unknown |
| Trim, displacements and pressures | 3e-9, 3e-10 | 3e-9, 5e-10 | no interior unknown |
| Normal modes, the first ten eigenvalues, 8 × 16 cells | 6e-8 to 1.4e-4 | 5e-9 to 2.6e-5 | 6e-9 to 1.1e-5 |
| the same, 16 × 32 cells | 3e-9 to 1.3e-5 | 3e-8 to 2.9e-6 | 3e-9 to 6.8e-6 |
| Buckling, the first three factors, 8 × 16 cells | 4e-8 to 2.1e-5 | 7e-9 to 3.8e-6 | no interior unknown |
| the same, 16 × 32 cells | 9e-9 to 1.8e-6 | 9e-9 to 4.2e-7 | no interior unknown |

The statics and the trim are exact to round-off; the roots of the reduced problems lie above those of the full one,
the more so the higher the root, and ten times closer on the mesh refined twice. A frequency differs by half of what
its eigenvalue does. A solid has interior unknowns in normal modes alone (three an element).

The memory, counted on the plate of 32 × 64 cells (181 504 free unknowns), in GiB, with and without the interiors:

| | One assembled matrix | Factor with its working storage | Kept by the elements to give the interiors back |
|---|---|---|---|
| 2 048 `ShellQuad4` | 0.126, 0.042 | 0.387, 0.267 | 0.102 |
| 4 096 `ShellTria3` | 0.082, 0.045 | 0.366, 0.308 | 0.040 |
| 12 288 `SolidTetra`, normal modes (495 360 unknowns) | 0.365, 0.336 | 2.92, 2.94 | 0.029 |

A static analysis held three copies of its stiffness beside its factor when this was measured (two since its
factorisation reads the node blocks, in December 2026): its memory budget, 0.87 GiB measured on
the quadrilaterals and 0.72 GiB on the triangles, would lose 0.37 and 0.17 GiB (0.27 and 0.13 GiB when a result
needs the interiors back). The factor gains less as the model grows, its upper fronts being those of the grid
points and edges: 1.65, 1.5 and 1.4 times smaller on 512, 2 048 and 8 192 quadrilaterals, 1.25 to 1.2 times on the
triangles. The operations of the factorisation change by 2 to 20 %, and the elimination in the element would cost
those it saves.

### 3.6 Known limits of the reference

These are properties of the formulation; the port reproduces them and does not try to fix them.

- The validation campaign of the reference passes 1533 of 1552 counted rows (document 34, section 11). The failures
  are of four kinds:
  - free edges of twisting plates at coarse meshes (the Reissner-Mindlin layer);
  - kinks of 1.7e-3 rad between triangles read on a sphere, which this shell takes as folds;
  - imposed curvatures on irregular meshes whose inner edges are read smooth;
  - the membrane force at the centre of unsymmetric laminates at 4 × 4 elements.
- The geometry must be exact, or G1, where the shell is smooth: any kink between two elements is a fold for this
  shell. Where the surface is smooth is decided by the fold angle of the model and by the declarations (section 4.4);
  which mesh line goes on into which is declared where the rules of the reading are not the ones wanted.
- Two shell triangles on a quadrilateral face of a solid are tied to it by their grid points and edges only. A line
  alone on an edge with a mid-side node is straight. Both are said when the mesh meets them, by one warning each
  with the count and the first place: `shell-triangles-on-solid-face`, and `mid-side-grid-ignored` when the mid-side
  node is off the chord by more than 1e-4 of its length.
- A rotation held at one grid point of shells with no line element there is no unknown of the shells: it is read
  along the edges whose two grid points hold it, and elsewhere tied to the mean rotation of the shells at the grid
  point (section 5.6; not in the reference, which reads it along the edges only).
- Measured by the validation suite of this repository (section 13.3, `wasm/test/validation/known-limits.mjs`), and
  reproduced by the reference on the same meshes:
  - a shell that continues solids, or stands on them, with its fibre out of their skin (an oblique fin, an edge inside
    the solids), and a line alone along an edge of solids, pass their moment to them along a line (section 3.4): the
    joint softens as the solids are refined. A shell whose fibre lies in the skin is read over its thickness and does
    not;
  - the section law of a curved shell reads the curvature of its elements (section 3.7), and that of a distorted
    mesh: the thick twisted beam (t = 0.32) under a force across the plane of its tip loses 0.4 % on 12 × 2 elements
    distorted by 0.2 (0.9940 of the beam value, which is itself 0.2 to 0.3 % above the converged shells);
  - with `GlueMethod` = `PointTie`, a shell glued to another is tied over every DOF of the element it lies on at the
    points of its edges and faces (section 5.10): its relations and their elimination cost most of the analysis (two
    plates of 20 × 16 cells glued face to face: 5.7 s for their modes, 0.86 s for one plate; 9.6 s for a plate of 20 ×
    16 cells on one of 12 × 10, whose cells do not lie on one another; 24.7 s while the zeros of these relations were
    kept, more than 8 minutes before the elimination took the blocks of the matrix once per pair of nodes and the faces
    were found by their grid points through an index);
  - an inertia, a spring or a moment at a grid point of shells acts on their mean rotation there: the answer to a
    concentrated moment is 1 to 2.5 % softer or stiffer than a fine `ClassicFormulation` model, whose own answer
    depends on its mesh;
- What the mesh alone does not say is no limit of the formulation once the model file declares it (section 4.4).
  Measured by the same suite, on model files that carry the declaration as a preprocessor writes it:
  - a corner of the outline of the shells where a triangle meets another element is read as an outline that goes on
    when nothing is declared: its two edges are rounded in the surface (3.9 % of the pressure on a flange lost), and
    a triangle left without an angle there is refused (`degenerate-geometry`) or warned (`geometry-rounding`). With
    the line of the outline declared ended at the corner, or its two edges raw, the plate carries its area whatever
    the corner its triangles start from;
  - on a skin of solids, a mesh line of three grid points on a flat face is read as a curve when its middle grid
    point is off-centre: the linear stress states lose 1e-6 to 4e-6 of exactness with two or three cells along a
    side. With every line of such a plane declared ended at every grid point each edge is straight, and the states
    are exact (1e-13);
  - the outline of a rib on a cambered skin declared raw is straight, a roof at each rib where the skin has a
    camber: an in-plane displacement of a wing box is then 51 % from the `ClassicFormulation` value on a finer mesh.
    Declared sharp for the rib alone, the skin goes on across the rib, the outline follows the camber, and the
    same displacement is 0.05 % from that value (the other tip displacements under 1 %, for 2 % before).
- A triangle far from regular on a curved surface (an angle of 150 degrees, a grid point moved by half a cell)
  breaks the mesh lines of the triangles around it: the edge that faces another is no longer the one that goes on,
  a line ends inside the mesh or bends into its neighbour, and the tangent plane read from the lines is off by up
  to a degree at the grid points around. The element itself is not the cause: on flat meshes of triangles with an
  angle of 152 degrees, in rows or one alone, the deflections, the moments and the membrane forces are those of
  right triangles of the same longest edge, at degrees 2, 3 and 4. Measured on a quarter of a cylinder under
  internal pressure (R / t = 100) cut in triangles, one grid point moved so that one triangle has an angle of
  152 degrees: radial displacements from −1.3 to 3.4 times the exact one and fibre stresses from 0.77 to 1.19 on
  4 × 4 cells, 0.70 to 1.48 and 0.94 to 1.07 on 8 × 8, without a warning (a kink of the surface read bends a thin
  shell under a membrane load). Lifted here where the chords say the surface (not in the reference): the chord
  between two grid points makes opposite angles with the normals at its two ends, exactly on a sphere and on a
  cylinder and to the second order elsewhere, whatever the mesh lines do, and the normals of the triangles that
  the lines spoiled are replaced by those that best meet the chords and the lines that can be trusted (section 12,
  `SurfaceReconstruction::relaxTriangleNormals`). The same cylinders then give 0.9999 to 1.0000 and 0.995 to 1.005
  (the fibre stresses of the theory), and a coarse sphere in triangles has the normals of the sphere at its grid
  points. What stays:
  - on a surface that is neither, a normal is replaced only where the least squares move it far more than they move
    the normals around it, since the regular lines say more than the chords there (0.032 against 0.055 degree on a
    torus with elements that turn by 5.6 degrees): the gross errors go, the others stay;
  - a mesh distorted everywhere is read from the fitted quadric as before, exact on a sphere and a cylinder, and off
    by several degrees at the outline of a surface that is no quadric. Lifted where the geometry is known (not in
    the reference): the normals of the surface declared at the grid points take the place of those read
    (section 4.4). On patches of a torus and of a doubly sinusoidal surface clamped under pressure, 16 × 16 cells
    moved by 0.3 cell, the displacements are then 0.3e-3 and 0.08e-3 from those of a fine regular mesh in
    quadrilaterals (9.3e-3 and 0.7e-3 with the normals read) and 0.3e-3 and 0.04e-3 in triangles (5.4e-3 and
    2.3e-3);
  - flat triangles whose normals differ by more than 90 degrees across an edge of a smooth surface (rows of
    triangles of 152 degrees whose long edge turns by 45 degrees) are refused (`degenerate-geometry`).
- A force at a grid point of shells or solids is a concentrated force on a continuum of degree 4: the grid point
  moves more than the section around it (the displacement under a point force has no limit as the element
  resolves it), and the stresses at that grid point mean nothing. The rest of the structure is not affected, and the
  resultants are exact. It shows where a load enters through a few grid points: the reference grid point of an
  interpolation element or of a rigid spider on the end of a cylinder moves 3 % more than the section on a fine
  mesh and 6 to 16 % more on coarse ones, a corner force on one solid several times more than the uniform traction
  of the same resultant. `ClassicFormulation` elements, whose grid point forces are the consistent loads of a
  traction, do not show it. Loads meant as tractions are given as pressures or line loads; a displacement wanted at
  a load introduction is read a few elements away. Three cases are lifted here (section 7; not in the reference):
  forces at both grid points of an edge of the outline of the shells are read as a traction along that edge, forces
  at every corner of a face of the solids as a traction over it, and so are the forces that a `RigidInterpolation`
  gives the faces of solids whose corners are all in it. Before, the first elastic frequency of a free block with a
  mass held by such an element on its end face was 30 to 70 % too low, by the type and the size of the elements.
  The limit stays for a force at a grid point alone, at a grid point inside the shells, and for an interpolation
  element on shells.
- A soft support (the deflection held along an edge of the outline, the rotation about the normal of the edge in the
  surface free) of a shell with transverse shear has an edge layer: the twisting moment falls to zero at the edge
  over a length t / √(12 κ), a third of the thickness (Arnold and Falk, "Edge effects in the Reissner-Mindlin plate
  theory", 1989). The plate is softer with it than the thin plate, by about the thickness over its size: the
  thin-plate formulas are those of the hard support. An element much deeper than the thickness across the edge
  does not resolve the layer and stays between the two. Measured on a simply supported square plate of side 100
  thicknesses under pressure, in vibration and in buckling (centre deflection, first frequency, critical load; the
  limits of the model, +0.91 %, −0.48 % and −0.94 % from the thin-plate values, are those of 64 × 64 elements of
  degree 4, which the `ClassicFormulation` reaches at 256 × 256): 8 × 8 elements give +0.52 %, −0.28 % and −0.54 %;
  2 × 2 elements with one more row of elements one thickness wide along each edge give the limits to 0.01 %. A row
  from half a thickness to two thicknesses wide does as well. The solver counts the edges whose element is deeper
  than 4 thicknesses across them (`edge-layer-not-resolved`, section 5.6); the mesh carries the row. A free edge
  has a layer of the same kind where the plate twists (the first failure listed above); it is not counted.

### 3.7 The section law on a curved surface

Not in the reference. The unknowns stay on the surface of the grid points, whose bending strain is the formulation's
κ = −δb, the change of the second fundamental form (read through the moments and the kinks). The law of the section
and its strains follow the Kirchhoff kinematics of the parallel surfaces X + z ν, which move with u + z δν: their
metric is a − 2 z b + z² c and their second fundamental form b − z c, c = b a⁻¹ b the third fundamental form
(reference 9). In the local frame of a point, K = −b is the curvature tensor (`PointGeometry::curvature`). The law
is formed about the middle of the material, at z = z0 + z_m from the surface of the grid points: z0 the offset, z_m
the middle of a laminate whose bottomOffset puts it off its reference surface (0 for a centred section and for a
section that lacks a part).

- The middle surface. With S = I + z K, its strains are ε_m = S⁻¹ (e + z κ + z²/2 δc) S⁻¹ and
  κ_m = S⁻¹ (κ + z δc) S⁻¹, δc = κ K + K κ − 2 K e K, for any z; its area is μ = det S times that of the grid
  surface and its curvature K_m = K S⁻¹.
- Through the thickness. The section is moved to the middle of its material (B − z_m A, D − 2 z_m B + z_m² A, and so
  on). There its bending strain is the change of the curvature tensor, κ* = κ_m − (K_m ε_m + ε_m K_m): the strain at
  ζ from the middle surface is ε + ζ κ* − ζ²/2 (K_m κ* + κ* K_m), on an area 1 + ζ tr K_m times its own, to first
  order in ζ K_m. With the moments A, B, D, E3 of Q about the middle (∫ Q (1, ζ, ζ², ζ³) dζ), those of Q α, and L the
  map X ↦ K_m X + X K_m on strains:
  - A* = A + tr K_m B, B* = B + tr K_m D − ½ D L, D* = D + tr K_m E3 − ½ (E3 L + Lᵀ E3);
  - N_T* = (A_T + tr K_m B_T) T + (B_T + tr K_m D_T) T1,
    M_T* = (B_T + tr K_m D_T − ½ Lᵀ D_T) T + (D_T + tr K_m E_T − ½ Lᵀ E_T) T1,
    T = T0 + z_m T1 the temperature of the middle, T0 that of the reference surface of the section.

  These are the terms of a section with both parts; a membrane-only or bending-only section keeps the law of the
  plate. The third moments of a laminate come from its plies; a `ShellProp` and a smeared laminate are symmetric
  about their reference surface (E3 = 0). The inertia is the plate's about the middle: the area through the thickness
  would move the centre of mass of a symmetric section off its middle surface by t² K / 12, which the kinematics of
  the shell does not resolve (a free panel under a traction balanced by its inertia bent by 5 % of its membrane
  displacement).
- On the grid surface. With G the 6 × 6 map from (e, κ) to (ε_m, κ*), the section is μ Gᵀ [A* B*; B*ᵀ D*] G, the
  thermal resultants μ Gᵀ (N_T*, M_T*) and the inertia μ (I0, I1 + z I0, I2 + 2 z I1 + z² I0) of the plate's about
  the middle (`sectionAtGeometry`). On a flat element G is the shift (e + z κ, κ) and the law is the plate's.
- Free strains: [A B; Bᵀ D]⁻¹ (N_T, M_T) of this law, and a uniform dilatation ε_f of them takes the change of
  curvature −sym(ε_f K_m) of the homothety of the middle surface (G⁻¹ of it on the grid surface): its fibres lengthen
  with it, which the kinematics of the shell leaves out, and a free curved shell heated uniformly expands without a
  generalised force, as the other shells (shell-quad4-formulation.md, section 12). The reference added the homothety
  of the surface of the grid points, in the plate law of its curvature.
- Recovery: the forces of the middle surface on its strains, (N, M_m) = G⁻ᵀ (N_g, M_g) / μ, given about the
  reference surface of the section (M = M_m + z_m N), and its strains (ε, κ*), given there as (ε − z_m κ*, κ*): the
  plies take ε + z κ* at z from the reference surface, the strain of fibres that keep their length to first order. In
  pure bending of a curved shell N is zero where N_g, the force conjugate to e, is not.
- Measured (`wasm/test/cases/review-mixed-shells.mjs`):
  - a ring of radius 100 and thickness 1 described with its grid at 100 − d and an offset d (d = ±0.5, ±2, ±5) or
    with its plies on one side of its grid has the frequencies of the ring of radius 100 to 0.03 % (62.77, 177.52,
    340.35 Hz against 62.77, 177.54, 340.43). The law of the reference bent it as a ring of radius 100 + d;
  - the plies of a sphere of radius 10 and thickness 0.2 under pressure, of one material, take 25.126 and 24.876
    MPa, those of the thick sphere whose fibres keep their length; the reference's law gave 24.874 and 25.124. The
    plies of the same sphere heated freely by 100 K take +0.95 and −0.95 MPa (+0.96 and −0.95 for fibres that keep
    their length; −1.0 and +1.0 before);
  - a [0/90] ring under pressure is within 0.001 t / R of the thick ring at R / t = 50 and 100 (−0.64 t / R before);
  - a free cylinder of isotropic, [90], [0/90] or [0/90/0] plies heated by 100 K has the same displacement and ply
    stresses whether its grid is on its middle surface, offset or under a bottomOffset, the isotropic one α ΔT R.
- A thickness derivative of a shell has its closed form on flat elements only: on a curved one the law couples t and
  t³ (section 5.15).

### 3.8 The remainder of the coupling

Not in the reference (`ShellCouplingRemainder`). The partially mixed form writes the energy of a section (A, B, D) on
the membrane strain e and the curvature κ as ½ e · Ā e + ½ (Bᵀ e + D κ) · D⁻¹ (Bᵀ e + D κ), Ā = A − B D⁻¹ Bᵀ, and
the moments of an element hold the projection P of Bᵀ e + D κ on the moment space, orthogonal in the compliance
D⁻¹. The membrane strain is interpolated in the Regge space and the moments lie in the Hellan-Herrmann-Johnson space,
mapped covariantly and by the Piola map: the moment Bᵀ e of a membrane strain can have a pattern that the moment
space lacks. That part of the moment is lost with its energy, and the strain keeps the stiffness Ā alone. On a section
far from the surface of the grid points Ā is a small part of A: A h² / (h² + 12 z²) for a homogeneous section of
thickness h whose middle is at z from it, 1/28 of A at z = 1.5 h.

The element keeps that energy: the remainder of the coupling r = (I − P) Bᵀ (e − e0), e0 the free membrane strain,
adds ½ ∫ r · D⁻¹ r dA to the energy. With R the membrane basis, I the interpolation of the membrane strain,
K_b = ∫ Rᵀ B D⁻¹ Bᵀ R dA, C_R = ∫ Sᵀ D⁻¹ Bᵀ R dA (C = C_R I in section 3.1) and H = C_R I:

- stiffness: K_r = Iᵀ K_b I − Hᵀ M_σ⁻¹ H, added to K;
- the load of the free strains: f_r = Iᵀ ∫ Rᵀ B D⁻¹ Bᵀ e0 dA − Hᵀ M_σ⁻¹ h_r, h_r = ∫ Sᵀ D⁻¹ Bᵀ e0 dA;
- recovery: the moments of the section are m + r, r = Bᵀ (R I x − e0) − S M_σ⁻¹ (H x − h_r), and its membrane
  forces Ā (e − e0) + B D⁻¹ (m + r). r is orthogonal to the moment space: the projection of m + r is m;
- the nonlinear element holds it on the interpolation of the Green strain (without free strains): its tangent at the
  reference is the linear stiffness. The geometric stiffness takes the moments r of the preload (section 9);
- the indicators that adapt the degrees (section 3.1) read the moments m of the moment space alone: they rank the
  cells and bound no result.

A membrane strain without curvature has its whole stiffness A = Ā + B D⁻¹ Bᵀ. A section without coupling (B = 0) adds
nothing, and the constant states are in the moment space, so the patch tests do not change. Every section of a curved
element is coupled by the terms of its curvature (section 3.7), by about t² K / 12, and the remainder moves it by
terms of that order: 3e-8 of the largest displacement of the cylinder panel of the checks (R / t = 100).

The curvature is left out of r. In a bending about the middle of the section, e + A⁻¹ B κ = 0, the part of Bᵀ e that
the moment space lacks matches a part of D κ that the moments lack by design, and r counts it with the stiffness
B D⁻¹ Bᵀ in place of the bending about the middle. That part vanishes as the mesh is refined: the plates below give
the factor of their middle surface from 4 × 2 elements. With the curvature, r = (I − P) Bᵀ (ẽ − ẽ0) on the strain of
the middle ẽ = e + A⁻¹ B κ, the curvature at the points of an element is not the one the moments read (they read the
kinks too). On a strip with its section offset by 0.4 t, on 4 × 2 quadrilaterals distorted by 0.3 (a known limit,
section 3.6), the membrane forces and moments of the rows then moved from 2.6e-3 and 1.2e-3 of the exact ones to
1.8e-2 and 3.3e-2 (1.3e-2 and 3.8e-2 with the curvature interpolated with the strain). Without the curvature they
are 2.9e-3 and 1.4e-3.

Measured on a simply supported plate 200 × 100 of [0/90/0], 12 thick, compressed along x through the middle of its
plies, with its reference surface 1.5 thicknesses below that middle (`wasm/test/cases/review-mixed-shells.mjs`). The
membrane of the grid surface gave way in its plane along the free sides, at 36 % of the factor of the plate on every
mesh. It now gives the factor of the centred description to 1e-6 from 4 × 2 elements, as does the reference one
thickness below (91 % before). A material farther from the grid surface is a limit of section 9.

## 4. Input

### 4.1 Shells

| Field | Use |
|---|---|
| G1-G4 | corner grid points; the edges are the pairs of consecutive corners |
| PID → ShellProp, CompProp, CompPropGlobal | the section through `shells/ShellSection`: at a thickness t, A = t·G1, D = (12I/T³)·t³/12·G2, B = t²·coupling, transverse shear κG·t along the material axes, thermal resultants, density, NSM. This gives the reference's section point (`SectionPoint`: A, B, D, H, I0, I1, I2, thermal terms) |
| T1-T4 | thickness at the corners, interpolated at each quadrature point |
| THETA, MCID | the material direction, as `EdgeShearShellFamily` builds it (THETA from G1→G2, MCID projected), handed over as a direction vector in the tangent plane |
| ZOFFS | the offset of the section (sections 3.1 and 3.7) |
| MID3 blank | no transverse shear flexibility: the section is a Kirchhoff section |
| MID2 blank (membrane only) | the Regge membrane strains alone (Ā = A): no moments, no transverse shear, no rotation about the edges; its shear and edge rotation unknowns that no other element stiffens are held at zero (section 5.8). Offset, the membrane bends about the surface of the grid points (on a flat element B' = z0 A, D' = z0² A: its strain is e + z0 κ; on a curved one the strain of the offset surface, section 3.7) as a Kirchhoff shell. Its mass has no rotary inertia (I1 = I2 = 0), its thermal load is the force of the rise (section 15, decision 8; not in the reference) |
| MID1 blank (bending only) | the moments and shear alone, A = B = 0; the in-plane directions that no element stiffens are held (section 5.8); without MID3 its Kirchhoff limit is measured on 12 D / t², the membrane stiffness of a homogeneous plate; its thermal load is the moment of the gradient (not in the reference) |
| A membrane-only or bending-only laminate (its membrane or bending option) | as the two rows above |
| two shells on the same corner grids (two properties laid over one surface) | refused: the edges would hold two shells on one side, where the reading of the surface, the supports along the edges and the continuity of the shear count one shell per side; one property with both parts is the way |
| Z1, Z2 | fibre distances of the stress output |
| G5-G8 (`ShellQuad8`), G4-G6 (`ShellTria6`) | each mid-side node given fixes its edge as the parabola through the two corners and it, as a mid-side node of a solid does (document 35, section 3.4); a partial set is accepted. The mid-side node carries no unknown: its translations follow the edge (an observer relation where something uses them, else filled after the solution, as the rotations of section 5.4) |
| T1-T4 of the drilling and higher-order cards | as T1-T4 of `ShellQuad4` (corner thicknesses) |

### 4.2 Line elements

| Card, field | Use |
|---|---|
| Rod2 (RodProp A, J), Rod2InlineSection, Tube2 | rod section: axial and torsion |
| Bar2 (BarProp A, I1, I2, I12, J) | bar section |
| BarProp K1, K2 | shear flexibility (the complementary energy of V) |
| Beam2 (BeamProp stations, taper, N1-N2 and M1-M2 offsets) | beam section, its law varying along the element |
| X1-X3, G0 | orientation of the section. It is needed alone; on a shell edge the normal of the first shell is taken when no orientation is given (`section_axes`) |
| WA, WB, OFFT | end offsets of the axis |
| PA, PB (pin flags) | on a line alone: the released components of an end take an unknown of their own (an entity of the end) instead of the grid point's; on a line on a shell edge, refused (`unsupported-field`): the line has no displacement of its own there (not in the reference) |
| BarProp C, D, E, F points | stress recovery points (section 10) |
| BeamShapeProp, warping (SA, SB) | refused (`ClassicFormulation` takes both, not together) |

### 4.3 Solids

| Field | Use |
|---|---|
| corner grid points | shape from their count (4, 5, 6, 8), in the order of the input format |
| mid-side nodes | each given one fixes its edge as the parabola through it; a partial set is accepted (unlike `ClassicFormulation`) |
| SolidProp CORDM | material axes of the stresses and of an anisotropic law |
| SolidProp IN, ISOP, STRESS, FCTN | not used; an informational diagnostic when given |
| IsoMat, AnisoMat3D | the 6 × 6 law (`core/MaterialMatrices`), thermal expansion |

### 4.4 Declarations of the geometry

The surface of the shells is read from the mesh by the reading of the reference: rational patches, edges that follow
their mesh lines, normals fitted at the grid points (documents 25 and 26 of the crate). The skin of the solids is read
the same way. What decides where the surface is smooth is not the reference's: the owner's decisions of 20 November
2026 (section 15) replace its convention that every edge is smooth unless declared raw.

**States.** An edge of two elements or more has one of three states:

| State | Across the edge | Along the edge | Mesh lines that cross it |
|---|---|---|---|
| smooth | the surface keeps one tangent plane | the edge follows its mesh line | go on |
| sharp | the surface folds | the edge follows its own mesh line and may be curved (the rim of a cylinder closed by a flat end, the rim of a bore) | end there |
| raw (shells only) | the surface folds | the edge is straight | end there |

**The fold angle.** Where nothing declares an edge, the model parameter `ShellNormalAngle` decides (20 degrees by
default, the angle within which the `ClassicFormulation` shells share a normal at a grid point):

- the measure is the angle between the normals of the two elements at each of the two grid points of the edge; the
  normal of a quadrilateral at a corner is the cross product of its two edges there (that of its bilinear surface,
  which follows a warped element), and the numbering sense of the elements plays no part;
- the edge is smooth when both angles are at most the fold angle, sharp otherwise; a zero or negative angle makes
  every such edge sharp; the angle never makes an edge raw;
- at an edge of three shells or more, each shell is paired with the shell most opposite to it across the edge, when
  the choice is mutual (the reference's rule); a pair is smooth under the same test, and a shell without a smooth
  partner ends at the junction as at a sharp edge;
- on the skin of the solids the same test, between the normals of the two faces of the edge.

**Where the lines of the skin turn.** The sharp edges cut the skin of the solids into smooth parts. The boundary line
of a part goes on through a grid point that has two sharp edges, and turns a corner where more meet: there a surface
that folds meets the part, and the intersection of a fold with a surface it crosses has a corner. So the rim of a tube
meshed in facets that turn by more than the fold angle is a polygon, on the facets and on the flat end alike. On a
flat part, the mesh line that leaves such a corner is the trace of the fold in the solids, and the lines that cross it
end at it: they are the polygons parallel to the rim. A surface that stays flat is the same whatever its inner lines
do, but curved beside a straight rim they would cross it in thin layers and fold the elements. The skin of a faceted
mesh is then the polyhedron of its grid points. The reference reads the boundary so at the grid points that have a
triangle only: between quadrilaterals the rims were circles on one side and polygons on the other, the volume of a
quarter of a tube was 0.09 % too large with facets of 22.5 degrees, and with three layers or facets of 45 degrees the
elements were refused as folded unless every line was declared ended. A declared mesh line keeps its declaration.

A curved surface meshed with elements that each turn by more than the fold angle is therefore read as facets, with a
warning (`geometry-fold-by-angle`, section 10.5); a fold shallower than the angle is read smooth, and rounded.

**Flattened triangles.** The plane of a triangle whose three grid points are nearly along one line of a curved surface
is not the tangent plane. A surface of curvature κ along the longest side of the triangle, of length L, lifts the
third grid point above that side by κ d₁ d₂ / 2 (d₁ and d₂ its distances from the two ends, along the side), against
a height h of the triangle in the surface: the plane turns about the side by

    atan(κ d₁ d₂ / (2 h)) = atan(κ L / (2 (tan α + tan β)))

with α and β the angles of the triangle on that side, and by a quarter of a turn as the triangle closes. On rows of
such triangles the planes lean one way and the other by turns, and the mesh looks folded along every edge.

- A triangle is **flattened** when tan α + tan β < 0.4 (`FLATTENED_TRIANGLE_TANGENTS`): its plane then turns by more
  than 1.25 times the angle κ L that its longest side spans. An isosceles triangle is flattened beyond 157 degrees; a
  thin triangle with a right angle is not (tan β is large: its plane is held by its short side). The shape is that of
  the triangle seen along the mean normal of the elements around it, since the height that the curvature gives the
  triangle out of the tangent plane is no height in the surface.
- A flattened triangle takes **the normal of the elements around it** wherever the reading needs the normal of an
  element: the unit sum of the vector areas of the shells around its three grid points (the shells met by walking
  round each grid point from the triangle, across the edges of two shells that are neither raw nor declared sharp),
  each turned as the triangle is. The areas weigh the shells, so that a flattened triangle among sound ones takes
  their normal, and rows of flattened triangles, where the shells around a grid point lean both ways alike, take the
  normal of the surface.
- That normal is used for the fold angle of the edges of the triangle, for the check of a declared normal against the
  shell (45 degrees, "Declared normals" below), for the sides of the normals in the reading, and for the z axis of the
  element (its x axis is the side G1-G2 less its part along that normal). The surface of the element itself is read
  as that of any element: its edges follow their mesh lines and the normals at its grid points.
- A quadrilateral is never flattened: the cross product of its diagonals stays the normal of its mean plane however
  thin it is.

Measured on a cylinder under internal pressure (a quarter of a ring between symmetry planes, radius over thickness
1000, 11 degrees a triangle along the circles), with the fold angle deciding every edge: rows of triangles of 161 and
169 degrees along the circles, whose planes lean by 17 and 32 degrees, give the exact radial displacement to four
digits. With their own planes, at a radius over thickness of 100, the reading refused the first mesh and took the
second as folded (-1.4 to 2.2 times the exact displacement, with one warning); rows of 173 degrees, whose planes lean
by 51 degrees, were refused even with every edge declared smooth, the normals of two neighbours being more than a
quarter of a turn apart. One triangle of 179 degrees in a regular mesh: exact to four digits. On the roof of
Scordelis and Lo, rows of triangles of 160 degrees, a triangle of 179 degrees and triangles 100 times longer than
wide give the sag of the regular meshes to four digits (`wasm/test/validation/flattened-triangles.test.mjs`); the
`ClassicFormulation` shells give 0.25 to 1.17 times that sag on the same meshes.

Limits:

- A flattened triangle whose third grid point is on the curve of its longest edge, or beyond it, has no area on the
  surface and is refused (a triangle of 179.9 degrees on a cylinder; the message says to move the grid point or to
  merge two grid points of the triangle).
- Beside a fold that nothing declares, the normal of a flattened triangle leans towards the other side of the fold:
  measured on two planes at a right angle with the long side of the triangle on the fold, the fold is read at 56
  degrees (sharp) and the two other edges of the triangle at 34 degrees (sharp too, named by
  `geometry-fold-by-angle`). Declared edges are not affected.
- The faces of the skin of the solids keep their own planes for the fold angle.
- Thin elements raise the pivot ratios of the factorisation whatever the reading (section 5.8): rows of triangles of
  173 degrees on the cylinder above, 30 times longer than wide, fail the ratio test at its default.

**Declarations.** They come before the angle, edge by edge, by grid point and element IDs:

| Declaration | Form | Meaning |
|---|---|---|
| smooth edge | `[g1, g2]` or `[g1, g2, element]` | the surface is smooth across the edge |
| sharp edge | `[g1, g2]` or `[g1, g2, element]` | the surface folds along the edge, which keeps its own line |
| raw edge | `[g1, g2]` | an edge of shells: the surface folds along it and the edge is straight |
| raw element | `element` | every edge of this shell that nothing declares smooth or sharp is raw: a facet |
| line continuation | `[g1, g, g2]` | at grid point g, the mesh line of edge g1 - g goes on into edge g - g2, and back |
| line end | `[g1, g]` | the mesh line of edge g1 - g ends at grid point g |
| normal | `[g, nx, ny, nz]` or `[g, nx, ny, nz, element]` | the normal of the surface of the shells at grid point g, known from the geometry the mesh was made on (optional; "Declared normals" below) |

- A smooth or sharp edge and a declared line apply to every surface that has the edges they name: the shells, the
  skin of the solids, or both where a shell lies on the skin.
- The element of a smooth or sharp edge names the side of that shell at an edge of three shells or more: sharp, the
  shell is smooth with no other across the edge; smooth, it is smooth with the shell that faces it.
- A declared line replaces the rules of the reading for the edge and the grid point it names: only the continuations
  declared there hold. Several are allowed at a junction, one per sheet.
- The order is: a declaration of the edge, then a raw element, then the fold angle.

The solver holds no other criterion: which mesh line goes on into which, where the outline turns a corner, is the
preprocessor's to decide and declare. Without a declaration the rules of the reading apply
(`SurfaceReconstruction::candidates`), those of the reference with these changes:

- A mesh transition on a boundary that goes straight on. Between quadrilaterals a line goes on across one
  quadrilateral on each side (a quadrilateral is a quarter of a turn), so three quadrilaterals between two edges
  that no element faces across (the outline, a sharp edge, or a junction seen from one of its sides) are a
  re-entrant corner. The same three quadrilaterals are what a mesh transition leaves on a straight boundary. They
  are told apart by the corners of the three elements at the grid point: under 225 degrees in all, the boundary goes
  on and the two lines inside end there. Read as a corner, a transition of a rib on its junction with a skin bent
  the straight junction towards the mesh line inside the rib (kinks of 27 degrees between coplanar shells, a skin
  seven times too stiff).
- A side of a junction or of the outline that has quadrilaterals only at a grid point is read as between
  quadrilaterals, whatever the other sides have. The reference takes the rule of the grid points that have a
  triangle as soon as one element at the grid point is a triangle, on any side: a re-entrant corner of three
  quadrilaterals beside a triangle of another surface was rounded (the outline going round the corner).
- An edge that no element faces across on the side of one of its elements (a sharp edge, a side of a junction) is a
  boundary of that side: with triangles there, its line goes on by the rule of the outline.

On a triangular sheet, successive mesh-line turns in opposite directions are evidence that the line direction is
a poor guide to the tangent plane. The reconstruction then compares the normal from the lines with a local quadric
through neighbouring grid points, accounting for the residual and the uncertainty of its slopes. Near an outline a
third ring supplies samples when two rings leave the fit poorly constrained. Each ring follows the same smooth side
of folds and junctions. An informed outline keeps its own tangent. This geometry reading applies with every shell
degree, including Auto. The distorted Scordelis-Lo and pressurised-cylinder cases in section 13.3 exercise it.

Before that comparison, the normals that the lines give the triangles are checked against the chords of the edges:
the chord between two grid points of a smooth surface makes opposite angles with the normals at its two ends,
(n_a + n_b) · (b − a) = 0, exactly on a sphere and on a cylinder and to the second order elsewhere, whatever the
mesh. The normals that best meet these conditions and the tangents of the lines, each weighed by its uncertainty,
are found by least squares over the mesh; a normal of the lines is replaced by that one where the two differ by far
more than they do at the grid points around (40 times the lower quartile within five edges). A triangle far from
regular in a regular mesh, which breaks the lines around it, then leaves a cylinder or a sphere as it is read on the
regular mesh (section 3.6); a mesh whose lines are regular is read as before, to the last bit. The cylinders with a
triangle of 152 degrees of section 13.3 exercise it.

**Declared normals.** The reading has the normals of a plane, of a sphere and of a cylinder exactly. On any other
surface the normal it gives a grid point is an estimate, close on a regular mesh and off by a degree and more on an
irregular one, and the shell takes what two elements then disagree by as a fold (section 3.6). A preprocessor that
meshed a known geometry has the normal of the surface at each grid point. Declared, it is the normal of the surface
there for the shells that take it (not in the reference):

- **Optional, grid point by grid point.** A grid point without a declared normal keeps the one read, and a model
  may declare some of its grid points only.
- **What it replaces.** The normal of the reading at that corner of the shell (`SurfaceReconstruction::normal`), and
  nothing else: each edge still leaves the grid point in the direction of its mesh line, taken in the declared
  tangent plane, and an edge that is a plane section of the surface takes its plane and the weight of its conic from
  the declared normals at its two grid points.
- **The vector** is in the basic coordinate system, of any length, and its sense plays no part: each shell takes it
  on its own side.
- **Sides.** Where the surface folds at a grid point it has one normal on each side. A side is made of the shells at
  the grid point that the walk around it joins across edges that are neither sharp nor raw, as the declarations and
  the fold angle make them. A normal with an element holds for the side of that shell. A normal without an element
  needs a grid point of one side.
- **A normal without an element says that the surface does not fold at its grid point.** An edge at that grid point
  that nothing else declares is smooth whatever the fold angle, between two shells that can both take the normal
  (within 45 degrees of their own normals there); its state is then a declared one. A mesh coarse for its curvature
  passes the fold angle without a fold (four elements over a quarter of a circle turn by 22.5 degrees each), and the
  normals of the surface, which such a mesh needs most, were refused there for grid points of several sides. Measured
  on a quarter of a cylinder under pressure, 4 × 4 cells cut in triangles and moved by 0.3 of a cell, the fold angle
  deciding: -409 to 132 times the exact radial displacement without the normals, the exact one to four digits with
  them. One normal at a grid point of a true fold is far from one side at least: the edges stay with the angle and
  the normal is refused as before; a fold through a grid point is declared sharp, with one normal for each side.
- **The corners of the shells only.** A normal at a grid point of the solids or of the line elements alone is not
  taken: the skin of the solids is read from the mesh. Nor is a normal at a mid-side grid point, or at a corner whose
  edges all have one: an edge with a mid-side grid point is the parabola through it, whatever the normals at its
  ends, so the declared normals change nothing of a `ShellQuad8` or a `ShellTria6`.
- **It must come from the geometry.** A normal computed from the mesh (the mean of the normals of the elements
  around a grid point) is farther from the surface than the one read, and makes the results worse.

Two checks guard against a normal given at another grid point or in another coordinate system, both against the
normal of the shell at that corner (the cross product of its two edges there, section 4.4 above): farther than 45
degrees, the normal is refused; farther than the fold angle, it is used and one warning (`geometry-normal-far`)
counts them and names the farthest. The normals of the shells around a grid point of a surface read smooth by the
fold angle are within that angle of each other, and the normal of the surface is among them.

Measured by `wasm/test/validation/declared-normals.test.mjs` on patches clamped on their outline under pressure
(radii of the order of 100 thicknesses), the displacements at five grid points against a regular mesh of 32 × 32
quadrilaterals with declared normals:

| Surface, mesh | Normals read | Normals declared |
|---|---|---|
| torus, 16 × 16 irregular quadrilaterals | 9.3e-3 | 0.27e-3 |
| torus, 16 × 16 irregular triangles | 5.4e-3 | 0.29e-3 |
| torus, 8 × 8 irregular quadrilaterals | 105e-3 | 3.3e-3 |
| torus, 8 × 8 irregular triangles | 82e-3 | 3.5e-3 |
| torus, 16 × 16 regular triangles | 0.19e-3 | 0.02e-3 |
| doubly sinusoidal, 16 × 16 irregular quadrilaterals | 0.75e-3 | 0.08e-3 |
| doubly sinusoidal, 16 × 16 irregular triangles | 2.3e-3 | 0.04e-3 |
| doubly sinusoidal, 8 × 8 irregular quadrilaterals | 4.5e-3 | 1.1e-3 |
| doubly sinusoidal, 8 × 8 irregular triangles | 19e-3 | 0.67e-3 |
| doubly sinusoidal, 16 × 16 regular quadrilaterals | 0.64e-3 | 0.015e-3 |

No case is farther with the declared normals than with those read, and nothing changes on a sphere or a cylinder,
which the reading has exactly. A run whose normals read disagree along edges read smooth says that they can be
declared (`normals-read-from-mesh`, section 10.5), and `docs/examples/declared_normals.py` is the first row of the
table through the Python interface, with the normals computed from the equation of the torus. What stays:

- the surface read does not have the declared normal exactly at a grid point: the curve of an edge shares the
  difference of its two end slopes where they are uncertain (`endSlopeBulge`), which leaves 0.6e-3 radian in
  quadrilaterals and 2e-3 in triangles on the irregular torus above (26e-3 and 23e-3 with the normals read). Taking
  the declared slopes as exact halves the kinks on that torus and makes those of the regular doubly sinusoidal mesh
  thirty times larger (0.05e-3 to 1.6e-3 radian), where the edges have inflections: it is not done;
- the direction of an edge in the tangent plane is still that of its mesh line. Declaring the point of the surface
  at the middle of each edge, or the tangents of the curves that the mesher drew between the grid points, was
  tried: exact on a sphere, worse elsewhere, since such a curve is twisted and the edge of an element is a plane
  conic;
- along a fold the line of the fold is read from the mesh, not from the two declared tangent planes;
- the declared normals are data of the model: a design variable that moves grid points (section 5.15) does not turn
  them, the derivatives are those of the model with these normals, and a shape whose curvature changed needs its
  normals declared again.

**How they are given.** Two ways, which add up; where both name the same edge, the same mesh line or the same grid
point, the program wins, as for the choice of the formulation:

- the program: `SnapshotBuilder::setFormulationGeometry`, `api::ModelInput::setFormulationGeometry`
  (`normalGrids` and `normalDirections` for the normals), in JavaScript `modelFromReader(oor, deck,
  { formulationGeometry: { smoothEdges, sharpEdges, rawEdges, rawElements, lineContinuations, lineEnds,
  normals } })`, in Python `model_from_reader(deck, formulation_geometry={"smooth_edges": ..., "normals": ...})`,
  in C++ `api::modelFromDeck(deck, {.formulationGeometry = lists})`;
- the deck, by four cards of the O_o model format, which the solver reads as the tables `surfaceEdges`,
  `surfaceFacets`, `surfaceLines` and `shellNormals`:

  | Record | Meaning |
  |---|---|
  | `SurfaceEdge;id;g1;g2;state;element` | `state` is `Smooth`, `Sharp` or `Raw`; `element` is optional, and not allowed with `Raw` |
  | `SurfaceFacet;element` | a raw element |
  | `SurfaceLine;id;g1;g;g2` | with g2 a line continuation; without it, the line of edge g1 - g ends at g |
  | `ShellNormal;g;frame;nx;ny;nz;element` | a declared normal, in the coordinate system `frame` taken at the grid point (blank: the basic system); `element` is optional; a zero vector gives none |

`ShellNormal` is the card by which a model gives the classic shells the normal of a grid point
(`elements::ShellDirectors`): one card says the same thing to both formulations, its element included. In the
classic shells a card with an element is for the side of that element too, with the same two checks against its
normal there (45 degrees, then the angle). They differ where the formulations do:

| | `MixedHybridFormulation` | `ClassicFormulation` |
|---|---|---|
| A side at a grid point | the shells joined around it by edges that are neither sharp nor raw | the shells whose normals there are within `ShellNormalAngle` of each other (a smooth group) |
| Two cards that name elements of one side | refused when their normals differ: a fold needs its edge sharp | each element takes the card that names it, the others the card nearest to their own normal: the two sides of a fold shallower than the angle |
| A card without an element where the surface folds | refused | taken by the elements whose normal is within the angle of it, as before the card had an element |
| A card whose element is no shell with a corner there | refused | not taken, counted by a warning (the card may name a shell that only the other formulation reads) |

The declarations enter the identity of the model of the formulation, as the formulation choice does.

**Mandatory.** A model with shells or solids in the new formulation and no declaration at all is refused
(`geometry-declarations-missing`). An empty declaration is accepted and says that the fold angle decides every edge
and the rules of the reading every mesh line: `formulationGeometry: {}` from the program,
`Parameter;GeometryDeclarations;Given` in a deck without any of the three `Surface` cards. The `ShellNormal` cards
alone are no declaration: a deck written for the classic shells has them, and nothing says that it was prepared.

| Refusal | Case |
|---|---|
| `geometry-declarations-missing` | no declaration, from the program or from the deck |
| `geometry-declaration-unknown` | a declaration names an edge, an element or two edges that neither the shells nor the solids have; a normal names a grid point that the model does not have, or an element that is no shell with a corner there |
| `geometry-declaration-conflict` | an edge side declared both smooth and sharp, an edge declared raw and also smooth or sharp, a mesh line both ended and continued at one grid point; one normal without an element at a grid point of several sides, two different normals for one side, a normal farther than 45 degrees from the normal of a shell that takes it |

A declaration that names edges of the model and changes nothing of its reading is no refusal: one warning
(`geometry-declaration-not-applied`) counts them and names the first. They are:

- a smooth side at an edge whose shell no shell faces across it (a rib on a junction, the outline), or that a sharp
  declaration of the same pair overrides;
- an edge of the outline of the shells declared smooth or sharp, unless its shell is a raw element (the declaration
  then keeps the edge out of the raw edges);
- an edge declared smooth or sharp, or a mesh line, on edges inside the solids: only their skin is read.

The normals declared at grid points where no shell reads one (above) are counted by a second warning of the same
code.

A sharp side at a junction that no shell faces is not among them: that side ends there, which is what the
declaration says. A declared mesh line goes to a smooth part of the skin of the solids when its edges are edges of
that part; two grid points of a part that no edge of it joins are no mesh line of it.

What the preprocessor has to detect and declare, situation by situation, is specified for it in
`O_o_Viewer/docs/geometry-declarations.md`.

### 4.5 Choosing the formulation

The formulation is chosen for the whole model by one switch:

- the model parameter `ElementFormulation`, such as `Parameter;ElementFormulation;MixedHybridFormulation`, in the
  model section or global case section (a per-subcase choice is refused, as for `<card>Formulation`);
- or the program: `SnapshotBuilder::setModelFormulation`, `api::ModelInput::setModelFormulation`, the
  `elementFormulation` option of `modelFromReader`, the program winning over the parameter.

The switch selects the new formulation for every card of section 1.1. A per-card choice of `MixedHybridFormulation`
(`ShellQuad4Formulation`, `elementFormulations`) is refused (`formulation-per-card`): the formulation is never chosen
for one card alone. While the switch is on, a per-card choice of another formulation for a card of section 1.1 is
refused (`formulation-mix`); the cards outside section 1.1 keep their per-card choices. `ClassicFormulation` as the
value of the switch is the default. Unknown names are refused as today (`unknown-formulation`).

## 5. Changes to the solver's architecture

### 5.1 Unknowns that are not grid points

Today every degree of freedom (DOF) belongs to a grid point (six) or a scalar point (one) (`ElementDof`, `DofMap`). The
new formulation has unknowns on edges, faces and element interiors, shared by every element around them. They become
a third kind of node, the entity:

- `input::PointKind::Entity`: "an unknown of an element formulation; it has no ID and no frame";
- `ElementDof::entity(row, index)`, where `row` is the entity's number and `index` the DOF within it (0 to 254: the
  node DOF counts are `std::uint8_t`; the largest entity has 51);
- `DofMap(nodes, points, layout)`: the entities are numbered after the scalar points, with their DOF counts from the
  layout (section 5.2). `gSetSize`, `nodeCount`, `nodeDofCounts`, `dofOf`, `labelOf` and `nodeDofOf` take them
  in. `findDof` and `pointIdOf` never return one: they have no ID;
- `NodalDisplacements::entity`: one value per entity DOF, read by the recovery and differential stiffness facets
  (`valueAt`, which checks that they were given: the displacements of a g-set vector are made by
  `NodalDisplacements::ofGSet` with the layout, zero displacements included);
- `DofLabel` of an entity DOF: kind `Entity`, its row and index, for the diagnostics. Diagnostics name the entity by
  what it is (edge between grid points 12 and 15, face of grid points ..., interior of element 7): `DofMap::describe`,
  which the messages of the factorisations take through `base::GridComponent::name` (a mechanism at an unknown of an
  edge is reported as "DOF 3 of the edge between grid points 12 and 15", on every path).

Every place that handles `PointKind::Scalar` today, about 30 files (search `PointKind::Scalar`, `scalarCount()`,
`nodeDofCounts(`), is reviewed. Every path takes them since phase 6: the full path, the condensed path (section 5.11),
external units (section 5.13), superelements (section 5.14) and the design
sensitivities (section 5.15).

A model without entities is numbered exactly as today: the layout is empty, no offset changes, and the node graph,
ordering and factor are bit for bit those of today.

### 5.2 The formulation model

A new folder `src/elements/mixedHybrid/` (headers in `include/oos/elements/mixedHybrid/`) holds what the families
share. It is built once per snapshot through `SnapshotIndex::computedOnce<MixedHybridModel>`, which the shared
directors of the higher-order shells already use; a condensed analysis takes the index of its condensation planner
(`StaticOptions::snapshotIndex`, `AnalysisModelOptions::index`), so that the model and the kernels of its elements are
built once for the plan and the analysis:

| Part | Content |
|---|---|
| topology | the elements of every card in the new formulation; edges as sorted pairs of grid point IDs, faces as sorted sets; the owners of each edge and face; the edge kinds (shell edge with one, two or more elements; line-alone edge; solid edge) |
| geometry | the reading of section 4.4: the curve of each edge, the patch of each shell element, the skin of the solids, the mid-side parabolas, in the priority of document 35 section 3.4 |
| ties | the relations of section 3.4, as dependent entity DOF = Σ coefficient × independent DOF |
| reference data | the reference spaces and dual bases per shape and degree (built once, immutable) |
| diagnostics | every topological problem, attached to the element it concerns, reported by the family of that element's card in `check()` |

The entity layout (the list of entities with their DOF counts) depends on the analysis:

| Layout | Shell interiors | Solid interior fields | Used by |
|---|---|---|---|
| static | kept (section 15, decision 6) | none | SOL 101, the preload and the eigenproblem of SOL 105, SOL 144, inertia relief |
| modal | kept | 3 per element | SOL 103 |

The solution passes the layout kind to `DofMap` and to the batch views. `ElementBatchView` gains the layout (a
pointer, null for every other formulation), so that the stiffness facet of a solid knows whether to emit the
interior fields. A view without a layout, given to a family of the new formulation, is an error the family reports.

Entities are numbered in a deterministic order (kind, then sorted grid point IDs, then element ID): the bits of a run
must not depend on the order of the rows. The canonical orientation of an edge or a face (the grid point it is written
from) is taken from the grid point IDs, so that the results do not depend on the numbering of the elements or on the
grid point order of an element (invariance tests, section 13.4).

### 5.3 Element families

One family per card of section 1.1, in the card's folder as the registry asks (`shells/shellQuad4/`
`ShellQuad4MixedHybridElement`, and so on), registered after the card's default in `ElementRegistry::standard()`.
The families are thin: they read their batch, look the elements up in the model of section 5.2, and call the kernels
of `mixedHybrid/`:

| Subfolder | Kernel |
|---|---|
| `mixedHybrid/core/` | polynomial bases, quadrature rules (Gauss, collapsed Gauss-Jacobi, triangle, tetrahedron), the value-gradient-Hessian scalar, cyclic Jacobi eigen solver, equilibrated Cholesky |
| `mixedHybrid/geometry/` | mesh reading, rational patches, edge curves |
| `mixedHybrid/shell/` | spaces, element, loads, resultants, geometric stiffness |
| `mixedHybrid/line/` | kinematics, mixed hybrid core, section state |
| `mixedHybrid/solid/` | spaces, face and edge functions, element functions, kernel |
| `mixedHybrid/model/` | topology, layout, ties, supports, rotations at grid points, rigid fields |

The facets offered: stiffness, mass, differential stiffness, loads (pressure, line, thermal), recovery, and
derivatives by differences of those facets (section 5.15). The element matrices are emitted over
their own DOFs (grid translations, grid rotations where the element uses them, entity DOFs), in the displacement
systems of the grid points as every family does: the kernel works in the basic system and the family rotates the
grid rows by CD.

### 5.4 Rotations at grid points

The shells of this formulation have no rotation at their grid points, and the solids have none. The six DOFs of a
grid point stay, with this meaning:

| Grid point | Rotation components |
|---|---|
| with line elements of the new formulation (on shell edges or alone), except the next row | independent: the rotation Λ of the lines; the directions without line stiffness tied (section 3.4, tie 5), and, at a grid point of shells whose lines all lie on shell edges, made the mean rotation of the shells in those directions (a rod on a shell edge stiffens no bending rotation: a couple, a spring or a rigid element there acts on the shells; `MixedHybridModel::findUnstiffenedLineRotations`; not in the reference) |
| with shells and lines alone only, no line on a shell edge | dependent: the mean rotation of the shells at their corners (tie 6) |
| with shells only, or shells and solids | the mean rotation of the shells at their corners, by an observer relation where something else uses it, else excluded and filled after the solution (below) |
| with solids only | unused: no stiffness, removed by the automatic constraint of singular DOFs, as for the solids of `ClassicFormulation` |

The rotation of a shell at a corner is θ = ν × β + ν w, with w = ½ (∂1u · e2 − ∂2u · e1): it is exact for a rigid
motion. The mean is over the shell elements of the grid point, with equal weights (`fill_rotations` of the
reference); over those that carry moments where one does (a membrane-only shell without offset turns only with its
surface: it counts only at a grid point where no shell bends; not in the reference).

**Observer relations.** A rotation component of a shell grid point is made dependent on the shell unknowns (an
observer relation, section 5.5) when something other than the formulation uses it:

- a load on it in any subcase (`PointMomentLoad`);
- an element of another card or formulation with stiffness or mass on it (a spring, a bushing, a point mass, a
  `ClassicFormulation` bar);
- a relation that names it as an independent DOF.

The couple of a point moment then acts on the mean corner rotation, as in the reference (document 34, section 6). A
spring sees the same rotation.

**Excluded rotations.** Every other rotation component of a shell grid point is excluded from the f set. It goes in a
new exclusive DOF set, `x` ("formulation-excluded"), which is not a support: it is not reported among the
constrained DOFs or their forces. After each solution, and for each eigenvector, the solution asks the formulation to
fill these components with the mean corner rotation (`MixedHybridModel::fillGridRotations`), so that the displacement
tables have them. Observer relations are not used everywhere because a corner rotation depends on all the unknowns of
the element: about 1000 terms per grid point. That is too many for the m set of a large model.

**Held or dependent rotations.** A rotation component held by a support, or made dependent by a user relation (a
rigid element, a multipoint constraint), has no observer relation: it is read along the edges whose two grid points
have it, and tied to the mean rotation of the shells about what those edges do not take (section 5.6). A warning
(`rotation-not-transmitted`) names a grid point whose dependent rotation no unknown of the shells is free to follow;
another (`rotation-not-held`) counts the grid points whose held rotation is in that case.

### 5.5 Formulation relations

The ties of section 3.4 and the observer relations of section 5.4 are linear relations dependent = Σ c × independent,
the same form as the rigid elements, the multipoint constraints, the fasteners and the glue. They enter
`constraints/RigidElimination` as one more source, `constraints/FormulationRelations`, built per constraint set:
which observer relations exist depends on the supports and relations of the set. Then:

- `RigidElimination` resolves chains as it does today (an observer relation may have a tied DOF among its terms);
- `MsetCouplings`: an element group adds couplings for a dependent DOF of a formulation relation only when one of its
  element matrices names that DOF. The rule for the user relations is unchanged, so that models without the new
  formulation keep their pattern;
- multipoint constraint forces (`computeMpcForces`) are not reported for formulation relations;
- the rows of a `RigidInterpolation` name the unknowns of the faces of the solids it holds
  (`RigidElementEquations::build`, `FormulationModel::readForcesOverFaces`; section 7): a row of the element is the
  forces that a unit load of its reference grid point gives its grid points, read as those of a load set are. The
  grid points of solids that are the corners of no face it has whole stay points, as do all of them when its equations
  are solved for grid points (its dependent DOFs given), and a warning counts them (`interpolation-on-solid-points`). A
  mass, a spring or a stiff element at the reference grid point then couples every unknown of these faces, about 50
  per face at degree 4: such an element on hundreds of faces makes a dense block of the matrix that its grid points
  alone did not. A `RigidBodyStar` has no such block;
- a relation of the user that makes dependent a DOF the formulation already ties is refused (`dependent-twice`), as
  today.

### 5.6 Supports

A support is stated at grid points; the formulation reads it along the edges and faces (document 34, section 5;
document 35). For each constraint set the formulation derives supports of entity DOFs, added to the s set by
`SpcSet` as derived DOFs, with their values:

| Held at both grid points of a shell edge | Entity DOFs held |
|---|---|
| translation along a direction | the displacement moments of the edge along it |
| rotation about the edge axis (t in the span of the held rotation axes) | the edge rotation |
| rotation about the conormal μ, with the normal translation held | the shear γ · t of the edge |
| rotation about the conormal μ, with the normal translation free | the moments of the rotation about μ along the edge, as relations (below) |

- The edges read: the external edges (the reference's rule), and an edge inside the shells one of whose two grid
  points is inside them too, so that a line of supports across a plate holds the plate along it (the model files
  state supports at grid points only; the reference states such supports on the edges). An inner edge between two
  grid points of the outline is not read: the diagonal of a triangle at a corner, or the edge across a strip one
  element wide, joins two supported sides, and holding it would hold the shell between them.
- Solids: an edge of the skin whose two grid points hold a translation direction holds its edge functions along it;
  a face of the skin whose grid points all hold it holds its face functions.
- Supports at two grid points of one edge hold the edge between them, but for those whose reaction the loads alone
  give ("Determinate supports" below), which hold their grid points only.
- Grid points with line elements hold Λ as stated.
- An entity DOF that follows another through a tie is held through it, never directly.
- Enforced values (`EnforcedMotionConstr`) are carried along the edge as by a rod: linear along the chord, cubic
  Hermite across it with the rotations held at both grid points. The edge rotation takes W² θ · X_τ with θ linear
  along the chord. Rotations held with values that do not move the edge as a rigid body with the translations held
  there (the rod leaves the line between the displacements of its grid points by more than 1e-6 of its length times
  the largest rotation held) bend the edge between its grid points: the edge takes them at its grid points only, and
  their effect falls as the edges are shortened (a rotation about the conormal held with the normal displacement:
  the shear of the edge is held at zero, so the rotation is the slope of the deflection along it). One `support-note`
  warning counts such edges and names the first.
- A soft support of a shell with transverse shear (an outline edge that holds the translation along the normal of
  the shell and not the shear γ · t: the rotation about the conormal is free) on an element deeper than 4
  thicknesses across the edge (`ShellPart::EDGE_LAYER_DEPTH_RATIO`; the depth is the area of the element over the
  length of the edge, twice that for a triangle) is counted, and one warning `edge-layer-not-resolved` gives the
  count, the first edge and the largest depth: the edge layer of section 3.6 is not resolved there. The results are
  not changed. Kirchhoff and membrane-only shells have no such layer and are not counted, nor is an edge of a shell
  on solids, which follows their skin.

Determinate supports. A support whose reaction the equilibrium of its body gives from the loads alone (each of the six
of an isostatic body, or the only one along a direction) states the place of its grid point. Its reaction is zero in
every self-balanced state: it may not strain the body. Read along the edges, three supports at the corners of one
element held its sides straight: in constant bending its slopes were 5 % too small along the bending and 22 % too large
across it. So
(`assembly::DeterminateSupports`):

- which they are: with R the rows of the held components of the body on its six rigid motions and G = RᵀR, the
  translation h is determinate when R_h G⁻¹ R_hᵀ = 1 (to 1e-8), that is when its row is independent of the others. Only
  a body whose six motions are held is looked at, and only a closed one (`elements::ModelBodies`): nothing but supports
  holds it. A scalar spring to the ground or between two places, an equation of a multipoint constraint, the supports
  of inertia relief and a trim open it. Fasteners and glued contacts join all the bodies into one;
- an edge or a face does not read them;
- in statics their reactions act as the forces at the grid points do (section 7): along an edge whose two grid points
  have such a support along one direction, as a traction linear along its chord; over a flat triangular face of a solid
  whose three have one, as a traction linear over it; at the grid point otherwise. They are known before the solution,
  r_h = −m_hᵀ P with m_h = G⁻¹ R_hᵀ the rigid motion that moves h by 1 and leaves the other supports at rest. Each adds
  to the loads r_h (T_h − e_h), T_h the loads of the unit force spread (`FormulationModel::spreadReactions`) and e_h
  the unit force at the grid point: no resultant, so that the reaction reported is the whole one. Without this, an
  element pulled by one side and held at two corners of the other would take two concentrated forces there, where the
  two forces on the loaded side are read as a traction. The part of P that acts at h alone (a force at that grid point,
  not read along an edge) is left out of r_h: it goes to the support directly;
- in modes, in buckling and in a trim they hold their grid points, or are read along the edges (a trim, and the parts
  of a superelement run, whose supports are never determinate); the preload of a buckling analysis is a static case.

Four supports along one direction at the corners of one element are redundant: they hold its sides. A plate meant to
stand on its four corners needs a mesh of two elements a side at least.

Directions. The reference states supports in global axes. Here the held components are in each grid point's CD
system, and an edge or a face holds the directions its grid points share:

- the basic axes that lie in the span of the held CD axes of every grid point are held as supports of the entity DOFs
  (the table above);
- a held direction d that is no basic axis and is the same at every grid point of the edge or face (a rectangular
  CD turned from the basic system, the cutting plane of a sector in a cylindrical CD: a plane of symmetry in any
  orientation) is no support of one DOF. The trace along d of each displacement function l follows the chord,
  Σ_c d_c·q_(l,c) = m_l(a)·(u_a · d) + m_l(b)·(u_b · d) on a shell edge and Σ_c d_c·q_(m,c) = 0 on the functions of
  an edge or a face of solids (`FormulationModel::supportRows`), and these rows are eliminated as relations, each
  written on the component of the function along which d is largest (`FormulationConstraints::eliminateRows`). The
  rotations held about axes that are no basic axis are read by the spans of the held axes: the edge rotation where
  the tangent lies in both spans, the shear where the conormal does;
- a direction that differs between the grid points (a cylindrical CD along a circle: the radial direction turns) is
  held by the grid points only; the edge between them is free along it, and a warning counts such edges
  (`support-not-carried-along-edge`). Holding both directions of the plane they turn in holds the edge (their span
  is the same plane at both grid points). The relation u(s) · d(s) = value along such an edge is later work
  (section 14);
- a direction is the same, and a tangent, a conormal or a normal of an edge lies in the span of the held axes, to
  within 1e-4 rad: these directions come from the coordinates of the grid points, and coordinates written with
  seven significant digits put an edge a thousandth of the size of the model that far from the plane its grid points
  were meant to lie in. A direction that turns along an edge turns by the angle of an element and stays apart;
- the two grid points of an edge may state what they hold differently: one by basic axes (a clamped grid point
  whose CD is the basic system), the other by directions that are no basic axis (the next grid point, on a plane of
  symmetry turned from the basic system). The edge holds what the spans of their held axes share: the translation
  along a shared direction by the relation above, the grid point of the basic axes entering by its basic
  components; the rotations by the spans of both. An edge or a face of solids whose grid points hold a direction
  some by a direction of their own and the others by their basic axes is held along it the same way;
- both grid points of an edge of shells may hold a rotation with a part in the surface that the edge does not take:
  an axis oblique to the edge, neither its tangent nor its conormal in the span of the held axes. The grid points hold
  that part through the mean rotation of the shells (below), and one `support-note` warning counts such edges.

Rotation about the conormal with the normal displacement free. Along an edge the rotation of the shells about its
conormal μ = t × ν is θ · μ = ν · ∂_t u − γ · t (the rotation of section 5.4, `rotationRowsOf`, read on the edge: the
trace of the displacement and the shear of the edge alone, nothing of the interior or of the other edges). Where the
conormal lies in the span of the rotation axes both grid points hold and the normal displacement is free, the edge
holds it to θ_held · μ, θ_held linear along the chord between the values of the two grid points, by its moments
∫ (θ − θ_held) · μ P_l W = 0 for l = 0 to p, the degree of θ · μ along a straight edge (`ShellPart::supportsOf`). The
rows name the unknowns of the edge and the held rotations of its grid points; they are eliminated as relations with the
rows of the directions above (`FormulationModel::supportRows`), each on the shear of the edge. Before, the edge left
this rotation to the grid points; a reading of the components the edge touched then tied it to the mean rotation of the
shells at some of them and to none at others (an edge oblique to the axes of the CD system touches every component),
and a strip whose end held the rotations about its axis and about the end edge did not turn at all, along the basic
axes as well as turned by 45°. Now the deflections of that strip are the same at 0°, 30°, 45° and 90° to 1e-8. Holding
the rotation about its axis alone, its end deflection on 8 × 4 cells (1.998e-4) is that of `ClassicFormulation` on
32 × 16 (1.998e-4), where a tie of the mean rotation at each grid point gave 1.905e-4, with a dense row per grid point
(five times the run time of a ring that holds its three rotations).

Reactions. The force of a held entity DOF is reported at the grid points of its edge or face as forces and moments
with the same resultant force and moment (`DerivedSupportDof::reactionTo`, the map of the grid point force balance,
section 10.1): the reported reactions balance the applied loads in force and in moment, along a curved edge too
(the map that carries the held values along the chord is not exact for a rotation of a curved edge: it gives the
values, not the reactions).

Relations of the model. A grid component that a relation of the model makes dependent (a rigid element, a multipoint
constraint) is read along the edges and faces as a held one is: an edge whose two grid points have a component held
or dependent follows them. Its entity DOFs that the supports alone do not hold become dependent on those grid
components, by the map that carries the values of a support along the edge (`FormulationConstraints`, the relations
"that follow"): a rigid element on the grid points of the rim of a hole, or along a line of grid points, moves the
edges between them rigidly, as it moves the straight sides of `ClassicFormulation` elements. Such an edge must
move with its grid points in every rigid motion, or the relation would act as a link to the ground. It therefore
follows only when its two grid points have their three translations held or dependent, and, where it is curved (its
points off its chord), their three rotations too: its trace is then that of the chord plus θ × δ, δ the offset of
the edge from its chord and θ the rotation between its grid points (two translations do not tell the rotation about
the chord, which moves the points of a curved edge). An edge that lacks them keeps to its grid points: its own
unknowns stay free. An edge of shells between two grid points that a glued contact ties is not read this way: each
of these grid points follows its own point of a face, the edge between them is no rigid side, and it follows the
face under it along its length (section 5.10; carried along its chord it stays straight on a face that bends). The
relations of the formulation name the independent DOFs of the model's relations in place of their dependent ones
(`FormulationConstraints::addRelation`), so that no relation of the formulation chains through a relation of the
model, which the condensed path may eliminate elsewhere.

Rotations the edges do not take. A rotation of a grid point of shells that a support holds, or a relation makes
dependent, is tied to the mean rotation of the shells there (the rotation of section 5.4) about what its edges do not
take: Σ_s d_s·(W_s·u − θ_s) = 0, W_s the row of the mean rotation and θ_s the grid component (held, with its value, or
dependent). Each such row is written on one unknown of the shells (the largest coefficient
among the entity DOFs that nothing else determines and no other relation reads; the rows eliminated one after the
other), a relation as any other. On a coarse mesh the observer relations of the grid points beside it (a moment on one
of them) may read every unknown around a held rotation: the row then takes one of those, which closes no loop as long
as it names no dependent DOF itself, as the row of a held rotation never does. The directions d:

- a dependent rotation: each of its components that no edge reads (a rigid element joined to the shells at one grid
  point turns them, about their normal too);
- a held rotation: the directions of the span of the held components that lie in the plane of the shells (their
  common normal, `FormulationModel::commonShellNormal`), less the axes its edges take there. The rotation about the
  normal is the rotation of the membrane field in its plane, which the same support leaves free on a shell without
  drilling stiffness: the rotation about the normal held at every grid point of a plate, written to remove that
  singularity, stiffens nothing;
- a held rotation at a fold, or at a grid point that holds its rotations alone (no grid point joined to it by an
  edge holds a rotation): each held component, less the axes its edges take there. The six components held at one
  grid point hold a plate as a free body.

The axes an edge takes at its grid points (`FormulationModel::takenRotationAxes`, from `ShellPart::supportsOf`): its
tangent where it holds its rotation; where it holds its shear with the normal displacement, the conormal of each of its
shells whose normal displacement is held; where it holds the rotation about its conormal by the rows above, that
conormal; each where it lies in the span of the held rotation axes. The axes taken are brought into the span of the
candidate directions (those of the list above, orthonormal), and the candidates out of their span are tied
(Gram-Schmidt; a direction is in the span when its part out of it is below 1e-3 of its length, `TAKEN_RATIO`). An
axis's part out of the candidates is nothing a tie would hold: the tangent of a curved edge leaves the plane of the
common normal by the kink of the surface read there, and that part tied a direction near the normal (a hemisphere of
triangles held on its planes of symmetry moved by 2e-6). By direction and not by component: an edge oblique to the
axes of the CD system reads every component of a rotation held about it, and leaves the others to the grid point. The
part of a held value out of what the edges and the ties hold (about the normal of the shells, at a grid point neither
at a fold nor alone) is not held: one `support-note` warning counts such grid points and names the first. A tied row of
a held rotation that no unknown of the shells is free to follow is left out: one `rotation-not-held` warning counts such
grid points.

The translations of a mid-side grid point of shells (section 4.1) that a support holds or a relation makes dependent
are tied the same way to the point of its edge.

### 5.7 Rigid and affine fields

Several parts of the solver build a field over the g set from the positions of the grid points:

- the inertial loads (`loads/InertialLoads`: GravityLoad, AccelFieldLoad, AccelNodeLoad, RotationalForceLoad as
  Mgg × a);
- the rigid-body modes D (`relief/RigidBodyModes`);
- the grid point weight generator;
- inertia relief;
- the effective masses of SOL 103.

On entity DOFs these fields are not zero: a uniform translation has edge coefficients on a curved edge (P = c W), and
a rotation has edge rotation values. The formulation therefore gives the field of every affine displacement
u(x) = b + A x on its entity DOFs (`MixedHybridModel::affineField(A, b, out)`), with the rotation unknowns taken from
the skew part of A. Every builder of such a field calls it after filling the grid rows. Tests: Mgg × (rigid
translation) gives the total mass on each axis, and D gives zero strain energy (section 13.4).

### 5.8 Singularities

- Entity DOFs do not enter the automatic constraint of singular DOFs: the formulation has no singular entity DOF
  except through a real mechanism, which the factorisation and `MechanismShapes` report. The exceptions are the
  membrane-only and bending-only shells (section 4.1) and the functions across a rod alone: the formulation itself
  holds the entity DOFs that no element stiffens, as derived supports of zero value in every constraint set (a
  support that holds one with a value along an edge takes precedence). Of the entities whose shells are all
  membrane-only or bending-only (`ShellPart::unstiffenedUnknowns`):
  - the shear of an edge none of whose shells has a transverse shear, and the interior shear of a membrane-only
    shell;
  - the rotation about an edge none of whose shells carries moments, unless a line on it turns it (its diagonal
    terms there above 1e-14 of its largest: not a rod without torsion constant);
  - the singular directions of each displacement function (an edge function l, an interior function) that no solid
    follows: the eigenvalues of the 3 × 3 block of the stiffness of the shells of the entity and of the lines on the
    edge, on the three components of the function, below 1e-8 of the largest (the default threshold of the grid
    points). The s singular directions V are held by the s components C that maximise |det V_C|, as the singularity
    processor of the grid points does. They lie along those components on a flat membrane or plate in a plane of
    the basic system; otherwise the displacement of the function keeps a part along them that carries no stress,
    which an information diagnostic counts (`unstiffened-directions-held`). On a curved surface the membrane
    stiffens the normal (and the bending the tangent directions it turns): nothing is held there.
  A membrane-only shell whose structure is a mechanism stays one (an open cylinder of membranes ovalises freely, a
  stiffener on a membrane edge twists about its axis): the factorisation reports it.
- The grid rotations of section 5.4 follow its table; the excluded set x is outside the free set before the
  singularity processor runs.
- The pivot ratio test of the factorisation (matrix diagonal over factor diagonal above `MaxDiagonalRatio`) reads, at
  an entity DOF, the diagonal of the elements' own stiffness when it is below that of the reduced matrix
  (`linalg::FactorOptions::referenceDiagonal`, `FsetSolverOptions::unreducedStiffness`): a stiff spring on the
  rotation of a grid point of shells puts k·c² on the diagonal of every unknown of its observer relation, though it
  stiffens one combination of them, and the test would read the others as mechanisms. A true mechanism at an entity
  DOF is still reported. The units and the interface of the condensed path keep the matrix diagonal.
- The ratio of an entity DOF may be ten times `MaxDiagonalRatio` (1e8 at its default). The diagonal of a function of
  an edge or of an interior is a bending stiffness at the scale of its element, which grows as the mesh is refined
  where the stiffness of the structure does not: the ratio measures the refinement of the mesh before it measures a
  mechanism. Measured on a cantilever plate bent out of its plane (length 6, width 0.2, thickness 0.1; 6 × 1
  quadrilaterals of degree 4 cut in two, four, eight, twelve, sixteen and twenty-four each way): the largest ratio
  is 6e6, 3e7, 1e8, 2e8, 5e8 and 1e9, where the grid points of the classic formulation stay at 3e5, and the tip
  deflection is exact to 4e-5 up to 1e8, then off by 9e-4, 4e-3 and 1e-2. Beyond the allowance the test fails the
  model, as it should: **in bending, a mesh whose elements are much smaller than the thickness loses the digits of
  the results** (the loss grows as the square of the ratio, and faster at a higher degree: at degree 2 the same
  plate is exact to 1e-4 on 192 × 32 elements). A coarser mesh or a lower degree is the answer; the formulation is
  meant for elements larger than the thickness.

### 5.9 Refusals

Phase 6 lifted the refusals of the first phases: the condensed path with its Craig-Bampton reduction, its load groups,
its recovery in sequence and its cache (section 5.11), external units (section 5.13),
superelements (section 5.14) and the design derivatives (section 5.15) take a model of the new formulation. A
fastener, a weld or a glued contact on an element of the new formulation is not refused: it reads the element through
section 5.10.

Each of them joins the formulation's elements to something that acts on grid points (a plugin's matrices, a part
reduced on its boundary) or differences them with respect to the positions, so each refuses, with a diagnostic, what
grid points alone cannot carry: an edge or a face whose unknowns would be joined at its grid points only, a rotation
of a shell grid point that something stiffens while no stiffness of the formulation acts on it there, a shape whose
derivative would need that of the formulation's relations (sections 5.13 to 5.15).

The grid point force balance takes the formulation (section 10.1), and a rigid element or a multipoint constraint
whose dependent DOF is a rotation of a shell grid point ties the shells to it (section 5.6).

A pressure of the preload follows the surface in buckling and in the modes of a prestressed structure: its load
stiffness, the symmetric part of −∂f/∂u, is a facet of its own (`computeFollowerStiffness`: `ShellPart::followerStiffness`
on the surface of the grid points, `SolidPart::followerPressureStiffness` on a face), added to the differential
stiffness for the pressures the analysis gives (`assembly::PreloadState`).

### 5.10 Point interpolation facet

Phase 6 adds the motion of a point of an element as a linear combination of its DOFs, grid and entity. It is a
function of the formulation model rather than a facet of the families, since the elements that read it (fasteners,
welds, glue) know the pierced element by its ID or its face, not by a batch row:

- `FormulationModel::shellPointMotion(elementId, point, samples)`: the displacement and the rotation of the shells
  where a fastener or a weld pierces them. Each sample is a point of a shell, placed by the shape functions of its
  card that the fastener piercing table gives, Σ N_j r_j / Σ N_j, r_j the reference corner of a corner grid point
  and the middle of its edge for a mid-side grid point (the shape functions of a card reproduce the linear
  functions of its parameters: on a flat element of straight sides this is the point itself). The rotation is that
  of the shell (θ = ν × β + ω ν, section 5.4), and the translation is carried rigidly from the point X of the
  surface to the piercing point P: u_P = u(X) + θ × (P − X), exact for every rigid motion.
  The motion is the weighted mean of these over the footprint of the fastener
  (`input/tables/PiercingFootprint.hpp`, `FastenerPiercingTable::meanFootprint`): the square of the area of its
  cross-section (side (√π / 2) D, FastenerProp or WeldProp D) about the point, in the tangent plane of the shells
  there, its sides along those of the pierced shell, sampled at its 3 × 3 Gauss points. Each of them is placed on
  the shell that holds its nearest point, the pierced one or a shell up to two rings of elements around it that
  continues its sheet (so the mesh may be finer than the fastener); a point on a side shared by several shells is
  read on each of them with an equal share of its weight (the rotation of the shell is not single-valued there),
  and a point the shells do not hold (a fastener on a free edge) is left out. The reason: a point load on a shell
  is singular (the displacement in the plane under a point force and the rotation under a point moment grow
  without bound as the elements resolve them), so the motion read at the point alone depends on the mesh and on
  where the point falls in it. Measured on two plates of ShellQuad4 joined by one fastener of 4 mm (shear
  compliance, the fastener on a grid point and inside an element, on 4, 8 and 16 cells of 30, 15 and 7.5 mm): 2.23
  and 1.42, 2.70 and 1.59, 3.37 and 1.79 (×10⁻³) at the point alone; 1.63 and 1.41, 1.68 and 1.56, 1.70 and 1.66
  over the footprint (1.73 and 1.72 on 32 cells), where the two places come together as the mesh is refined. On a
  grid point of a symmetric joint the footprint lies in the elements all around and keeps the symmetry (read in one
  of them, four corners that should lift alike lifted by 1.14, 1.27, 1.27 and 1.39). Without a diameter the one
  sample is the piercing point.
  The `ClassicFormulation` ties a Fastener, and a Weld of the forms PartPatch and ElemPatch, over the same square
  by its four corners (`elements/fasteners/PiercingInterpolation`, `interpolateFootprint`), with the same reading
  of the shell: the translation of the sheet, the rotation of the shell about the axes of its plane (the rotations
  of the grid points, by the shape functions) and the rotation of the sheet in its plane (from the translations of
  the corners). On the same plates its compliance is 1.39 and 1.23 (×10⁻³) on 8 cells of 15 mm, 1.44 and 1.49 on
  32 cells, 1.68 and 1.59 on 128 cells of 0.9 mm.
- `FormulationModel::facePointMotion(faceGridRows, shapeValues, point, rotation)`: the motion of a point of a face of
  a shell or of a solid (the primary face of a glued contact), placed the same way on the shell or on the reference
  shape of the solid (the functions of its kernel at that point; the interior fields of a modal analysis vanish on a
  face). A solid whose lines or faces are curved (section 3) is read at the point of its own face closest to `point`,
  the point in space that is tied there: between the grid points its lines leave the facet of the card, and the
  coordinates of a point of the facet are those of another point of the face. Read there, a flat joint whose mesh
  lines are kinked, or two rings of solids one in the other, resisted three of the six rigid motions. A point the
  facets give to one element may lie across a curved line, in the next one: the functions of the first are carried on
  past its side, by a quarter of the face at most, and a rigid motion or a uniform strain stays exact. Two curved
  surfaces of different cells do not coincide; the gap between them stays in the tie (`glue-gap-kept`), and with it
  a small resistance to the rigid rotations (7 and 10 Hz on two half rings of 60 × 40 × 10 mm of 3 × 6 and 2 × 4
  cells, whose first other mode is at 13.8 kHz). A solid gives its translations, and the rotation of its surface when
  `rotation` asks for it (the interface layer and the offset shells below). A shell gives its translations, its rotation
  (θ = ν × β + ω ν) and the point X of its surface there: a point glued at S, off the surface, moves by u(X) + θ × (S − X), so that
  the glue follows a rigid motion whatever the gap between the two mid-surfaces (two plates glued 4 mm apart: 2e-13 of
  the largest translation, against 0.97 % with the translations of the surface alone). At a point of an edge of the shell the
  rotation about the edge is that of the edge, its rotation unknowns a(s) = Σ_l a_l P_l(2s − 1) over W² |X_s|, in
  place of that of the displacement of the element (`ShellPart::pointRowsOnEdges`; at a corner, the rotation about
  the two edges of the shell there): the unknowns of the edge are the rotation about it in this formulation, one
  value for the shells of the edge, and the one a support holds. The slope of the displacement of an element across
  a clamped edge is not zero at a point of it: read there, the grid points of a layer glued beside a clamp moved by
  3e-7 to 5e-7 m along a strip whose clamp gives zero, and the layer slipped at its end.
- `FormulationModel::boundaryTraces(gridRows)`: the edges and faces whose grid points are all among the given ones,
  each with points of its own and its unknowns as functions of the motion of those points:
  - an edge of shells, with the points of its rule (2k + 4) and its unknowns as moments of the motion
    (`ShellPart::edgeMoments`): the displacement unknown (l, c) is ∫ W u_c P_l(2s − 1) ds, the rotation unknown l is
    (2l + 1) ∫ W² (θ · X_s) P_l(2s − 1) ds, as the supports along an edge take them (section 5.6);
  - the interior of a shell, with the points of the rule of the element and its interior displacement unknowns as
    the projection that gives the element its map (`ShellPart::interiorMoments`): with u = P / W, the interior
    coefficients of P are G⁻¹ ∫ N_interior (W u − Σ_boundary N_i x_i), what the corners and the edges carry taken
    out;
  - an edge or a face of the skin of the solids, with the points of its projection (12 along an edge, 10 per
    direction on a face) and its functions as the projections of ties 1 and 2 (`SolidPart::skinTraces`): the
    coefficient m of an edge is Σ_p a(m, p) u(s_p) + a0[m] u(lower grid) + a1[m] u(higher grid), that of a face
    Σ_p b(m, p) (u(c_p) − Σ_i φ_i(c_p) u_i − Σ_kn φ_kn(c_p) q_kn), what its grid points and its edges carry taken
    out. An edge or a face that follows a shell or a line (section 3.4) is left to its tie.

The glue of the edges and faces (`GlueMethod` = `PointTie`). This contact ties grid points, and the elements of this
formulation have unknowns along their edges and over their faces that the grid points do not hold. An edge of shells
between two grid points of the glued surface that lie on a face (tied, or left to a support that holds them) is
therefore tied along its length: each of its displacement unknowns is made the same moment of the motion of the face
under the edge, Σ_g w_g (u(X_g) + θ(X_g) × (S_g − X_g)), every point S_g of the rule of the edge projected on the
primary faces as a grid point is and read by `facePointMotion`; with GlueOption 3 or 4, on the face of a shell, its
rotation unknowns are made the moments of the rotation of the face, Σ_g w_g θ(X_g), so that a single line of tied grid
points carries a moment (the rotation of the edges along the line is that of the face). An edge one of whose points no
face takes keeps its own unknowns, as an unknown a support or a tie holds keeps to that. `assembly/GlueConstraints`
computes these rows (`boundaryRow`) and `assembly/FormulationConstraints` takes them as relations of the formulation, in
the place of the edges that follow a relation of the model: the condensed path, the design sensitivities and the
elimination see them as they see those. The edges and the faces of the skin of glued solids are tied the same way: each
of their functions is made the projection above of the motion of the face under it (a solid has no rotation unknown).
The interior displacement unknowns of a glued shell whose corners are all on the glued surface follow the face too, by
the projection above: the whole displacement of the glued sheet is then that of the face under it, and only its shear
and rotation unknowns stay its own.

Measured against closed forms on strips of 200 × 40 × 2 mm glued face to face, ten cells of 20 mm under twelve of
16.7 mm (`wasm/test/validation/glue.test.mjs`, section 5; the ratio to the closed form, `ClassicFormulation` then
this formulation):

| Joint | Classic | Mixed hybrid |
|---|---|---|
| cantilever of two glued layers, both clamped: end deflection | 1.013 | 1.000 |
| the same, the upper layer held by the glue alone | 1.039 | 1.003 |
| the same, the two layers on one mid-surface (they bend side by side) | 0.996 | 1.000 |
| lap splice under an end force: end deflection | 1.022 | 1.004 |
| lap splice pulled along its length: stretch | 1.000 | 1.008 |
| web glued by its rotations on a thick skin, pushed at its top | 1.000 | 1.009 |
| first frequency of a simply supported beam of two glued layers | 0.979 | 0.999 |

The second row on other meshes (cells of the lower layer by cells of the upper one): 1.004 and 1.003 on 10 × 2 and
20 × 4 cells that face each other, 1.003, 1.003 and 1.003 on 10 × 2 by 12 × 3, 20 × 4 by 24 × 6 and 40 × 8 by 48 × 12,
1.004 and 1.013 on 12 × 3 by 10 × 2 and 24 × 6 by 20 × 4. What the earlier ties gave on the cases of the table:

- the grid points alone, the edges between them free: 1.015, 1.280, 1.000, 1.042, 1.094 and 0.976 (no web: a
  single line of tied grid points was a hinge). The layers slip between their tied points, and a layer held by the
  glue alone beside a clamp slips at its end (1.157 and 1.087 on cells two and four times smaller);
- the edges carried along their chords, as between the grid points of a rigid element: 0.719 for the first row,
  0.398 for the third and 1.167 for the frequency. The edges of the glued layer stay straight on a layer that
  bends;
- the grid points and the edges, the interiors of the glued shells free: 1.001, 1.007, 1.000, 1.006, 1.008, 1.009
  and 0.997 (1.012 to 1.003 and 1.016 on the other meshes of the second row).

The relations of the edges and of the interior of a glued element have hundreds of terms each, tens of them coupled
to one another through the element: `assembly/MsetElimination` sums Gmᵀ·K̄mm·Gm over the coupled dependent DOFs
first (K̄mm·Gm, then the product with Gmᵀ) in place of pair by pair, which costs the product of the lengths of two
rows for every pair. The cantilever of the table then takes 5 s for 27 (8 s with the interiors free, pair by pair),
and the same one on 40 × 8 cells under 48 × 12, 116 s for 626.

Most of these terms are zero: a function of the primary element that vanishes on the edge a point of the rule lies on, a
moment the rule makes orthogonal to a function. Computed, they are the rounding errors of their sums. On two plates
glued face to face cell on cell, of 8 × 6, 12 × 10 and 20 × 16 cells, they were 88 % of the terms the rules give, all
below 1e-11 of the largest term of their row, and every other term was above 1e-6 of it. Kept, they coupled every
dependent DOF to hundreds of others. `GlueConstraints` drops a term below 1e-10 of the largest of its row
(`ROUND_OFF_SHARE`): the DOFs these rows name are all lengths (the grid translations and the unknowns of the elements,
whose functions are dimensionless on the reference element), so the terms of a row compare, and a term dropped weighs
less than 1e-10 of the largest in its relation. On two plates of 20 × 16 cells glued cell on cell the relations
eliminated keep 13 terms each in place of 234, the matrices 0.42 million blocks in place of 1.06 million, and their
first ten modes take 5.7 s in place of 24.7 s (0.86 s for the plate in one shell). The displacements of the plates
clamped at one end and loaded at the other moved by at most 8e-10 of the largest (12 × 10 cells), their frequencies by
at most 4e-10, within the convergence of the eigenvalues (1e-10).

Cells that do not lie on one another leave fewer zeros: an edge of a secondary cell crosses primary elements whose
functions do not vanish on it. A true term can also be as small as a rounding error, at a point of the rule near the
line where a function vanishes. A plate of 12 × 10 cells under one of 9 × 7 cells, of 10 × 8 distorted cells, of
9 × 7 cells cut into triangles, of 20 × 16 cells or of a square of 7 × 7 cells turned by 30°, and a plate of 16 × 12
cells under one of 6 × 5, keep 27 % to 54 % of their terms; under the turned square, true terms go down to 1e-10 of the
largest of their row and rounding errors up to 1e-11. Their modes take 11 % to 33 % less time (9.6 s for the plate of
20 × 16 cells on that of 12 × 10, against 0.86 s for one plate of 20 × 16 cells), and their frequencies and
displacements move by at most 5e-10.

Two blocks of solids of 100 × 40 × 20 mm glued end to end, sections of 1 × 2 cells under 2 × 2, 2 × 2 under 3 × 3
and 3 × 3 under 2 × 2, against the cantilever of the two together: 0.995, 0.996 and 1.007 with `ClassicFormulation`,
1.002, 1.001 and 1.003 with this formulation (1.002 in one piece). With the edges and faces of the glued block
following their tied grid points alone, as they follow a support, this formulation gave 1.170, 1.084 and 1.311: the
face of the other block is held at the grid points of the glued one only.

A force at a grid point dents a sheet in its plane around the point, and these elements resolve the dent: a line of
grid point forces at the end of a strip moves 0.045 where the bar gives 0.020 over the last cell (the splice of the
table is read one cell before its loaded end). The rotations of a glued grid point are not tied themselves: the
elements of this formulation do not read them, and neither does the glue.

An offset shell is glued where its surface is: every point, of a grid point or of the rule of an edge or of an interior,
is moved by the offset to the middle surface before it is projected on the primary faces. What is tied there is the
middle surface of the shell, on its own fibre. With o the way from a point S of the reference surface to the middle one,
the unknowns, which are those of the reference surface, follow

    u(S) = u(X) + θ(X) × (S + o − X) − θ_s × o,

θ_s the rotation of the fibre of the glued shell itself. A shell glued on the face of a solid is tied by the point X of
that face, half its thickness and its offset away: u(S) = u(X) + θ_s × (S − X), a solid having no rotation of its own to
carry the point with. Tied by its reference surface, a shell slipped on a shell by the difference of the two rotations
times o, and kept a lever arm on a solid.

θ_s has to be read from unknowns that the glue does not make dependent, while the displacement of the glued shell is what
it determines. The fibre is therefore written on its own unknowns and on the rotation Ω of the surface under it
(`FormulationModel::fibreRotationAt`, `BoundaryTrace::fibres`):

    θ_s = Ω + θ_γ + Σ_i d_i (r_i − t_i · (Ω + θ_γ)),

θ_γ the part of the rotation that the shear unknowns of the element give, r_i the rotation unknown of each edge the
point lies on about its direction t_i, and d_i the vectors with d_i · t_j = δ_ij (one edge at a point along it, two at a
corner, none inside): about its edges the fibre turns as they do, elsewhere as the surface plus the shear. Ω is the
rotation of the surface of the primary face, from its displacement alone (n × ∇u and the rotation in its plane): the two
surfaces are one at the joint, and their fibres differ by their shears. In the place of t_i the rows take what r_i reads
of a rigid rotation at the point: t_i itself from the degree 3 on, and at the degree 2, whose edge rotations hold that of
a curved edge by its moments alone, the value that keeps r_i − t_i · Ω at zero (with t_i, a sheet offset by twice its
thickness on a cylinder had two rigid body modes at 2 and 11 Hz for a first frequency of 4 684 Hz). No system is solved,
no unknown of the glued shell follows itself, and a rigid motion is exact. At a grid point the rotation is the mean over its glued shells,
weighted by the square of the cosine between their normal and the arm.

Two sheets of 0.06 glued over a cantilever of length 1 deflect within 1e-3 of the joint without offset, for an offset of
up to four thicknesses away from the joint and for an isotropic sheet as for a laminate soft in transverse shear (up to
1.4 and 2.5 times before the fibre was read). Free shells of different cells glued on one another or on a solid, flat or
on a cylinder, keep their six rigid body modes and, on flat meshes, their first frequency within 2e-3
(`wasm/test/validation/offset-glue.test.mjs`).

The interface layer. This formulation makes its glued contacts by it, unless the model parameter `GlueMethod` is
`PointTie`, which gives the ties above. The layer (`InterfaceLayer`) ties nothing: it is elastic, joins the two surfaces
over their common area (`elements/glue/GlueLayerElement.hpp`), and `facePointMotion` gives the motion of both of them at
each of its points, u(X) + θ(X) × (x − X), x the same point of space for the two: a rigid motion opens no gap. The
edges, the faces and the interiors of the elements then keep their own unknowns. The rotation of the surface of a solid
is θ = −Σ_j (n × ∇N_j)(n · u_j) + n Σ_j ½ (n × ∇N_j) · u_j, N_j the functions of its kernel and n the normal of the
face. The layer needs neither body to have the finer mesh, and the two half rings above have their six rigid body modes.
`wasm/test/validation/glue.test.mjs` holds the joints of the table with it (section 6) and compares both ways on plates
of different cells (section 7). It is the default here because the elements are accurate on cells so large that the
error of the point tie between two meshes, 17 to 48 % of a first frequency, was the largest of the model ([interface
layer](comparing-solvers.md#the-interface-layer)). Its elements go where the elements of the model go: the condensed
path puts each in one of the units it joins (`solutions/common/GlueLayerPlacement`), the superelements take those of
each part, an external unit those between two elements of its zone (section 5.13), and a design changes them with the
sections of the two elements they join (section 5.15).

The fastener elements (`elements/fasteners/FastenerConnection`, through `resolveSideMotion`), the rows of the GA and
GB grid points (`assembly/FastenerConstraints`) and the glue (`assembly/GlueConstraints`) use them when the
formulation has the element, in place of the shape functions of `ClassicFormulation`: their matrices and relations
name entity DOFs, which the assembly and `RigidElimination` take as any DOF. A side with no element of the
formulation (a Weld face given by grid points, an element of another card) keeps the classic interpolation, over
the translations of grid points: such a tie loads the shell at points, and gives a joint more compliant than the
same joint read over a footprint (`wasm/test/validation/fasteners.test.mjs`, sections 8 and 9).

The elements of this formulation resolve the sheets between the fasteners: a stringer fastened to a skin at the
centre of each cell is not the stringer merged to the skin, as it is with ClassicFormulation elements as large as
the pitch (which have no shape left to part from each other once tied at their centres), but what the
ClassicFormulation gives on cells several times smaller (within 4 % of cells cut in 8 × 8 with rivets; the same
suite, section 7). The
element views carry the formulation model with the entity layout (`ElementBatchView::formulation`).

### 5.11 The condensed path

The static condensation of components (SOL 101; `reduction/`, `solutions/sol101/CondensedStatics`) takes the
formulation: each unit condensed onto its boundary, the interface problem solved, the units recovered, the results
those of the full path to round-off. Exposed by `api::AnalysisSettings::condensation` and, in JavaScript, by
`modelFromReader(oor, deck, { condensation: true })` (the component tables of the reader) and
`run(model, "statics", { condensation: "all" })`; the units are the components of the reader.

Entity nodes as points. The condensed path names its points by ID. A node of an entity (section 5.1: an entity is
split into nodes of at most six DOFs) takes the ID `DofMap::entityNodeId(node − firstEntityNode())`, a negative
number that no point of the input format has (`DofMap::nodeIdOf`, `DofMap::findNode`); its DOFs are labelled
`UnitPointKind::EntityNode`, components 1 to 6. The plan graph, the units, the boundaries, `K*` and the interface
problem take them as points.

The units take the entities of their elements. The components of the reader are made of elements and grid points; the
planner gives the plan the entity nodes of each element (`reduction::ElementEntityNodes`, from the groups of the
connectivity). An entity node is on the boundary of its unit when another unit or an element of no unit holds it (a
fastener that reads a pierced shell, section 5.10), and when its constraints vary between the subcases (below). The
interface elements reach the others through the matrices of their elements, as any point
(`PlannedUnits` reached points).

Relations. Each relation of the formulation is a relation of the plan of its own, keyed by its dependent node
(`reduction::formulationRelationKey`): eliminated inside its unit like a rigid element, or at the interface when a
point of it lies outside the unit (an observer relation at a grid point shared by units). A relation eliminated
inside a unit whose dependent DOF is on the boundary puts its independent points on the boundary, a point held in
every subcase included (`BoundaryPromotion`): the interface eliminates it again there.

What the subcases share. The units are condensed once for every subcase. `CommonConstraints` builds the formulation's
constraints of each constraint selection as the full path does (SPC set with derived supports, the model's
relations, `FormulationConstraints`): the derived supports and the excluded DOFs count with the supports (an excluded
DOF of every subcase is held in the units, without a reaction to report), the relations every selection has with the
same terms bit for bit are eliminated in the units, and the nodes of the relations, excluded DOFs and derived
supports some subcases only have are boundary points. Each constraint set then builds its own constraints at the
interface: its relations (those the units eliminate are left out, but at their boundary points), its excluded DOFs in
the x set (held at the interface, not reported), its derived supports.

After the recovery. Every unit of a model with the formulation is recovered: the excluded rotation of a grid point is
the mean of every shell there, which may lie in several units (`FormulationConstraints::fillExcluded` on the case's
g-set displacements, which the batches fill whole, in sequence too). The recovery unit by unit
(`GroupInputs::visitUnit`: each unit's recovery made once for every case and its results handed over alone, with the
memory mode `low_memory`, envelopes and no per-case table: `run(model, "statics", { condensation, envelopes,
keepsCaseTables: false })`) takes the formulation too. Each unit fills the excluded rotations of its interior points in
its own displacements (every shell there is the unit's) and keeps, per case, the values of its interior DOFs that its
elements at the interface's grid points have (`CondensedStatics::listKeptDofs`); the cases' vectors take them before
their excluded rotations are filled, and the stresses of the grid points of solids are made at the unit's interior
points with the unit, at the interface's points from the cases' vectors (`output::GridPointStressScope`). The reactions
of the derived supports
are carried to their grid points (`SpcSet::carryDerivedReactions`) and the formulation's relations are left out of
the multipoint constraint forces, as on the full path. Brought back to the gauge of the FreeBodySupport DOFs (inertia
relief solved on six farthest translations), the displacements move by the rigid motion on the entity DOFs too, with
the formulation's fields (`assembly::addRigidMotion` with `entityRigidModes`). The rigid-body modes of the units and of
the interface
(inertia relief, mass properties) take the formulation's rigid fields on the entity DOFs (section 5.7,
`UnitModel::entityRigidModes`). The singularity processor leaves the entity nodes out (section 5.8).

The eigenvalue analyses and the trim. Normal modes (the modal layout: the planner numbers the entities of that
analysis, `CondensationPlanner` taking the analysis kind) and buckling reduce the units by Craig-Bampton, with every
fixed-interface mode kept the roots of the full path; the trim condenses them statically with the structural points
of the splines retained (`trimRetainedPoints`). Their constraint sets build the formulation's constraints as the
static ones do (`CondensedStatics::formulationConstraintsOf`: the relations, the excluded DOFs filled in the
eigenvectors and in the trim's displacements, the derived supports with their reactions). Exposed by
`run(model, "modes" | "buckling" | "aeroelastic", { condensation })`; `condensation.modeCount` is the count of
fixed-interface modes per unit (0: those below the cut-off).

The cache. The key of a unit (`reduction::CacheKey`) names its entity nodes by their IDs and DOF counts, and mixes in
what the formulation reads around the unit's elements (`FormulationModel::describeSurroundings`: the elements of two
rings around its grid points, with their IDs, cards and the IDs and positions of their grid points, and the geometry
declarations of the model): the normals and the curves the unit's elements read come from their neighbours, which may
lie in other units, and the declarations come from the program, which O_o_Model's stamps do not see. A change of the
declarations condenses every unit again. Exposed by `condensation: { cache }` with `solver.condensationCache()` (in
memory).

### 5.12 The streamed path (removed)

Phase 6 gave the formulation a full path streamed (SOL 101: the full path's equations solved without a factor of the
whole model, the outputs made region by region). It was removed from the solver in December 2026, for every
formulation, with its setting (`streamed`). Measured natively on twelve threads on a cantilever plate of
quadrilaterals of degree 4 with transverse shear, it ran in a quarter of the memory of the full path at about three
times its time, and in a twentieth at ten times (11.9 million unknowns within 3.6 GiB of budget in 21 minutes, where
the full path of 3 million takes 14.9 GiB and 24 s), and it refused meshes the full path takes (its pivot ratio test
had no allowance for the entity DOFs, section 5.8). A model whose factor does not fit the memory is solved on the
condensed path (section 5.11), part by part.

### 5.13 External units

An external unit (`solutions/sol101/ExternalUnitPath`) replaces the elements of a zone by a plugin's matrices on the
grid points of its contour. Exposed by `run(model, "statics", { externalUnits })`, each unit given by its zone and its
matrices (`api::ExternalUnitSettings`).

- The entities that only replaced elements act on are held (nothing acts on them any more). A load on them (a
  pressure on a replaced shell) is refused (`external-unit-formulation-loads`): the plugin's load source takes loads of
  grid points.
- An entity that a replaced element and a kept one share (an edge or a face across the contour) is refused
  (`external-unit-formulation-contour`): the plugin's matrices act on grid points, and the edge functions of the kept
  shell would be joined to nothing between them.
- An element of the interface layer between a replaced element and a kept one is refused
  (`external-unit-glue-contour`), for the same reason.
- At a contour grid point whose shells are all replaced, the rotation (and the translations of a mid-side grid point)
  that the formulation would read from their unknowns, held now, is an ordinary unknown
  (`ExternalUnitPath::undeterminedDofs`): the plugin's matrix gives it, or it is held at zero where the matrix has none.
  A grid point with shells of both sides, whose rotation is the mean of all of them, is refused
  (`external-unit-formulation-contour`).
- The plugin's matrix may act on any other component of its contour grid points: they count as used elsewhere (section
  5.4), so that the rotation of a shell grid point it stiffens is an observer relation; the m-set couplings of the dense
  block are added to the node graph (`ConstrainedSystem`, for the superelements too).

### 5.14 Superelements

A part (`solutions/superelements/PartReduction`) is its own model, reduced on the grid points it shares with the
residual structure; exposed by `solver.runSuperelements(residual, parts, "statics" | "modes")`.

- A part builds the formulation's constraints of its subcases (`CommonConstraints` with its connectivity's stiffened
  components): its relations are eliminated in it, those of its glued contact included, its excluded DOFs held in it
  and filled at its recovery, its entity nodes interior to it. An excluded DOF is no support: it is not held in the
  residual structure.
- Refused before any part is reduced: an edge or a face that a part and the residual structure (or two parts) both
  have (`superelement-boundary-formulation`), whose unknowns would be joined at its grid points only.
- Refused after the reduction: a component of a boundary point that a part's formulation excludes while an element of
  the residual structure stiffens it (`superelement-boundary-rotation`): the part has no stiffness on the rotation of
  its shell grid points. A part joined through translations, or through line elements of the part (their rotations
  are unknowns), is taken.
- The rotation of a boundary point that a part's formulation determines (the mean of the part's shells there), on
  which no element of the residual structure acts, is taken from the part's recovery into the residual's vectors
  before its tables are made (`copyDeterminedStatics`, `copyDeterminedModes` of `SuperelementSolution`): both tables
  give the structure's rotation there. Where shells of the residual structure meet the part's at a grid point, the
  residual's table gives the mean of its own shells and the part's table the mean of the part's.
- The residual structure builds its SPC sets with the formulation's derived supports and fills its excluded DOFs, as
  the full path does.

### 5.15 Design derivatives

The semi-analytic sensitivities (`design/sensitivity`) difference the facets of the elements on the snapshots of the
design point with one designed quantity moved; the families of the formulation offer `Facet::Derivatives` with every
computation changing (the default `FieldUse`).

- Every snapshot of a perturbation builds its own formulation model (its own index), and the element sets and the DOF
  map of the sensitivities take the entities (`elements::formulationEntitiesOf`, static layout); the analysis keeps
  the g-set displacements of its subcases (`StaticOptions::keptDisplacements`): no table holds the entities.
- The systems solve with the formulation's constraints: the relations, the excluded set, the derived supports; a
  solution's excluded DOFs are filled (`SensitivitySystem::fromEquations`), and a weight on an excluded DOF (a
  response that reads the rotation of a shell grid point) is moved onto the DOFs it is filled from
  (`FormulationConstraints::moveExcludedWeights`, the transpose of the fill), for the adjoint method, on the
  right-hand sides made sparse too (`AdjointColumns::reduceToEquations`).
- An element of the interface layer of a glued contact reads the thickness, the offset and the moduli of the two
  elements it joins, and the unknowns of their edges and faces: a field or a shape that reaches one of the two reaches
  the layer (`design/sensitivity/GlueLayerNeighbours`). The faces that meet are found once, in the model, and the
  snapshots of a design share them; whether a point is of the layer is measured on the shells as they were found
  (`input/tables/GlueLayerGeometry`), so that no point appears or goes with a thickness. The move of a grid point of a
  glued face is refused.
- A shape reaches the elements whose geometry reads the grid points it moves (`FormulationModel::readGridRows`: the
  two rings of describeSurroundings), not only those that have them.
- A shape also moves the formulation's relations, u_m = Σ c_mj(v)·u_j (ties, observer relations), and the fill of its
  excluded DOFs, u_x = W(v)·u: u = T(v)·u_n. So does a field that moves the middle surface of a shell glued by the
  point tie off its grid points (its offset, a ply of a laminate whose bottomOffset is given), by the rows of the glue;
  the grid points tied and the faces they are tied to are those of the model given, whatever the design.
  Their rows on each side of the perturbation come from that side's formulation model and glued contact
  (`FormulationConstraints::relationsOn`, `withGlue`, `fillExcludedOn`), and differences give, per subcase
  (`SensitivityComputation::addFormulationShapeTerms` and `addGlueTerms`, `MovingRelations`):
  - D = ∂u/∂v at fixed u_n: D_m = Σ (∂c_mj/∂v)·u_j + Σ c_mj·D_j on the dependent DOFs (the chains of the relations
    followed), D_x = W·D + (∂W/∂v)·u on the excluded ones;
  - the pseudo-load −K·D − (∂C/∂v)ᵀ·μ = −K·D − Σ_m λ_m·∂c_mj/∂v, λ the forces of the relations (K·u − P on their
    dependent DOFs, through the chains), so that Tᵀ·K·T·du_n = Tᵀ·(q − K·D − ∂Cᵀ·μ) and du = T·du_n + D;
  - the explicit part w·D of every item (its weights before the excluded ones are moved), the SPC force items given
    back the share −K·D of that pseudo-load (their explicit part reads it), a compliance −scale·(K·u − P)·D (its weights
    are scale·K·u, not scale·P).
  The roots take the same derivative of the reduced problem (`EigenItems::addMovingRelationTerms`): with D_a the
  derivative of mode a at fixed φ_a,n, a cluster's projection along the shape takes D_aᵀ·R_b + D_bᵀ·R_a, R = (K − λ·M)·φ
  in vibration and (K + λ·K_d)·φ in buckling (the force of the relations on the mode); the constraints, Kgg, Mgg or
  K_d of each solve are made once.
- The reactions of the determinate supports along the edges (section 5.6) follow the loads and the positions: for a
  field that leaves the geometry they are those of the derivative of the loads, for a shape their differences on the
  perturbation's sides (`SensitivityComputation::addReactionLoadRate`, `addReactionLoadDifference`).
- Where a shape bends a straight line of the mesh (a grid point of a straight edge moved across it), the reading of
  the surface changed branch: the control point of the conic of an edge sits over the middle of a straight chord,
  and at a ratio of the two end slopes as soon as the edge bends by any amount, however small. The edges took another
  parametrisation at once, and the gradient along such a shape was 55 to 14 600 times the derivative of the analysis
  (a plate of 4 × 2 to 16 × 8 cells, one grid point of its free edge moved, statics and frequencies). That ratio
  fades below a turn of the edge of 0.02 rad (`endSlopeBulge`: the smooth step of the turn, 1 from 0.02 rad on, so
  that the reading of a curved edge is unchanged), and the gradient is that of the differences to 1e-4 on the
  plate in statics, 3e-3 for the frequency on 16 × 8. The weights of the normal of the mesh lines and of the local
  fit at a grid point (`fit`), both exact on a regular mesh, still change at once along a shape that bends a regular
  curved mesh: on a panel of radius 10 meshed 4 × 2, the gradient of the deflection along the normal move of an inner
  grid point is 4 % off its differences.
- The derivative of a buckling factor through its preload needs φᵀ K_d(e_k) φ for every DOF k of an element. The
  shells and solids of the formulation give it in one pass per element and mode
  (`ElementFamily::differentialStiffnessPreloadGradient`): K_d is linear in the stresses of the preload, which are
  linear in its unknowns, so the gradient is the transpose of the stress maps applied to the products of φ with the
  second variations of the measures (`geometricStiffnessGradient` of the shell kernel, `VolumeKernel::geometricGradient`).
  The lines form K_d of each of their DOFs, which are few (`EigenItems`).

## 6. Kernels and numerics

- **Reference data.** Spaces, dual bases, quadrature rules and face and edge function tables are built once per shape
  and degree, immutable, shared between threads (built under a lock or at start).
- **Element functions of the solids.** The minimum-norm inverse of the trace matrix uses a cyclic Jacobi eigen solver
  with a relative threshold of 1e-12 of the largest eigenvalue. Do not substitute a general-purpose singular value or
  eigenvalue routine without testing it on the cases of document 35, section 4: the reference found two routines of a
  general library wrong on these matrices (reconstruction error 2.3e-5; eigenpairs 4e-2 off on a nearly diagonal
  matrix with a double eigenvalue). Each construction checks that the traces are reproduced (residual below 1e-8),
  and refuses the element otherwise.
- **Moment compliance M_σ** of the shells: equilibrated (diagonal scaling) before its Cholesky factorisation. On
  elongated elements its diagonal spans many decades.
- **Value-gradient-Hessian scalar** for the second variation: a small forward-mode type over the local variables of
  a point (17 on a shell point, 8 on an edge point: the derivatives of the position and the shear). `shells/SecondOrderScalar` is a related type; a separate one is
  fine.
- **Determinism.** No result may depend on thread scheduling. Loops over quadrature points and assembly into an
  element matrix run in a fixed order.
- **Rule of a shell element.** The matrices of a shell (stiffness, mass, the operators of its recovery, its thermal
  loads and geometric stiffness) are integrated on a rule chosen from its shape, of 6 to 2k + 4 points per direction,
  k the degree of the shell (`chooseShellPoints`). The integrands are polynomials times factors of the geometry of the
  element: its area element, the maps of the membrane strains and of the moments to the local frame, the Christoffel
  symbols, the normal, the section laws where the thickness varies or the section is offset. On an affine element those factors
  are constants and a small rule is exact; elsewhere a Gauss rule converges on them by a constant factor at each
  point, the faster the nearer the element is to an affine one. The choice measures it on the element: the integrals
  of those factors against polynomials of degree 8 in each coordinate (the highest the element multiplies them by)
  are formed on the rules of n and of n + 1 points, and the first n for which none changes by more than 1e-10,
  relative to the integral of the absolute value of its factor, is the rule of the element; an element that does not
  reach it keeps 2k + 4. Everything else of the shells stays on 2k + 4 points: the map of the surface, the lines on
  their edges, the supports, the pressure and edge loads, the geometry report. Measured on 34 curved, warped and
  distorted meshes (cylinders, spheres, hyperbolic paraboloids, twisted strips, of 2 × 2 to 8 × 8 quadrilaterals or
  triangles, regular or with their grid points moved by 30 % of a cell): the displacements, the stresses and the
  eigenvalues are those of 2k + 4 points on every element to 3e-11. An affine element takes 6 points, a curved
  element of a regular mesh 7 to 9, a distorted one 8 to 12. The `geometry-report` gives the number of shells on
  each rule.
- **Cost.** The reference measured about 6 ms per solid tetrahedron (stiffness, one thread). Elements are built in
  parallel through `base::ThreadPool`, by ranges as every facet is. Measured in the WebAssembly package on one thread
  (i5-12400F), a static analysis with the stresses of a cylindrical panel under pressure, supported on its outline:
  1.5 s for 256 quadrilaterals, 17.5 s for 2 304 (0.4 s with `ClassicFormulation`), 4.0 s for a plate of 1 024
  quadrilaterals and 1.9 s for one of 1 152 triangles, and 26.8 s for ten modes of 1 024 quadrilaterals. With 2k + 4
  points on every element (the rule above not chosen) the same runs take 2.0, 22.3, 6.3, 3.0 and 34.6 s; with the
  grid points of 1 024 quadrilaterals moved by 10 % of a cell, 8.9 s against 10.3. A quadrilateral of degree 4 takes
  about 3 ms to build on 2k + 4 points, and the choice of its rule 0.1 to 0.3 ms. On 2 304 quadrilaterals the
  factorisation takes the largest share of the time. Beside the rule of each element, what keeps the cost there, none
  of which changes a bit of the results:
  - the shells are prepared and built on the thread pool when the model is set up (their maps, their unknowns,
    their rules, then their matrices: each from the part alone, so that the threads change nothing of them), the
    assembly forms the costly elements in small pieces (`ElementFamily::elementsPerAssemblyPiece`: four shells, one
    solid, where 128 classic elements make a piece), the stiffness and the mass of a kept element are read where they
    are kept, and the reading of the surface keeps the fans it walks and gathers the grids of a fit once for a fan,
    in hashed tables. The geometry report and the rounding of the edges are read on the pool as well, the
    connectivity of the system forms the elements in the pieces of the assembly, and the rigid motions of a shell
    read the tables of its edges alone. The mass of a point is formed from what the displacement and the rotation
    are (u = Σ φ_i U_i, β = −Σ (ν · U_i) ∇φ_i + Σ γ_k v_k, section 3), not as products of their full rows: the same
    terms, each within 1e-12 of its size (the load of a weight of 512 triangles from 34 ms to 27 ms).
    Measured natively on twelve threads on the roof of Scordelis and Lo in triangles of degree 4, a static analysis
    under its weight: 55 ms to 17 ms on 4 × 4 cells, 193 ms to 52 ms on 8 × 8, 620 ms to 196 ms on 16 × 16 (0.4 to
    0.6 ms an element, against 0.03 to 0.09 ms for a `ClassicFormulation` quadrilateral); the reading of the surface
    of 512 triangles from 124 ms to 34 ms. On one thread the same runs gain a quarter (the reading, the mass). The
    report of the run of 16 × 16 gives 194 ms: 112 for the set-up (341 on one thread), 27 for the load of the
    weight (99 on one thread: it goes through the mass matrix), 24 for the factorisation and 13 for the assembly;
  - what was left on one thread, or kept the threads waiting, now runs on the pool: the reading of the surface (the
    curves of the edges by pieces of edges, the first normals and the conditions of the agreement of the normals of
    the triangles; its caches are tables cut into slices, each under its own lock, and the reading is the same to
    the last bit whatever the threads), the surfaces of the elements, the rigid motions of the shells (built with
    the part where it has a pool; the six rigid motions on the unknowns of the entities are formed once for a run
    and kept with its map of the unknowns), and the matrices of an element are stored in blocks that each thread of the pool keeps and takes again
    (`base::RecycledBlocks`: an element allocates 33 blocks of 16 KB to 64 KB, for which the heap of the system
    takes one lock; with the heap alone the load of a weight took longer on twelve threads than on six). Measured
    natively on the same roof in 4 608 triangles of degree 4 (i5-12400F, six cores and twelve threads, on which a
    loop that only computes runs 5.1 times faster on six threads and 7.2 times on twelve):

    | Threads | 1 | 2 | 4 | 6 | 12 |
    |---|---|---|---|---|---|
    | Before | 4.75 s | 3.09 s | 2.32 s | 2.08 s | 2.16 s |
    | Now, a first run | 4.59 s | 2.69 s | 1.74 s | 1.48 s | 1.25 s |
    | Now, run again in the process | 4.49 s | 2.55 s | 1.64 s | 1.40 s | 1.18 s |

    3.2 times faster on six threads and 3.8 times on twelve (2.3 and 2.2 before); 512 triangles take 175 ms on six
    threads and 147 ms on twelve (215 and 192 before), and the runs above on twelve threads 15 ms on 4 × 4 cells,
    43 ms on 8 × 8 and 152 ms on 16 × 16 (0.3 to 0.5 ms an element; 0.18 ms at degree 3 and 0.11 ms at degree 2 on
    16 × 16, against 0.06 ms for a `ClassicFormulation` quadrilateral on that mesh). On six threads the builds of the elements run 4.0 to 4.6
    times faster than on one, the reading 3.0 times, the load of the weight 3.2 times, the factorisation 2.5 times.
    (The run of the table writes the displacements alone: it does not keep the operators of the stress recovery,
    next item; a run that asks the stresses takes 1.59 s and 1.36 s on six and twelve threads before their
    recovery.) What stays on one thread, about a quarter of the run on six threads (0.4 s, in pieces of 10 to
    70 ms): the memory the run gives back when it ends (the stored stiffness matrices, the elements kept: giving
    it back on the pool was measured slower than on one thread, 115 ms against 87 ms), the derivation of the
    supports, the cards and the description of the shells, the components the supports determine in the results, the product of
    the stiffness by one vector, the inertial loads, and the symbolic part of the factorisation;
  - the large blocks of the run (its factors, fronts, matrices and result arrays) are kept when they are released
    and handed to the next request of their size, in this analysis and in the next of the process
    (`base::KeptBlocks`, [memory kept between analyses](large-models.md#memory-kept-between-analyses)): on six
    threads the subtrees of the factorisation had every thread at work, each 2.4 times slower than on one thread
    with fresh blocks, 1.3 times with kept ones. The kept blocks stay within the peak of the blocks in use, so that
    the peak memory of the process is that of a run that keeps nothing; an application may let them add to it.
    Measured in alternation on the run of the table repeated in one process, twelve threads: 1 to 3 % faster with
    the blocks kept within the peak (1.27 s to 1.25 s, its recovery 26 %), 6 % with the blocks kept beyond it
    (1.19 s, its factorisation 13 % too);
  - an element is built once: the part keeps it whole while 128 MB last, then with the operators of its stress
    recovery alone (about 0.2 MB a quadrilateral, up to 1 GB), so that the recovery, the thermal loads and the
    geometric stiffness read it; a use that needs neither the stiffness nor the mass builds it without them, and
    the mass of an element the part does not keep is built alone (it reads the map and the section of the
    element, none of its other matrices). A static analysis on the full path that asks no result of the elements
    (no stress, strain, force, strain energy, grid point force nor stress at the grid points) and keeps nothing
    for a later one does not keep those operators beyond the first 128 MB: nothing would read them, and memory
    written for the first time is what the threads do worst (on the reference PC, blocks of 1 MB allocated,
    written and released run 2.6 times faster on six threads than on one, where a loop that only computes runs
    5.1 times faster). For 4 608 triangles of degree 4 that is 920 MB less to write and to give back: measured in
    alternation, 1.59 s to 1.49 s on six threads and 1.36 s to 1.25 s on twelve, the same displacements to the
    last bit. A reader that comes after all (an output asked later on the same model) builds its element and
    keeps it then. The
    kernels of the solids are kept the same way, within 3 GB and a quarter of the memory the run has left, their
    bytes reserved in its memory budget (a quarter of them with their stiffness, the others without it);
  - the condensed path (section 5.11) builds an element once too. The connectivity of a model whose stiffness
    matrices nothing keeps reads the unknowns of its elements without building them
    (`ElementFamily::appendStiffnessDofs`); the load vectors of the elements are kept while the
    units are condensed (the weight of a shell is formed once for the model, where each unit formed it again); the
    cost estimates of the units and the elements of a unit are computed on the pool; the interface and the couplings
    of the enforced unknowns read their blocks with a cursor (`SymmetricBlockAccess::BlockCursor`) in the place of
    three searches a term. The model of the formulation is built once for the cut, the plan and the analysis: the
    first static analysis takes the planner the units were made with, its index and its memory budget
    (`api::KeptPlanner`). A complete static run without inertia relief nor cache assembles no mass for its units
    (`reduction::UnitModel::assemblesMass`), the plan makes the symbolic analyses its caller reads alone, and on
    several threads the solver cuts two units a thread where the model allows (`api::automaticUnitBytes`). Measured
    natively on a stiffened cylindrical panel (a skin, 7 frames and 14 stringers glued to it by `PointTie`, 2 532
    quadrilaterals of degree 4, 230 602 unknowns, its weight, the displacements of every grid point; the reference
    PC of the table above):

    | Path | 12 threads, before | 12 threads, now | 1 thread, before | 1 thread, now |
    |---|---|---|---|---|
    | Condensed, 23 units (40 MB a unit) | 6.6 s | 2.3 s | 21.4 s | 7.9 s |
    | Condensed, the units of the solver | 11.4 s (2 units) | 2.3 s (27 units) | – | 7.3 s (one unit: the full path) |
    | Full path | 1.7 s | 1.7 s | 6.6 s | 6.6 s |

    The largest difference between the displacements of the condensed path and those of the full path, relative to
    the largest displacement, is 2e-8 (1.8e-8 with 27 units, 1.1e-8 with 23). The full path stays the fastest on
    shells glued to one another, whose interfaces are wide, and it is the path of an analysis that asks no
    condensation; the condensed path is for the model whose factor does not fit the memory, the results asked on a
    part of it and the reanalysis ([condensation](condensation.md)). What its time holds on twelve threads with 27
    units: the cut 0.45 s (the model of the formulation 0.3 s of it), the plan 0.1 s, the condensation of the units
    1.2 s (the builds of the elements for the most part), the interface problem 0.4 s, and 0.2 s to give back the
    model when the run ends;
  - what an element reads at its points whatever the field is formed once for the element (the membrane functionals,
    section 3.1), products are formed on the columns that are not zero and on one triangle where they are symmetric;
  - the functions of a reference point (a corner rotation, the geometry report, an edge support) read the weight and
    the map of the element, not the tables of its rule; the rigid motions of the shells are kept for the affine
    fields an analysis asks one after the other;
  - a polynomial of the reference spaces knows the extent of its coefficients (25 of 144 at degree 4).

## 7. Loads

| Load | Treatment |
|---|---|
| PointForceLoad, PointForceLoadAlongLine, PointForceLoadNormal | on the grid translations; along the edges of the outline of the shells whose two grid points carry a force, then over the faces of the solids whose corners all carry one, as a traction (below) |
| PointMomentLoad, PointMomentLoadAlongLine, PointMomentLoadNormal | along the edges of the outline of the shells whose two grid points carry a moment, as a couple per length (below); on Λ at grid points with lines; on the mean shell corner rotation elsewhere (observer relation, section 5.4); refused at a grid point with solids only (no rotation) |
| ShellPressureLoad, FacePressureLoad on shells | pressure facet: along the normal of the element surface, corner values interpolated on the element; with a direction (CID, N1-N3), a traction |
| FacePressureLoad on solids | pressure facet on the face named by `faceNodes` |
| PointsPressureLoad | as today (forces at the grid points) when the face is not a face of the formulation; on a shell or solid face of the formulation, through the pressure facet (phase 2 for shells, 5 for solids) |
| BeamDistributedLoad | line-load facet: on lines alone, forces and couples per length; on lines on shell edges, the edge loads of the reference (force on u, couple about the edge on the edge rotation, couple about μ on −β · t); a couple about the shell normal is refused, as in the reference |
| GravityLoad, AccelFieldLoad, AccelNodeLoad, RotationalForceLoad | Mgg × a with a on entity DOFs from section 5.7; the recovery adds the particular stresses of the body force in solids (section 10.3) |
| NodeTemperatureLoad, DefaultTemperatureLoad, PlateTemperatureLoad, LineElemTemperatureLoad | thermal facet: free strains of the shells (mean and gradient), of the lines (axial and gradients), of the solids |
| AxialDeformationLoad | free axial strain of the lines (phase 4) |
| EnforcedMotionConstr | section 5.6 |

Forces along the outline of the shells (`ShellPart::forcesAlongEdges`, `FormulationModel::readForcesAlongEdges`,
`LoadVectorBuilder::edgeForcesOf`; not in the reference). A program writes a traction along an edge as forces at its
grid points, which are its consistent loads on elements with straight sides and linear traces. On a continuum of
degree k such a force is a concentrated force (section 3.6): a plate compressed by forces at the grid points of two
edges has, on 2 × 2 elements of degree 4, a critical load 4.8 % under that of the uniform compression. The forces
of one load set (its own cards: a combination reads each of its sets apart, then scales and adds) are therefore
read along the edges, as the supports are (section 5.6):

- an edge is read when one shell has it and both its grid points carry a force of the set. A force at a grid point
  none of whose edges is read stays a force at the grid point: a force alone on the outline, any force inside the
  shells. A force at a mid-side grid point of an 8- or 6-node shell stays a force at that grid
  point too: of the consistent forces of a traction on such an edge, a sixth at each corner and two thirds at the
  mid-side grid point, only the corner parts are read as a traction (later work, section 14);
- the traction is linear along the chord of each edge read, q = (1 − c) q_a + c q_b at the chord fraction c, with one
  value per grid point: it is continuous where the outline goes on;
- the values are those whose consistent forces are the forces given: Σ_j M_ij q_j = f_i for each grid point i, with
  M_ij = Σ_edges ∫ N_i N_j ds, N the two linear functions of the chord fraction of an edge and ds the length of the
  edge as read. A uniform traction, or a linear one, written as consistent forces is read back exactly, whatever the
  lengths of the edges. The system is solved by conjugate gradients on each component (its matrix scaled by its
  diagonal has a condition number under 3);
- at a corner of the outline (its tangent, that of the edges as read, turns by more than 10° at the grid point:
  `ShellPart::OUTLINE_CORNER_ANGLE`; or more than two read edges meet there) each side has its own value, and the
  force of the corner is shared between the sides: each takes what continues the uniform traction of its next grid
  point (the force of that grid point over half the length of its edges, times ∫ N ds of the corner on the side),
  and the rest is shared equally, among the sides whose next grid point is a corner too when there are some. The
  forces of a biaxial traction, or of a shear flow around a panel, are read back exactly;
- the traction acts at the point of the chord and is carried rigidly to the point of the edge: the load of an edge
  is that of the force q and of the couple (x_c − x) × q per length, x_c the point of the chord and x that of the
  edge. The couple about the edge works on the rotation of the edge, that about the conormal on −β · t, that about
  the normal on the rotation of the edge line in the surface, −μ · du/ds. For a rigid motion the work is that of q at
  the point of the chord, which is linear along it: the resultant force and moment of the loads are those of the
  forces given, on a curved edge too;
- the loads act on the translations of the grid points and on the displacement, shear and rotation unknowns of the
  edges. The applied load table gives them at the grid points with their resultant (section 10.1): its rows at the
  grid points of an edge read differ from the forces of the cards, with the same sum. An information
  `forces-read-along-edges` gives, for each load set, the count of forces and of edges read;
- the moments of the load set are read the same way and apart from its forces, as a couple per length linear along the
  chord of each edge: its part about the edge works on the rotation of the edge, that about the conormal on −β · t,
  that about the normal on the rotation of the edge line. The consistent moments of a uniform or linear bending moment
  along an outline are read back exactly; left at the grid points, they are concentrated moments, whose rotation grows
  as the mesh is refined (the rotation of the loaded side of a plate in constant bending was 65 % too large on 2 × 2
  elements). At a corner none of whose sides continues a moment (a mesh one element wide), the moment is shared by its
  parts about the tangents of the two sides, for the bending moment of a side turns about that side. An information
  `moments-read-along-edges` gives the counts, and `point-moments-on-shells` those of the moments left at grid points;
- a force that is not read so stays a concentrated force at its grid point. At a grid point of a shell that no line
  element has, an information `point-forces-on-shells` counts these forces for each load set and names the loads that
  spread them (`ShellPressureLoad`, forces at both grid points of an edge): a comparison that loads a surface by
  nodal forces otherwise reads the dimple at each loaded grid point as an error of the element.

Forces over the faces of the solids (`SolidPart::forcesOverFaces`, `FormulationModel::readForcesOverFaces`; not in the
reference). What an edge is to the shells a face is to the solids: the forces that a program writes at its grid points
are the consistent forces of a load spread over it, and each alone is a concentrated force, under which a grid point
sinks into elements of degree k. The forces of a load set that the edges of the shells leave, and the rows of a
`RigidInterpolation`, whose weights are the forces it gives its grid points, are read over the faces:

- a face of the skin that follows no shell is read when each of its corners carries a force of the set, or is a grid
  point of the element. A force at a grid point none of whose faces is read stays a concentrated force, counted by the
  information `point-forces-on-solids`;
- the traction is q = Σ_j N_j q_j on the faces read, N_j the functions of the corners, with those of the mid-side grid
  points that carry a force too (the serendipity functions, for any of the mid-sides);
- its values are those whose consistent forces are the forces given, Σ_j ∫ N_i N_j dA q_j = f_i, with one value per
  grid point. The consistent forces of a uniform or a linear traction, on linear or on quadratic faces, are read back
  exactly. The system is solved as that of the edges;
- where several sides of the solids carry forces (the faces on each side of the sharp edges of the skin), the force
  of a grid point they share does not say its part on each. The uniform tractions of the sides that fit the forces
  best are taken out first (least squares, of least ∫ |q|² among the fits), and the rest is read with one value per
  grid point: a block pulled by forces at all its corners, one element long, is pulled on its two ends alone, and
  every uniform state of stress is read back exactly;
- on a curved face the traction acts on the surface and the forces at the grid points: the moment of the difference,
  ∫ (x_c − x) × q, x_c = Σ_j N_j X_j the point of the grid points, is given back by the traction α × (x_c − its mean)
  on the face, which has no resultant force. The resultant force and moment are those of the forces given, hence the
  rigid motions of the solids are read exactly by an interpolation element;
- the loads act on the translations of the corners and on the functions of the edges and of the faces. They are linear
  in the forces. An information `forces-read-over-faces` gives the count of forces and of faces for each load set.

With these rules a mass held by a `RigidInterpolation` on the end face of a free block of 40 × 20 × 20 gives a first
elastic frequency within 3.1 % of that of 24 × 12 × 12 `SolidHexa` of the `ClassicFormulation`, from 2 × 1 × 1 elements of
every shape on (both move by 2 % as the mesh is refined: the weights of the element are its grid points').

A following pressure (load stiffness in buckling) is described in section 5.9.

## 8. Mass and modal analysis

- The mass is the consistent mass of section 3, whatever `CoupledMass` asks: a lumped form of hierarchical and hybrid
  unknowns has no meaning (section 15, decision 4). An informational diagnostic says so when `CoupledMass` asks for
  the lumped mass.
- `WeightToMass` is applied by the assembler, as today. NonStructMass sets add mass per area or length through
  `MassOptions::addedNonStructuralMass`.
- SOL 103 uses the modal layout (section 5.2). Eigenvectors are filled as in section 5.4 before their tables are
  written.

## 9. Buckling

- The preload is solved in the static layout, the eigenproblem in the same layout: the shell interiors are kept in
  both, and the solids have no interior fields in either.
- `computeDifferentialStiffness` gives the second variation of the shells (membrane, moments, kinks) with the
  stresses recovered from the preload, the axial-force term of the lines, and the initial-stress matrix of the solids
  with their stresses (thermal part included). On a coupled section the moments r of the remainder of the coupling
  (section 3.8) are recovered at the points of the rule, and their membrane forces B D⁻¹ r join those of the
  preload.
- Offsets: under `OffsetDefinition ElemOffsetsOnly` the classic families refuse an offset element in buckling; the
  new formulation carries offsets in its section law and is not refused.
- A shell whose material is off the surface of its grid points (an offset, or a laminate whose bottomOffset puts it
  off its reference surface) has its geometric stiffness on the middle surface of its material, at z from the grid
  surface, as the other shells (shell-quad4-formulation.md, section 12; not in the reference): the membrane term on
  the displacement u_m of that surface, N : (∂_α u_m · ∂_β u_m), N the membrane force of the preload at the points of
  the rule (with the temperatures of the preload case), and the bending and kink terms with the moments about the
  middle, m − z N (z N carried to the moment space by the compliance, M_σ⁻¹ ∫ Sᵀ D⁻¹ z N dA: exact where z N is a
  moment field of the element). About the grid surface the moment z N over the second variation of the bending
  measure and of the kinks is not the work of the membrane force on the displacement of the middle surface: on a C0
  surface their difference is a sum over the edges.
- The gradient of the middle surface is the one the element measures. Point by point the middle surface is u + z β,
  β the change of the director, but it is not continuous (its component β · μ across an edge jumps by the kink, which
  the moments read), and its gradient is not the strain that the energy holds. With κ̃ = D⁻¹ m the curvature of the
  moment field that the bending measure pairs with (m = S M_σ⁻¹ G x, G the pairing without the moment of the
  coupling, whose remainder keeps a stiffness of its own, section 3.8), the energy of a section A, B, D about the grid
  surface is ½ e · A e + e · B κ̃ + ½ κ̃ · D κ̃: the strain at the distance z is e + z κ̃, e the Regge interpolation
  of the membrane strain. So, at each point of the rule:
  - the symmetric part of the tangential gradient T_IJ = e_J · ∂_{e_I} u_m is e + z κ̃;
  - its rotation about the normal is ω(u) + ω_c + ω̄: ω(u) that of the grid surface; ω_c the rotation, less its
    mean, of the field ψ = Σ y_iJ φ_i e_J of the element (its displacement functions on its local axes, held constant
    over it) whose strain is nearest e + z κ̃ − sym T(u), in least squares over the element and of least norm (the
    rotation that compatibility gives to a strain, after Saint-Venant and Cesàro); ω̄ the mean rotation of u + z β
    less that of u over the element (the mean rotation of a field is its circulation along the edges over twice the
    area, and neighbours share the tangential traces of u and β);
  - its normal part ν · ∂_α u_m is that of u + z β.

  Where the middle surface does not stretch (e + z κ̃ = 0) its rotation is then constant over the element, as in a
  rigid motion. As z vanishes the term tends to the difference between the strain of u and its Regge interpolation,
  which is zero where that interpolation holds the strain of u: with the material at 1e-9 of a thickness from the
  grid points the plates below give the factor of the centred plate to 5e-10, the cylindrical panel below to 5e-8.
  A material within 1e-6 of its thickness from the grid surface is on it and has no middle surface term: that is the
  round-off of the plies of a centred laminate (a [30/-45/10] of plies 0.1, 0.2 and 0.15 had its second and third
  factors moved by 1e-4 to 1e-3 on cells smaller than its thickness without that rule).
  Formed point by point from u + z β, with the kinks lifted into the moment space for its symmetric part (the lifted
  gradient of D. N. Arnold, F. Brezzi, B. Cockburn, L. D. Marini, SIAM J. Numer. Anal. 39 (2002) 1749-1779), this
  term met strains and rotations of the middle surface that cost the element nothing, and the grid surface buckled in
  its plane.
- Measured on a simply supported plate compressed along x through the middle of its plies
  (`wasm/test/cases/review-mixed-shells.mjs` and the plates of the report of 19 December 2026): its reference at the
  middle, at the lower face or a thickness below the plies gives the same factor to 1e-5 ([45/-45/0/90]s, 2 thick,
  40 × 40 and 100 × 40; [0/90/0], 12 thick, 200 × 100), where the factor was 0.35 to 80 % low about the grid surface.
  On the thick plate of [0/90/0] (h / b = 0.12) with its reference 1.5 thicknesses below the middle of its plies the
  remainder of the coupling (section 3.8) was needed as well: without it the membrane of the grid surface buckled in
  its plane at 36 % of the factor. On the plate 200 × 100, 12 thick, held along x at one corner and across x along its
  centre line y = b / 2, where its first mode turns no fibre about x, so that the supports hold the same plate in
  every description (ClassicFormulation gives the same factor to 1e-13; an element offset gives the factors of a
  bottomOffset), an isotropic plate, one ply at 0° (E2 = E1 / 14 across the load) and the [0/90/0] plate give the
  factor of the plate about its middle to 1e-7 up to 3 thicknesses from the grid points (8 × 4 and 16 × 8 elements).
  Held across x along its loaded sides as well, the isotropic plate and the ply at 0° give it to 1e-4 up to 10
  thicknesses, the [0/90/0] plate up to 6 on 4 × 2 elements (the 1e-5 to 1e-4 left come from the rotations held on
  those sides). Point by point, with the kinks lifted, the ply at 0° was exact to 1.5 thicknesses and 61 to 62 % low
  at 3, the [0/90/0] plate 32 to 35 % low at 2.5 and 52 to 55 % at 3, the isotropic plate 11 to 18 % low at 3, their
  factors gathered at a value that refinement did not change (4911 to 4959 for the ply at 0° at 3 thicknesses, 13148
  about its middle); without the lift the isotropic plate was 43 to 45 % low at 1.5 thicknesses and a ply at 90° 37
  to 38 % at 1. A cylindrical panel (radius 100, length 100, arc 100, 2 thick, isotropic or of one ply along its
  axis) compressed along its axis, with its grid points z inside its material, gives the factor of the panel about
  its middle to 0.35 % at 3 thicknesses on 16 × 16 elements, as ClassicFormulation (0.3 %): the rest is the geometry
  of the grid. The terms of the gradient along the surface carry the in-plane buckling of the plate (a deep
  cantilever plate 2 × 1, 0.45 thick, buckles in its plane at 4.65 against 4.72 for a shear-flexible beam), so they
  are kept.
- A support of a grid point holds the material of a shell off the grid surface in its plane through the change of
  the director at that point (its rotation there, θ = ν × β + ν w at the corners, section 5.4), and β is continuous
  only along the edges in this formulation: a plane held at points has in-plane modes, the turn of the plate about
  its supports, whose factors fall as the mesh is refined. The plate 200 × 100 of one ply at 0°, 12 thick, held
  across x at its two lower corners (the plates of the report) with the middle of its material 1.5 thicknesses from
  its grid points is 7.9, 11, 19 and 26 % low on 4 × 2 to 32 × 16 elements, where ClassicFormulation, whose
  rotations at the grid points carry the support to the material, gives the factor of the plate about its middle to
  1e-13; held across x along its centre line only, the turn of the isotropic plate at 10 thicknesses comes 56 and
  27 % below its factor on 8 × 4 and 16 × 8 elements and above it on 32 × 16. Even about its middle a plate held in
  its plane at two points has that mode, for a point support in plane elasticity has no stiffness: the ply at 0° has
  it at 17496, 15160, 13393 and 12007 on 8 × 4 to 64 × 32 elements, where ClassicFormulation has it at 31435, 24873,
  20476 and 17376. A differential stiffness of shells whose material is off the surface of their grid points (by more
  than 1e-6 of their thickness: the round-off of the plies of a centred laminate) is warned once for the model
  (`buckling-material-off-grid-surface`, with their count and the first of them).
- The bending and the kinks of the second variation are measured with the director of the shell, not with the normal
  of the deformed surface (`ShellNonlinear.hpp`): with the tangents a_α = φ_,α of the deformed piece and its shear
  γ_α (the covariant components of the shear unknowns),

      d̂ = unit(ν̂ + γ_λ a^λ),   ν̂ = unit(a_1 × a_2),   a^λ the contravariant basis of a_1, a_2,

  the unit vector with a_α · d̂ = γ_α to second order: the shear is the cosine of the angle between the fibre and the
  tangents, the shear strain of a director shell, here linear in its unknowns. The bending measure is
  −(φ_,αβ · d̂ − b_αβ) + sym ∂γ and the kink the angle of d̂ about the deformed tangent of the edge. Their first
  variation is that of the reference, where ν̂ takes the place of d̂ and the shear is added linearly (−Γ^λ_αβ γ_λ, the
  Christoffel part of the covariant derivative of the shear, and γ · μ at the kinks, come through the director): the
  stiffness does not change. Their second variation does: a piece whose fibres keep their direction while the surface
  turns under them by its shear (the deflection of a thick shell at the scale of its thickness) has the director of
  the reference to second order, and the moments of the preload do no work on it. With ν̂ they paired the in-plane
  gradient of the displacement with the slope of the deflection, which on cells smaller than the thickness costs only
  the shear: a shell whose section couples membrane and bending (an unsymmetric laminate, a `ShellProp` with a
  coupling material), which has moments in a membrane preload, buckled in modes of the size of a cell, at factors that
  fell as the mesh was refined, to negative ones under a pure compression. A clamped plate 2 × 1 of [30/-45/10] (plies
  0.1, 0.2 and 0.15) compressed along x by 200 had 4.37 and 4.46 on 8 × 4 elements, 2.09 and 2.86 on 16 × 8, 1.22 and
  −1.58 on 24 × 12 for its second and third factors, where ClassicFormulation, which has no moment in its differential
  stiffness, converges to 4.44 and 5.04. The factors of its modes larger than the thickness are now 1.0914, 4.424
  and 5.010 from 8 × 4 to 48 × 24 elements, those of ClassicFormulation 1.0921, 4.420 and 5.020 on 96 × 48; on
  4 × 2 and 8 × 4 elements the first three agree to 2e-3 (`wasm/test/cases/review-mixed-shells.mjs`).
- Where the preload concentrates under a support, a shell with transverse shear buckles in modes of the size of the
  concentration, the shear of a piece whose fibres keep their direction against the membrane force there (the factor of
  such a mode is about H / N, H the shear stiffness and N the force where it concentrates): at a corner where a clamped
  edge meets a free one the membrane force of the plate above is singular, and the factors of these modes fall as the
  mesh resolves it, in both formulations. In the plate above, about its clamped corners, they come below its third
  factor on 16 × 8 elements (4.60 and 4.70; 5.68 and 5.79 on 8 × 4) and below its second on 24 × 12 (4.06 and 4.11, then
  3.71 and 3.73 on 32 × 16 and 3.23 and 3.26 on 48 × 24; four times stiffer in transverse shear, 3.1 times higher), and
  in ClassicFormulation, whose displacement elements spread the force over the first cell, below its third on 64 × 32
  (4.96 and 5.14) and below its second on 96 × 48 (4.38 and 4.53; 6.39, 6.12 and 5.42 on 24 × 12, 32 × 16 and 48 × 24).
  With the clamped edge free to slide along itself, which removes the singularity, the second and third factors of the
  mixed formulation are 4.3848 and 4.8944 from 8 × 4 to 32 × 16 elements, those of ClassicFormulation 4.3895 and 4.9143
  on 32 × 16. Under a shell model a mode smaller than its thickness is outside its validity: the factors that matter are
  those of the modes larger than the thickness, which the two formulations give alike.
- The closed-form gradient of the geometric stiffness along the preload (`differentialStiffnessPreloadGradient`) is
  that of the stresses about the grid surface, with the remainder of the coupling (its membrane work D_R I x is linear
  in x, D_R = K_b − C_Rᵀ M_σ⁻¹ C_R): a shell whose material is off that surface declines it, and the derivative of
  its buckling factor takes the differential stiffness of each DOF (section 5.15).

## 10. Output

### 10.1 Grid point tables

- Displacements: translations as solved; rotations as solved (independent or observer), or filled (section 5.4);
  zero at grid points of solids only.
- Support forces: those of grid DOFs, plus the forces of held entity DOFs carried to the grid points (section 5.6).
- Multipoint constraint forces: user relations only.
- Entity DOFs never appear in any user table: the applied loads and the multipoint constraint forces on them (a
  pressure, the glue or the fastener of a face) are carried to the grid points of their entities as the reactions
  are, so that each table has the resultant of what it reports.
- Grid point force balance (`NodeForceOutput`). The elements also act on the unknowns of their edges, faces and
  interiors. Every force on an entity DOF (of an element, of a load, of a relation) is carried to the grid points of
  its entity (`assembly::EntityForceCarry`, `FormulationModel::entityGridRows`: the two grid points of an edge, those
  of a face, the corners of the element of an interior) as forces and moments with the same resultant force and
  moment: the work of the entity's forces in the six rigid motions (the values of section 5.7) is that of the carried
  forces. The set of least norm is taken, the moments counted against the forces with the size of the entity, so that
  moments are used only where forces cannot give the resultant (the torque about an edge, which its two grid points
  carry as moments: the bending moment through a section of a plate). The map depends on the entity alone, never on
  the element or the load, so what balances on an entity DOF balances once carried; a derived support takes its own
  map (section 5.6), as its reaction does. Then, as for `ClassicFormulation`: the rows of a grid point sum to zero,
  the rows of one element have no resultant, and the rows of the grid points of a free body give the forces on it.
  The forces of the formulation's own relations (ties, observer relations, tied rotations) are a row of their own,
  `elementFormulation`, with no resultant: they are no card of the model. The multipoint constraint force rows are
  not split by relation in a model with entities. A case that combines cases of several constraint sets (a SUBCOM)
  has no one set of relations: its `elementFormulation` row is what closes the balance of the grid point. The
  condensed path gives the table of the full path.

### 10.2 Shells

Rows of `shells/ShellRecovery` (forces, stresses at Z1 and Z2, strains and curvatures, plies and failure indices of
laminates), at the centre and at the corners, in the frame of `ClassicFormulation` (x along G1→G2 projected): the
same tables and columns, so that every client reads them unchanged. The resultants are those of the reference
surface of the section on its strain and the change of its curvature (section 3.7): about the middle of an offset
section. The corner rows are written unless a request asks for the
centre rows only (`CenterOnly`), where `ClassicFormulation` writes them on request: the element carries a stress field
of the degree of the model, right at its corners on a coarse mesh, and its centre is one point of it. The stresses at
the grid points and their discontinuities are those of [grid-point-stresses.md](grid-point-stresses.md): the shells
of a smooth sector agree at a grid point.

### 10.3 Solids

Rows of `solids/SolidRecovery` (the 20 columns) at the centre and corners, in CORDM, from the stresses of the element
at those points. The particular stresses of a body force are added to those of the unknowns: the inertial loads of
this formulation are affine acceleration fields (GravityLoad uniform, RotationalForceLoad a(x) = A·(x − c), section
5.7), which the recovery receives for each subcase as twelve numbers (`elements::BodyAcceleration`, the gradient and
the constant in the basic system, times the mass factor; a SUBCOM combines those of its subcases), and the body
force of a solid is ρ·a(x). Every kernel of a solid keeps the particular stresses of the twelve unit affine body
forces (`VolumeKernel::affineBodyStresses`), so that a case with inertial loads costs no kernel of its own. The full path and the condensed path (its units recovered together or one by one)
give the same stresses; without them the stresses of a solid under its weight were first order in the
element size (0.2 % at the centres and up to 3 % at the corners of a 2 × 2 × 2 mesh). Not added: the inertia of an
inertia relief (the rigid accelerations that balance the loads), of a trim analysis, and of the vectors of a kept
load basis (later work, section 14). The pressure of a `FacePressureLoad` given at the corners of a face
is interpolated by position (the functions of the corners of the straight element at the nearest point, as the
temperatures), so that a pressure linear in the position is read as such on a face whose geometry the skin reads
curved. The strain energy density divides the energy by the volume the element itself gives
(`ElementFamily::computeVolumes`). The corner value of one element is 1 to 3 % from the converged value
on a regular mesh. The mean over the elements at a grid point is the accurate grid value (document 28), so a grid
point stress table is added (section 15, decision 5): for each grid point of solids of the new formulation, the mean
of the corner stresses of its solids, in the basic system, with the principal values of `solids/SolidRecovery`.

### 10.4 Line elements

The layouts of `Rod2`, `Bar2` and `Beam2` (end forces, stresses at C-F, extremes, margins), from the section forces of
the reference at the ends (`line_state`). The stresses follow from the forces as in `bars_beams/BeamResponse`.

### 10.5 Geometry report

What the reading made of the surfaces, edge by edge, in two forms.

**The table of the edges read** (`api::surfaceEdges`, `Model.surfaceEdges()` in JavaScript), one row per edge of the
shells, then of the skin of the solids, each by increasing grid point IDs:

| Column | Content |
|---|---|
| `grid1`, `grid2` | the grid point IDs of the edge, the lower first |
| `surface` | `Shells` or `SolidSkin` |
| `state` | `Smooth`, `Sharp` or `Raw`; at a junction, `Sharp` when at least one side ends there |
| `origin` | `Declared`, `RawElement`, `Angle` (the fold angle), `Junction` (a shell of a junction that no other faces) or `Outline` (an edge of one element) |
| `angle` | the larger of the angles measured between the normals of its elements at its two grid points, in degrees |
| `kink` | the largest angle left between the normals of the surface read on both sides, along the edge, in degrees (shells) |
| `rounding` | how far the surface read turns from the plane of the corners of an element along the edge, in degrees (shells) |

The table is built with the model of the formulation and does not need the declarations: for a model without any, it
shows what the fold angle alone decides, which is what a preprocessor shows before the user declares anything.

**The diagnostics** of a run (`geometry_report` of the reference, extended):

- `geometry-report`: a summary for the shells (the edges, how many raw, how many sharp and how many of these by the
  fold angle alone, the largest kink, rounding and turn of the outline, the number of flattened triangles, section
  4.4, the number of corners of shells that take a
  declared normal and how far the farthest is from the normal of its shell, the number of shells on each quadrature
  rule, section 6, and, with `MixedHybridDegree` `Auto`, the number of shells of each degree, section 3.1) and one for
  the skin of the solids;
- `geometry-normal-far`: a warning that counts the declared normals farther than the fold angle from the normal of a
  shell that takes them, and names the farthest (section 4.4);
- `mesh-coarse-for-curvature`: the warning that takes the place of the information below when the largest
  disagreement of the normals read passes 0.1 degree: the mesh is too coarse, or too irregular, for its curvature to
  be read from it. Measured on a quarter of a cylinder under internal pressure (radius over thickness 100) whose
  grid points are moved by 0.3 of a cell, with every edge declared smooth: no disagreement on the six meshes of
  4 × 4 to 16 × 16 cells that give the exact radial displacement, 0.24 and 0.28 degree on the two that give 0.84 to
  1.27 and 0.58 to 1.41 times that displacement. The answer is a finer mesh, or the normals of the surface;
- `normals-read-from-mesh`: an information that counts the edges read smooth, without a mid-side grid point, along
  which the normals of two shells disagree by more than 0.01 degree while one of their grid points at least reads its
  normal from the mesh, names the largest disagreement and says that a mesh made on a known geometry can declare its
  normals (section 4.4). The angle parts what the reading has from what it estimates: on patches of 8 × 8 and
  16 × 16 quadrilaterals, regular and irregular, the largest disagreement is under 0.002 degree on a plane, a sphere,
  a cylinder and a regular torus, and from 0.07 to 5 degrees on a doubly sinusoidal surface, a helicoid and an
  irregular torus. The same edges are named by `geometry-kink` above one degree, whose message names the declared
  normals too;
- `geometry-fold-by-angle`: a warning for an edge that the fold angle alone made sharp while its angle is under twice
  the fold angle, which a curved surface meshed coarsely gives as a shallow fold does; the edges above are folds and
  are only counted. The nearest to the fold angle are named first;
- `geometry-kink`, `geometry-rounding`, `degenerate-geometry`: section 11.

## 11. Support catalog and checks

- `addSupportTo`: the fields each family reads, with the rules of section 4 (refused fields: the plane-strain option
  MID2 = −1, pin flags of a line on a shell edge, BeamShapeProp, warping).
- `check()`: everything of section 4, the topology of section 5.2, the consistency of section 4.5, degenerate
  elements (a solid that folds: Jacobian of both signs; a shell with a zero-length edge), and the trace residual of the
  solids (section 6).

## 12. Deliberate deviations from the reference

| Deviation | Why |
|---|---|
| Observer relations and excluded rotations (section 5.4) | The reference has no other element at a shell grid point; it fills the rotations after the solution and puts point couples on the corner rotations, which is what section 5.4 does where nothing else uses them. |
| Supports in CD systems (section 5.6) | The reference has global axes only. |
| Consistent mass whatever `CoupledMass` asks | The reference has the consistent mass only. |
| Entity numbering | The order of unknowns changes only the round-off. |
| Element order on an edge ("the first shell of the edge") | Ascending element ID here, the order of the model in the reference. |
| Cards, properties and extensions not in the reference (section 15, decisions 8, 11, 12) | The owner's choice: every element switches together. |
| A BeamDistributedLoad on a shell edge uses the section rotation for a couple and the work of a force on the displaced section axis. | The reference applies shell edge tractions directly to the trace fields. |
| The forces of a bar or beam on a shell edge are the section forces of the line kernel along it; the Bar2 row reads its shear forces, axial force and torque at its middle | The shell loads the line along the edge: no end forces describe the forces between the ends. A line alone keeps the end forces of its equilibrium (`r = K x − f`), exact at the ends. |
| PointsPressureLoad on a face of a shell or a solid of the formulation goes through the pressure facet (section 7), of the sign of the order of its grid points | The consistent load of the element instead of forces at the grid points. |
| The state of an edge (smooth, sharp, raw) is decided by the model's `ShellNormalAngle` where nothing declares it; a sharp edge of shells keeps its own line; edges can be declared smooth, sharp for one side of a junction, and mesh lines continued or ended (section 4.4) | The owner's decisions of 20 November 2026 (section 15): the reference has raw edges and elements and the sharp edges of the skin alone, every other edge being smooth; its reading rounds every fold that is not declared and takes the outline round the corners its rules do not see. The preprocessor decides and declares; the solver keeps one default. |
| A side of an edge that no element faces across (a sharp edge, a side of a junction) is a boundary of that side for the continuation of its line where it has triangles | The reference has this rule on the outline only; a sharp edge between triangles would have no line. |
| A flattened triangle (tan α + tan β < 0.4 on its longest side, seen along the surface) takes the normal of the elements around it for the fold angle, the sides of the normals and the axes of the element (section 4.4) | The reference has the plane of every element; on a curved surface the plane of a flattened triangle is up to a quarter of a turn from the tangent plane, and the mesh was refused or read as folded. |
| A quadric fitted at a grid point takes no weight when its grid points do not determine its slopes (the ridge times the variance of a slope in the scaled normal equations above 1e-6) | In the reference the ridge picks one of the quadrics through the grid points and the regression calls its normal certain: next to a corner of the outline of a mesh along the lines of a cylinder it is 0.2 to 5 degrees off, and took the whole weight as soon as a thin triangle nearby made the mesh lines uncertain. |
| Fasteners, welds and glued contacts read the shells and solids of the formulation at their point over every DOF of the element (section 5.10), the point placed by the shape functions of the card; a fastener or a weld reads the shells over the footprint of its cross-section | The reference has no such elements. |
| Temperatures of a solid: nodal temperature changes interpolated at the physical points of the kernel. Corner data alone use the linear element. Mid-side temperatures use the quadratic nodal map, with missing edge data interpolated from the corners; an expansion that differs between directions is refused under a temperature load | The kernel of the reference takes one expansion coefficient and a temperature field of the position. |
| A pressure along a direction on a solid face is taken when it is the same at every corner of the face | The kernel's traction field is uniform there. |
| The section law of a curved shell follows the kinematics of the parallel surfaces about the middle of the material (section 3.7): the section acts on the strains of the middle surface at its offset and bottomOffset, its bending strain is the change of its curvature tensor with the terms of first order in ζ K through the thickness, and a free uniform rise is the homothety of the middle surface; T0 is the temperature of the reference surface of the section | The reference moves an offset section with the metric of the offset surface on the curvature of the grid surface (a ring of offset d had the frequencies of a ring of radius R + d) and integrates the plate law through the thickness: the strain e + ζ κ had its term of order ζ / R with the sign opposite to that of the thick wall (the plies of a sphere under pressure inverted, −0.64 t / R on a [0/90] ring), and a free heated shell took the homothety of its grid surface. |
| A section that couples membrane and bending keeps the energy of the part of the moment Bᵀ e of its membrane strain that the moment space lacks, ½ ∫ r · D⁻¹ r dA with r = (I − P) Bᵀ (e − e0) (section 3.8) | The reference keeps the projection alone: those membrane strains of the grid surface had the stiffness A − B D⁻¹ Bᵀ only, 1/28 of A for a section 1.5 thicknesses off the grid surface, and a thick plate described so buckled in the plane of that surface at 36 % of its factor. |
| The bending and the kinks of the geometric stiffness are measured with the director d̂ = unit(ν̂ + γ_λ a^λ), the shear in it to second order (section 9) | The reference measures them with the normal ν̂ of the deformed surface and adds the shear linearly: the same first variation, but its second variation paired the moments of the preload with the slope of the deflection, which the shear of a thick shell turns without turning its fibres. On cells smaller than the thickness a laminate that couples membrane and bending buckled at factors that fell as the mesh was refined, to negative ones (−1.58 for a third factor of 5.04). |
| The geometric stiffness of a shell whose material is off the surface of its grid points is formed on the middle surface of its material, with the gradient of that surface the element measures: the strain e + z κ̃ that its energy holds and the rotation compatible with it (section 9) | The reference forms it about the grid surface, with the moment z N over the second variation of the bending measure and of the kinks: the factors of such plates were 0.35 to 80 % low. Formed point by point from u + z β, the gradient met strains and rotations that cost the element nothing: an isotropic plate with the middle of its material 1.5 thicknesses from the grid surface buckled in the plane of that surface at 55 % of its factor, and a ply at 0° at 3 thicknesses at 38 % even with the kinks lifted into it. |
| Membrane-only and bending-only shells (section 4.1): the strains of the part a section lacks are recovered as zero (the generalised inverse of [A B; Bᵀ D], `membraneBendingCompliance`), and the strains of an offset membrane-only section are one split (e, κ) of its strain e + z0 κ | The reference takes both parts; its compliance is the inverse of the whole section. |
| Two shells on the same corner grids are refused | The reading of the surface, the supports along the edges (an external edge has one shell) and the continuity of the shear (the second shell of an edge across from the first) of the reference count one shell per side of an edge. |
| The static condensation of components takes the formulation (section 5.11) | The reference solves the whole model at once. |
| A rotation about the conormal of an edge held with its normal displacement free is held along the edge by the moments of θ · μ = ν · ∂_t u − γ · t, eliminated as relations (section 5.6) | The reference does not represent it. The model files state such supports at grid points (the three rotations held with the translations free), and a grid point alone gives them no meaning along the edge; the edge holds them as it holds the rotation about itself, by its own unknowns. |
| Supports are read along the edges inside the shells that have a grid point inside them, as along the external ones (section 5.6) | The reference reads the grid supports along the external edges and states the others on the edges; a model file states supports at grid points only, and a line of supports inside a plate must hold it along the line. |
| Isostatic supports hold their grid points and not the edges between them; their reactions act along those edges (section 5.6) | The reference states its supports on the edges. At grid points, reading isostatic ones along the edges strained a body that they leave free. |
| Supports along a direction that is no basic axis, the same at the grid points of an edge or a face, are relations on its functions (section 5.6) | The reference has global axes only; a plane of symmetry in any orientation must hold the edges and faces in it. |
| The reactions of the held edges and faces, the loads and the forces of the relations on entity DOFs are reported at the grid points with their resultant force and moment (sections 5.6, 10.1) | The reference reports no table at grid points; the map that carries held values along a chord does not balance the moment on a curved edge. |
| At a grid point of shells whose lines all lie on shell edges, the rotation follows the shells in the directions the lines do not stiffen (section 5.4) | The reference holds those directions at zero (tie 5): a couple or a rigid element at the end of a rod on a shell edge would act on nothing. |
| A rotation held at one grid point of shells, or made dependent there by a relation of the model, is tied to the mean rotation of the shells (section 5.6); the edges and faces follow the relations of the model as they follow supports | The reference has no rigid element and reads a held rotation along the edges only: the six components held at one grid point would not hold a free body, and a rigid element joined at one grid point would hinge. |
| Grid point force balance with the forces of the entity DOFs carried to the grid points (section 10.1) | The reference has no such table. |
| A mesh transition on a straight outline or junction keeps it straight, and a side with quadrilaterals only is read as between quadrilaterals (section 4.4) | The reference reads three quadrilaterals at a boundary grid point as a re-entrant corner whatever their angles, and a quadrilateral side beside a triangle by the triangle rule. |
| A shell that continues solids or stands on them is tied to them over its thickness: the displacement of its edge to the mean of the skin over its fibre, the rotation about its edge to the slope of the skin across the fibre (section 3.4) | The reference ties both on the line of the edge: a force and a couple on a line of a continuum, a joint that softens without bound as the solids are refined (1.26 to 3.8 times the deflection of a beam). |
| The functions of the corners and edges of a shell triangle are orthogonal to its interior functions on the triangle itself (`h1Space`) | The reference takes the product of the reference square for the triangle too: the functions then depend on the corner the element starts from, and with them the share of a distributed load between the grid points in the applied load table (22 % on one grid point of an assembly). The space and the solution are the same. |
| A held direction is read along an edge to within 1e-4 rad, and from the spans of what its two grid points hold when one states it by basic axes and the other by directions off them (section 5.6) | The reference has global axes and exact planes. With the round-off of the arithmetic as tolerance, the edges of a plane of symmetry whose grid points have coordinates of seven digits kept their rotation free (a hinge along the plane), and the edge between a clamped grid point and the first grid point of a turned plane of symmetry was held along nothing. |
| Warnings for what is read without effect or under a limit: a rotation both grid points of an edge hold and the edge does not take, rotations held with values that bend an edge between its grid points, a value held about the normal of the shells (`support-note`), a held rotation no unknown of the shells can follow (`rotation-not-held`), triangular shells on a quadrilateral face of solids (`shell-triangles-on-solid-face`), a mid-side node under a line alone (`mid-side-grid-ignored`), declarations that change nothing (`geometry-declaration-not-applied`); a declared mesh line goes to a part of the skin only by edges of that part (sections 3.6, 4.4, 5.6) | The reference states its supports and its raw edges on the edges themselves and has no model file to check; here a model file may say more than the reading takes, and it is told. |
| Forces at both grid points of an edge of the outline of the shells are read as a traction along the edge, with the resultant force and moment of the forces (section 7) | The reference puts a force on the translations of its grid point and states tractions on the edges; a model file states the traction of an edge as forces at its grid points, concentrated forces on elements of degree 4 (a critical load 4.8 % low on 2 × 2 elements). The owner's decision of 26 November 2026. |
| Forces at every corner of a face of the solids, and the rows of a `RigidInterpolation` that has them, are read as a traction over the face, with their resultant force and moment (section 7) | The reference puts a force on the translations of its grid point and has no interpolation element; a grid point of a solid alone sinks under its force, and a connection on such grid points is softer than the faces it holds, without bound as the mesh is refined. |
| The boundary lines of the skin of the solids end where more than two sharp edges meet between quadrilaterals too, and the lines that cross the trace of a fold on a flat part end at it (section 4.4) | The reference reads the declared corners at the grid points that have a triangle only: the facets of a faceted skin in quadrilaterals kept curved rims, and thin layers folded. |
| A warning counts the soft supports on elements too deep across the edge for their edge layer (`edge-layer-not-resolved`, sections 3.6 and 5.6) | The reference says nothing of it; a comparison with a thin-plate formula then reads the layer as an error of the element. The owner's decision of 26 November 2026. |
| The normals of the triangles at a grid point whose mesh lines are bent by a triangle far from regular are those that best meet, by weighted least squares, the chord conditions (n_a + n_b) · (b − a) = 0 of the edges around and the tangents of the lines by their uncertainty; a normal is replaced where that moves it by more than 40 times the lower quartile of the moves of the normals within five edges (section 3.6) | The reference takes the normal from the tangents of the mesh lines alone: off by 0.6 degree around a triangle of 152 degrees on a cylinder, by 0.2 degree on its own coarse sphere in triangles. |
| The normal of the surface at a corner of a shell is the one declared for its grid point when the model gives one, from the program or by a `ShellNormal` card, for every shell there or for the side of one shell at a fold; the edges are read in its tangent plane (section 4.4) | The reference reads every normal from the mesh. On irregular meshes of a torus and of a doubly sinusoidal surface the displacements are 10 to 50 times nearer to those of a fine mesh with the declared normals. |
| A shell can have a degree of its own, chosen from its shape, and its edges with a shell of a lower degree take that one: transition elements (section 3.1) | The reference has one degree for all its elements. |
| The matrices of a shell are integrated on a rule chosen from its shape, of 6 to 2k + 4 points per direction (section 6) | The reference has 2k + 4 points on every element, which an affine element needs a quarter of and a curved element of a regular mesh less than half; the results are those of 2k + 4 points to 3e-11 on the meshes measured. |

Implementation notes. The rows of the element tables are those of section 10; the grid point stress table of section
10.3 has the element type `SolidGridPoints` (one row per grid point, its ID as element and place, the columns of the
stress rows of the solids, basic system). The geometry report of section 10.5 is a set of diagnostics:
`geometry-report` (information: the counts and the largest kink and rounding); `geometry-kink` (an edge whose normals
differ by more than 1°: a warning along an edge of one or two shells that is read smooth, which the shell takes as a
fold; an information along a raw or sharp edge or a junction); `geometry-rounding` (an edge along which the surface
read turns from the plane of the corners of a shell by more than 15°: an information, and a warning above 30°, a fold
read smooth; and a warning for an edge of the outline that leaves its chord by more than 30° in the surface: a corner
of the outline read as a curve); `geometry-fold-by-angle` (section 10.5). A shell left without an angle at a corner
by the reading is refused (`degenerate-geometry`), with the edges to declare raw. A moment at a grid point of solids
alone is refused (`load-unsupported`); an element or relation using such a rotation is warned (`rotation-held`).

## 13. Verification

### 13.1 Reference data

No exporter is written in the crate (section 15, decision 9): the port is not compared with the reference number by
number. It is verified by the analytic checks of sections 13.2 to 13.4, against the closed-form solutions and the
classical benchmarks the documents of the crate use, with the criteria of section 13.6. The ratios the documents of
the crate measure on those benchmarks are the expected values: the port reproduces them within the criteria.

### 13.2 Element checks

On single elements of every shape, flat, curved and distorted, in the native build (a test executable under a build
option, as the threading checks are, because they need no reader): symmetry of the stiffness, mass and differential
stiffness; the number of zero eigenvalues of the stiffness (the rigid motions only); constant states reproduced; the
reference data (dual bases, trace reproduction of the solids) checked at construction.

### 13.3 Model checks

Benchmarks through the whole path (reader, `modelFromReader`, run), against their closed-form or classical values:
plates (simply supported and clamped, thin and thick), the Scordelis-Lo roof, the pinched cylinder, the pinched
hemisphere, the twisted beam, a box beam with folds, laminates, offsets, line elements alone and on shells, solids of
every shape with and without mid-side nodes, shells and lines on solids, modes, buckling, inertia relief. Slow cases
go to a separate suite, not to the fast suite of `wasm/test` with its one-second limit per case:
`wasm/test/validation/*.test.mjs` (`node --test`, about four minutes), six files of about 500 cases with the criteria
of section 13.6 (shells in statics; shells in modes, buckling and inertia relief; lines; solids; mixed meshes;
assemblies through every path). The cases that do not meet their criterion are listed with their reason in
`wasm/test/validation/known-limits.mjs` and reported as "todo": a limit of section 3.6, later work of section 14, or
a defect outside the formulation. No criterion is loosened there.

The model files of the suite carry the declarations of their geometry (section 4.4) as a preprocessor writes them,
by `SurfaceEdge`, `SurfaceFacet` and `SurfaceLine` records, or by `Parameter;GeometryDeclarations;Given` where there
is nothing to declare; the program only chooses the formulation. A curved surface without fold declares every inner
edge smooth, a fold its edges raw or sharp, a skin of solids its sharp and smooth edges, an outline its corners that
the mesh does not show. The `formulationGeometry` option of the program is checked by the fast suite.

`wasm/test/validation/flattened-triangles.test.mjs` computes the roof of Scordelis and Lo and a cylinder under
pressure on rows of triangles of 160 degrees, on one triangle of 179 degrees, and on triangles 100 times longer than
wide inside the mesh and on its outline, with the edges declared smooth and with the fold angle deciding: the sag and
the radial displacement of the regular meshes to 1e-3 (section 4.4, "Flattened triangles"). The reading of these
meshes is checked by `checks/mixedHybrid/FlattenedTriangleChecks.cpp`.

`wasm/test/validation/declared-normals.test.mjs` computes irregular meshes of a torus and of a doubly sinusoidal
surface with the normals read from the mesh and with the normals of the surface written as `ShellNormal` records
(section 4.4): within 5e-4 of a fine regular mesh at 16 × 16 cells with the declared normals, at least five times
nearer than with those read, and no farther on regular meshes or at 8 × 8 cells. Its figures are those of the table
of section 4.4 and of `docs/comparing-solvers.md`, to the three digits the test writes: a change that moves one fails
it until the documentation gives the new value. The fast suite checks the
information `normals-read-from-mesh` (given on a doubly sinusoidal patch, not once its normals are declared, not on
a cylinder) and what the kink warnings then name; `python/tests/smoke.py` runs `docs/examples/declared_normals.py`,
the first of these meshes through the Python interface, and checks its two figures and what its runs say.

The values that `docs/structural-benchmark-comparison.md` and `docs/thin-plate-solid-bending.md` give for this
formulation and for `ClassicFormulation` are kept in `docs/benchmarks` with their model files and replayed on every
build (`docs/testing.md`, replays of the benchmarks).

### 13.4 Checks of this repository

In `wasm/test`, tiny models within one second per case:

- rigid motions of every element shape, curved and distorted: strain energy at most 1e-8 of the energy of a unit
  strain;
- constant states (patch tests) of shells on distorted meshes, of solids of every shape and of mixed meshes:
  displacements and stresses to 1e-6;
- invariance under renumbering of the grid points and of the elements, and under the corner an element starts from:
  1e-8;
- Mgg × rigid translation equals the mass; the rigid-body modes have zero energy;
- every configuration of the degrees of one element (its inside of degree 2, 3 or 4, each of its edges from 2 to that
  degree, 134 configurations in all): rigid motions and constant states exact; the tangent
  and the geometric stiffness of a transition element are the derivatives of its energy;
- a shell part with shells of degrees 2, 3 and 4 side by side, on flat distorted meshes and on a curved panel: rigid
  motions and constant states exact, the edges numbered by their degree;
- a cantilever of one line element alone: exact;
- the support forces balance the loads.

In `wasm/test/validation/edge-forces.test.mjs`, the forces read along the outline (section 7) and the edge layer
(sections 3.6 and 5.6):

- a square plate compressed by forces at the grid points of two sides buckles at the load of the plate whose sides
  are moved in (1e-6), on 2 × 2 and 4 × 4 elements, and at the closed form of the plate with transverse shear;
- biaxial tractions and a shear flow given as forces at the grid points of the four sides of a rectangle are the
  uniform states (displacements to 1e-6): the forces of the corners are shared between their sides;
- forces at the grid points of the rim of a quarter cylinder and of the inner arc of a flat ring sector: the support
  forces and the applied load table have their resultant force and moment (1e-8);
- two forces on a side with a grid point without force between them stay forces at their grid points;
- `edge-layer-not-resolved` is given for a soft support on deep elements, and not for a hard support, a section
  without transverse shear, a row of elements one thickness wide along the sides, nor `ClassicFormulation`;
- 2 × 2 elements with such a row give the limits of the soft simply supported plate (deflection, first frequency,
  critical load) to 1e-4.

`wasm/test/cases/review-design.mjs` checks the shape gradient of a strip loaded by forces read along a side against
differences of the analysis.

In `wasm/test/validation/solid-boundaries.test.mjs`, the skin of faceted solids (section 4.4), the forces read over
their faces (section 7) and their junction with shells, for every shape:

- a quarter of a tube in facets of 22.5, 30 and 45 degrees, in one and three layers, has the mass of the polyhedron of
  its grid points (1e-11), and that of the ring between two circles with a fold angle above its facets (1e-6);
- the consistent forces of uniform stresses on the skin of a skewed block, of one element and of several, give the
  uniform strain (displacements to 1e-9);
- a mass held by a `RigidInterpolation` on the end face of a free block: the first elastic frequency of a fine mesh
  (3.5 %) and six modes at zero;
- such an element on half the bore of a thick tube: the reactions and the forces of the element balance the loads in
  force and in moment (1e-9 of them), the displacement systems of the grid points change nothing, the condensed path
  gives the full path's displacements, and the shape gradient is that of the analysis when its reference grid point or
  one corner of a face moves.

### 13.5 Non-regression

- Every existing test passes unchanged.
- A model that selects no new formulation is numbered, assembled and solved bit for bit as before (compare the
  results of the existing suites before and after each phase of section 5).
- `ELEMENT_FORMULATION_VERSION` does not change: no matrix of an existing formulation changes. The keys of the
  condensation cache of a model without the formulation are unchanged.

### 13.6 Criteria

The criteria of the reference's campaign apply to the analytical checks and are fixed before the runs: 1e-8
invariants, 1e-6 exact states, 0.5 % displacements, frequencies and critical loads, 1 % stresses, at four elements per
half-wave. They are not loosened to make a check pass.

## 14. Phases

Each phase ends with the full test suite passing and its own checks of section 13.

| Phase | Content | Exit |
|---|---|---|
| 1 | infrastructure: entity kind, `DofMap` with a layout, `NodalDisplacements::entity`, the excluded set x, `FormulationRelations` in `RigidElimination` with the `MsetCouplings` rule, derived supports in `SpcSet`, the affine-field hook, the refusals, the global switch and its checks, the geometry declarations in `SnapshotBuilder`, `ModelInput` and the JavaScript option | existing suites bit for bit; a test formulation with one entity per element (a hand-made two-DOF bubble on `Rod2`) checks numbering, assembly, relations, supports and output |
| 2 | shells, SOL 101: reference data, mesh reading, the element, the drilling and higher-order cards with their mid-side nodes, supports, loads, recovery, geometry report | element and model checks of shells (sections 13.2 and 13.3); section 13.4 for shells |
| 3 | shells, SOL 103, 105, 144 and inertia relief: mass, modal layout, second variation, affine fields in every builder | the same, for modes, buckling and trim |
| 4 | line elements on shell edges and alone, Λ, tie 5 and 6, line loads | the same, for lines |
| 5 | solids of every shape, mid-side nodes, skin reading, ties 1 to 4, solid loads and recovery, the grid point stress table | the same, for solids and mixed models |
| 6 | the extensions the owner chose (section 15): point interpolation facet (fasteners, welds, glue), pin flags of lines alone, membrane-only and bending-only shells, the condensed path, components, superelements and the condensation cache, design derivatives | each with its own checks |
| 7 | finishing: supports read along the edges inside the shells and along directions that are no basic axis, rigid elements and multipoint constraints read along the edges, rotations no edge reads tied to the mean rotation of the shells, rotations the lines do not stiffen following the shells, grid point force balance and force tables carried to the grid points, entity names in the messages of the factorisations, the pivot ratio test at entity DOFs, the geometry report as warnings, the validation suite of section 13.3 (`wasm/test/validation`) and the defects it found, the particular stresses of body forces in the solids (section 10.3), the formulation's refusals listed by the support check before a run (`api::checkSupport`), curved edges that follow a relation of the model (section 5.6), mesh transitions on straight boundaries and re-entrant corners beside triangles (section 4.4) | each with its own checks |
| later | not chosen yet: supports along a direction that turns along an edge (a cylindrical CD along a circle, section 5.6), the particular stresses of the inertia of an inertia relief, of a trim analysis and of the vectors of a kept load basis in the solids (section 10.3), the pivot reference on the condensed path, the forces at the mid-side grid points of the outline read as tractions and the rows of an interpolation element on shells read along their edges (section 7), a subdivision of the elements of a soft-supported or free edge by the solver itself (section 3.6: the mesh carries the row today) | |

## 15. Decisions of the owner (15 November 2026)

1. **Name of the formulation.** `MixedHybridFormulation`.
2. **Model without geometry declarations.** Refused: the declarations are mandatory for a model with shells or solids
   in the new formulation; an empty declaration says every edge is smooth (section 4.4). Changed by decision 16.
3. **Where the declarations come from.** From the program only (`SnapshotBuilder`, `ModelInput`, the
   `formulationGeometry` option of `modelFromReader`). No card in the reader's data contract. Changed by decision 17.
4. **Mass under `CoupledMass` lumped.** The consistent mass, with an informational diagnostic.
5. **Grid point stresses of the solids.** The element rows, plus a table of the means at the grid points (section
   10.3).
6. **Shell interiors in statics.** Kept as entity DOFs (one layout for statics and buckling; the global factorisation
   eliminates them first). No condensation in the element.
7. **Degree.** k = 4 unless the model parameter `MixedHybridDegree` gives 2 or 3 (`Parameter;MixedHybridDegree;3`),
   or `Auto` (`Parameter;MixedHybridDegree;Auto`). In Auto the shells take degree 3 or 4 as described in section
   3.1. Other values are refused (`invalid-parameter`). With a uniform degree the shells, lines and solids of
   a model take the degree together (the traces, the faces and the stresses of the solids), so that the functions of the
   edges they share are the same; below 4 the skin of the solids is read with straight edges between its grid points.
   The parameter enters the identity of the model and the key of the condensation cache. The reference and its
   validation are at k = 4, the default. A lower degree costs less on the same mesh and is less accurate on a coarse
   one. Measured on five cases (a cantilever bent in its plane and out of it on regular, parallelogram and trapezoid
   quadrilaterals and on triangles, a skew membrane, a plate with a hole and a cylindrical roof on regular
   quadrilaterals, on quadrilaterals with grid points moved by 30 % of a cell and on Delaunay triangles, each loaded by
   its weight; the displacement and the von Mises stress at a grid point against a fine regular mesh): at the middle
   mesh of each case the errors of degree 3 are those of degree 4 (0.1 to 0.7 % against 0.1 to 0.6 %) for about half the
   time (a roof of 1 024 quadrilaterals: 2.4 s against 5.0 s), those of degree 2 are 0.1 to 1.3 % for a quarter of it
   (1.2 s). Section 3.1 gives the measured results for Auto on curved shells. Auto keeps degree 4 for solids.
   On the distorted 8 × 8 thin plate with one layer of four-node tetrahedra, raising the degree from 3 to 4
   reduces the centre surface stress error from 4.66% to 0.83%. [Thin-plate benchmark and mesh refinements](thin-plate-solid-bending.md)
8. **Membrane-only and bending-only shell properties** (MID2 or MID1 blank). Accepted, as new work (section 4.1,
   phase 6).
9. **Reference data.** No exporter in the crate; the port is verified by the analytic checks of section 13.
10. **Choice of the formulation.** One switch for the whole model, not a choice per card (section 4.5).
11. **Cards without a counterpart in the reference.** `ShellQuad4Drilling` and `ShellTria3Drilling` take the shell of
    the new formulation; `ShellQuad8` and `ShellTria6` too, their mid-side nodes fixing the curves of their edges;
    `ShearPanel4` is refused (section 1.1).
12. **Extensions.** Included in this work (phase 6): the point interpolation facet for fasteners, welds and glue; pin
    flags of lines alone; membrane-only and bending-only shells; the condensed path, components,
    superelements, the condensation cache and the design derivatives (the streamed path, included then, was removed
    later: section 5.12).
13. **Scope of the branch.** Phases 1 to 6 in one go.

Decisions of 20 November 2026, on the geometry declarations (section 4.4). They replace decisions 2 and 3 where
they differ.

14. **Smooth or not.** Where nothing declares an edge, the model's `ShellNormalAngle` decides, measured between the
    normals of the two elements at each grid point of the edge, for the shells and for the skin of the solids. A
    curved mesh coarser than the angle becomes faceted, with a warning.
15. **Mesh lines.** The preprocessor decides them: it declares continuations and ends. The solver adds no rule of
    its own.
16. **Mandatory declaration.** Kept; an empty one says that the angle decides (it said that every edge was smooth).
17. **Where the declarations come from.** The program and the deck (`SurfaceEdge`, `SurfaceFacet`, `SurfaceLine`,
    the parameter `GeometryDeclarations`); the program wins where both name the same edge.
18. **Granularity.** An edge by its two grid points, with an optional element for one side of a junction.
19. **Folds.** A fold keeps its own line (sharp), on the shells as on the skin of the solids. Raw keeps its meaning,
    a straight edge, and the angle never gives it.
20. **Report.** The solver gives the table of the edges read (section 10.5); the angle warning names the edges under
    twice the angle and counts the others.
21. **Roles.** The solver computes and holds no rule of interpretation beyond the angle; what a model needs decided
    upstream is specified for the preprocessor in `O_o_Viewer/docs/geometry-declarations.md`.

## 16. References

1. M. Neunteufel, J. Schöberl, The Hellan-Herrmann-Johnson method for nonlinear shells, Computers & Structures 225
   (2019) 106109.
2. M. Neunteufel, J. Schöberl, Avoiding membrane locking with Regge interpolation, Computer Methods in Applied
   Mechanics and Engineering 373 (2021) 113524.
3. M. Neunteufel, J. Schöberl, The Hellan-Herrmann-Johnson and TDNNS methods for linear and nonlinear shells,
   Computers & Structures 305 (2024) 107543.
4. M. I. Comodi, The Hellan-Herrmann-Johnson method: some new error estimates and postprocessing, Mathematics of
   Computation 52 (1989) 17-29.
5. S. H. Christiansen, On the linearization of Regge calculus, Numerische Mathematik 119 (2011) 613-640.
6. A. Pechstein, J. Schöberl, The TDNNS method for Reissner-Mindlin plates, Numerische Mathematik 137 (2017) 713-740.
7. M. Bergot, G. Cohen, M. Duruflé, Higher-order finite elements for hybrid meshes using new nodal pyramidal
   elements, Journal of Scientific Computing 42 (2010) 345-381.
8. T. H. H. Pian, Derivation of element stiffness matrices by assumed stress distributions, AIAA Journal 2 (1964)
   1333-1336.
9. P. M. Naghdi, The theory of shells and plates, in: S. Flügge (ed.), Handbuch der Physik VIa/2, Springer, Berlin,
   1972.
