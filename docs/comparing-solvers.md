# Comparing with another solver

Two solvers given the same structure rarely print the same numbers, and most of the difference is not an error of
either: the elements follow different theories, a support or a load means something slightly different, the meshes are
not converged to the same digit, and the timings measure different things. This page lists what to align before a
difference is read as an accuracy or a speed result, and what O_o_Solver reports to help.

## What a run tells

A run shows these messages as it ends (the console in JavaScript, the `warnings` module in Python) and keeps them in
the `diagnostics` of its result. Each names what was read and what to give instead.

| Code | Severity | What it tells |
| --- | --- | --- |
| `mixed-formulation-available` | information | The shells are computed in `ClassicFormulation`; `MixedHybridFormulation` reaches the converged values on coarse meshes |
| `edge-layer-not-resolved` | warning | Mixed formulation: soft supports on elements too deep for their edge layer (see [supports](#supports-soft-and-hard-simple-supports)) |
| `forces-read-along-edges` | information | Mixed formulation: forces at both grid points of outline edges were read as tractions |
| `point-forces-on-shells` | information | Mixed formulation: forces left at grid points of shells are concentrated forces (see [loads](#loads-along-an-edge)) |
| `forces-read-over-faces` | information | Mixed formulation: forces at every corner of faces of solids were read as tractions over them (see [loads](#loads-along-an-edge)) |
| `point-forces-on-solids` | information | Mixed formulation: forces left at grid points of solids are concentrated forces |
| `interpolation-on-solid-points` | warning | Mixed formulation: a `RigidInterpolation` holds grid points of solids without every corner of a face; they act as points, and the connection is softer than the faces |
| `moments-read-along-edges` | information | Mixed formulation: moments at both grid points of outline edges were read as a bending moment along them |
| `point-moments-on-shells` | information | Mixed formulation: moments left at grid points of shells are concentrated moments, whose rotation grows as the mesh is refined |
| `automatic-support-loaded` | warning | The automatic constraint of singular components takes a force: the load on a component without stiffness is lost, or a component whose stiffness is small but real does not move (see [singular components](static-inputs.md#singular-components)) |
| `weak-translation-held` | warning | The automatic constraint holds translations whose stiffness is small but not zero, as the deflection of a very slender bar |
| `transverse-shear-negligible` | warning | A shell property whose transverse shear stiffness is under $10^{-7}$ of its in-plane one, but not zero: its shells carry no transverse load, and their bending modes may be missing |
| `no-normal-mode` | warning, information | A subcase of normal modes without a mode: no element has a mass, or those that have one are held (warning); the range of its method holds no eigenvalue (information) |
| `shell-warped` | warning | Quadrilateral shells whose corners are far from a plane (more than 30 degrees between the two triangles of a diagonal) |
| `glue-coarse-secondary` | warning | A glued pair whose secondary surface has much larger elements than the primary one, which gives way between the points that hold it (see [glued meshes](#glued-meshes)) |
| `glue-offset-secondary` | warning | A glued pair whose secondary shells have their grid points far from their material, by an offset, and rotations that another relation makes dependent: the shells slip on the primary surface (see [glued meshes](#glued-meshes)) |
| `negative-load-factor` | warning, information | Buckling: load factors below zero, those of the preload reversed; a warning when no positive factor was found (see [eigenvalues](#eigenvalues)) |
| `shells-coincident` | information | `ClassicFormulation`: shells on the corner grid points of another one; their stiffnesses and masses add up. `MixedHybridFormulation` refuses them |
| `solid-numbering-reversed` | warning | Solids whose corners are numbered inside out; they are computed as the same solids in the right order |
| `solid-faces-not-joined` | warning | Faces of solids that lie on a face of another solid and share some of its grid points only: meshes that do not match, joined at these points and open between them |
| `shell-hinged-on-solids` | warning | `ClassicFormulation`: edges of shells on solids that no shell lies on there; the solids have no rotation, and the shells turn freely (see [shells on solids](#shells-on-solids)) |
| `shell-clamped-on-solids` | information | `MixedHybridFormulation`: the same edges, where the solids hold the rotation of the shells |
| `poisson-ratio-above-half` | warning | Isotropic materials of shells with a Poisson's ratio above 0.5 |
| `section-beyond-bounds` | warning, information | Sections of `BarProp` or `BeamProp` that no shape has, often a value written one field too early or too late: $J > I_1 + I_2$ (warning), $J > 4(I_1 I_2 - I_{12}^2)/(I_1 + I_2)$, the largest torsion constant of any homogeneous section with these inertias (information: the polar moment is often given for it), or $A^2/2\pi > I_1 + I_2$ (information: an area is also made large on purpose, for a bar that does not stretch) |
| `section-values-unlikely` | warning, information | Sections of `BarProp` or `BeamProp` whose values hardly go together, another trace of a value in the wrong field: a nonstructural mass under a millionth, or over a million times, that of the material, or a product of inertia without torsion constant (warning); a bending inertia above $10^4 A^2$ (information) |
| `mesh-coarse-for-curvature` | warning | Mixed formulation: the normals read from the mesh disagree by more than 0.1 degree between two shells: the mesh is too coarse or too irregular for its curvature, and the results may be far off (16 to 40 % on a thin cylinder under pressure); refine, or give the normals |
| `normals-read-from-mesh` | information | Mixed formulation: the normals read from the mesh disagree along edges read smooth; a mesh made on a known geometry can give them (see [curved shells](#curved-shells-the-normals-of-the-surface)) |
| `laminate-shear-factor` | information | Laminates whose transverse shear stiffness is not 5/6 of the sum of their plies (see [laminates](#transverse-shear-of-a-laminate)) |
| `stress-discontinuity` | information | With `NodeStressDiscontinuityOutput`: grid points where the stresses of the shells disagree (see [stresses at grid points](grid-point-stresses.md)) |
| `mesh-error` | information | With `ElemStressDiscontinuityOutput`: an estimate of the error the mesh makes on the stresses as a whole (see [the error of the mesh](grid-point-stresses.md#the-error-of-the-mesh)) |

## Checklist

| Item | Align | O_o_Solver |
| --- | --- | --- |
| Shell theory | Thin plate (no transverse shear) or shear-deformable | `shearMatId` of `ShellProp` blank: no transverse shear; given: shear-deformable |
| Transverse shear of a laminate | From the shear stresses of the stack, or 5/6 of the plies' shear moduli times their thicknesses | `Parameter;LaminateTransverseShear;Equilibrium` (default) or `FiveSixths`; `report` gives the stiffness and factor of each laminate |
| Temperature of a shell | One temperature change per element, the mean of its grid points, or the change of each grid point interpolated over the element | `Parameter;ShellTemperatureField;Mean` (default) or `GridPoints`, for `ShellQuad4` and `ShellTria3` in `ClassicFormulation`. It shows where the temperature varies over an element: at a held edge beside a heated zone, the reactions of the mean are several times those of the grid points |
| Rotation about the normal of a shell | A stabilising energy integrated over the element, or read at its corners, each against its own grid point (four times stiffer for a parallelogram, six times for a triangle) | `Parameter;ShellDrillingRule;Integrated` (default) or `GridPoints`, for `ShellQuad4` and `ShellTria3` in `ClassicFormulation`; `Parameter;ShellDrillingStiffness` scales both. It shows in the moments about the normal at held grid points, in a load put on that rotation, and in the rotations themselves |
| Rotation of a fastener end | The rotations of the grid points of the shell it pierces, or the slopes of the translations of the shell under it | `Parameter;FastenerSheetRotation;GridRotations` (default) or `Slopes`, for the Fastener and Weld sides tied to a shell in `ClassicFormulation` (`elements/fasteners/PiercingInterpolation.hpp` says what each gives, and measures the difference on a bolted flange) |
| Glued contact | The grid points of one surface tied to the other surface, or an elastic layer between the two | `Parameter;GlueMethod;PointTie` (default in `ClassicFormulation`) or `InterfaceLayer` (default in `MixedHybridFormulation`) ([glued meshes](#glued-meshes)) |
| Auxiliary points of a fastener | Eliminated in the element, or listed in the nodal tables | `Parameter;FastenerAuxiliaryPoints;<ID of the first>` (0 or absent: none, the default): the piercing points A and B and the four corners of each side's footprint, ten IDs per Fastener in the order of their element IDs, appended to every nodal table of every point (`src/api/FastenerAuxiliaryPoints.hpp`) |
| Redundant control surfaces of a trim | The smallest deflections, each over its largest allowed one, within the limits; or every free surface along the square of its largest deflection times its roll moment coefficient | `Parameter;TrimRedundantRule;LeastDeflection` (default) or `RollMoment` ([static aeroelasticity](static-aeroelasticity.md#redundant-control-surfaces)). The two agree only when the roll moment coefficients of the surfaces are in the ratio of their lift coefficients |
| Temperature of the materials | The temperature each element has, or one temperature for the model | `IsoMatTemperature` with `TableMaterial`, `TableMaterialShifted`, `TableMaterialScaled` or `TableMaterialPolynomial`, evaluated at the temperature of `TemperatureSelection;<set>;MaterialTemperature` (in linear statics, of the thermal load when the subcase gives none), each element at its own temperature, the mean of its grid points (or that of its `PlateTemperatureLoad` or `LineElemTemperatureLoad`): the subcases must come to one set, and the set must give every grid point a temperature; otherwise the run is refused, said (`material-temperature`). `materials-at-temperature` (information) says the temperatures taken (`solutions/common/MaterialTemperatures.hpp`) |
| Element formulation | Displacement elements, or a formulation converged on coarse meshes | `ClassicFormulation` (default) or `MixedHybridFormulation` |
| Geometry of curved shells | The surface the mesh was made on, or its grid points alone | Mixed formulation: the surface is read from the grid points, exactly for a plane, a sphere and a cylinder; elsewhere give the normal of the surface at the grid points (`formulationGeometry.normals`, `ShellNormal`) |
| Simple support | Soft (deflection held) or hard (deflection and the rotation about the edge normal held) | What the constraint cards hold; the thin-plate formulas are those of the hard support |
| Forces along an edge | Nodal forces of a line load, or point forces | Mixed formulation: forces at both grid points of an outline edge are read as a traction |
| Bending moment along an edge | Nodal moments that stand for it, or point moments | Mixed formulation: moments at both grid points of an outline edge are read as a moment along it; one alone stays a concentrated moment (`point-moments-on-shells`) |
| Load on a surface | A pressure, or the nodal forces that stand for it | Mixed formulation: give the pressure (`ShellPressureLoad`); forces left at grid points are concentrated forces (`point-forces-on-shells`) |
| Mass | Lumped or consistent | `Parameter;CoupledMass;1` for the consistent mass of the classic elements (default `-1`: lumped); the mixed formulation always uses its consistent mass |
| Mesh | A convergence sequence, not one mesh | Report the element count and the formulation with each value |
| Where a stress is read | At the same points: element centres, corners or grid points | Corner rows (`CornerResults`, the default of the mixed formulation) and `NodeStressOutput` ([stresses at grid points](grid-point-stresses.md)) |
| Eigenvalue units | Hz, rad/s, eigenvalue | The eigenvalue rows give `eigenvalue` (ω² or the load factor), `radians` and `cycles` |
| Time | The same work, threads and machine | `report` of every run: threads, kernels, sizes, stage times, memory |

## Theory: what each element converges to

The classic shells (`ShellQuad4`, `ShellTria3`, `ShellQuad8`, `ShellTria6`) are displacement elements with transverse
shear, written from the publications cited in their formulation documents
([four-node](shell-quad4-formulation.md), [three-node](shell-tria3-formulation.md),
[eight- and six-node](shell-quad8-tria6-formulation.md)). Like most displacement shells they approach the converged
value as the mesh is refined.

`MixedHybridFormulation` ([specification](mixed-hybrid-formulation-spec.md)) resolves the shear-deformable shell much
more closely on a given mesh: it reaches four to five digits of the shear-deformable solution where displacement elements
need many times more elements. It therefore converges to the shear-deformable answer, which is not the thin-plate
formula of a handbook: on a hard-supported square plate whose span is a hundred thicknesses the two differ by about
0.05 % (deflection, frequency and critical load), and by about one percent with soft supports (next section).

To compare with a thin-plate formula, give the section no transverse shear: leave `shearMatId` (field 6 of `ShellProp`)
blank. Both formulations then give the thin-plate value, the mixed one from coarse meshes. To compare with a
shear-deformable reference (a solid model, a thick-plate solution), keep the shear material.

## Curved shells: the normals of the surface

The shells of the mixed formulation compute on a smooth surface, which the solver reads from the grid points. The
reading has a plane, a sphere and a cylinder exactly. On any other surface the normal it gives a grid point is an
estimate, the less close the more irregular the mesh: on a distorted mesh of a doubly curved surface, most of the
error of the results is that of the geometry read, not of the elements.

A mesh made from the equation of a surface, or on the surface of a CAD model, has more than its grid points: it has the
normal of the surface at each of them. Give these normals, and the shells compute on them. Measured on patches clamped
on their outline under pressure, as the largest error of the displacement at five grid points against a regular mesh of
32 × 32 quadrilaterals (`wasm/test/validation/declared-normals.test.mjs`):

| Surface, mesh | Normals read from the mesh | Normals of the surface given |
| --- | --- | --- |
| Torus, 16 × 16 distorted quadrilaterals | 0.93 % | 0.03 % |
| Torus, 16 × 16 distorted triangles | 0.54 % | 0.03 % |
| Torus, 8 × 8 distorted quadrilaterals | 10.5 % | 0.33 % |
| Doubly sinusoidal surface, 16 × 16 distorted quadrilaterals | 0.07 % | 0.008 % |
| Doubly sinusoidal surface, 16 × 16 distorted triangles | 0.23 % | 0.004 % |
| Doubly sinusoidal surface, 16 × 16 regular quadrilaterals | 0.06 % | 0.0015 % |

**When they change the results, and when they do not.**

| Model | Effect of the normals |
| --- | --- |
| Distorted or irregular mesh of a torus, of a doubly curved panel, of a free-form surface | the largest: the table above |
| Regular mesh of a surface whose curvatures vary (the doubly sinusoidal surface above) | a smaller error to begin with, brought an order of magnitude nearer |
| Flat plate, however distorted | none: the reading has the plane, and the accuracy of the formulation on distorted flat meshes does not come from the normals |
| Sphere or cylinder, distorted or not (the roof, the pinched cylinder and the hemisphere of the usual benchmarks) | none: the reading has them |
| Flattened triangles (two angles near zero, the third near 180 degrees) on a curved surface | none is needed: such a triangle takes the normal of the elements around it, its own plane being far from the surface ([specification](mixed-hybrid-formulation-spec.md), section 4.4); the roof of Scordelis and Lo on rows of triangles of 160 degrees, or with a triangle of 179 degrees, gives the sag of the regular meshes to four digits |
| `ShellQuad8` and `ShellTria6` | none: an edge with a mid-side grid point is the parabola through it |
| Solids | none: their skin is read from the mesh |
| Classic shells | they take the same normals as the directors of their grid points; the figures above are those of the mixed formulation |

The run tells which case a model is in. Where the normals read from the mesh of two shells disagree along edges read
smooth, the information `normals-read-from-mesh` counts these edges, names the largest disagreement and says what to
give; it is absent on a plane, a sphere or a cylinder, and once every grid point of these edges has its normal. Above
a tenth of a degree it is the warning `mesh-coarse-for-curvature`: the mesh is too coarse or too irregular for its
curvature to be read from it, on a cylinder or a sphere too (4 × 4 cells moved by 0.3 of a cell on a quarter of a
cylinder under pressure give 0.58 to 1.41 times the exact displacement, and the exact one with the normals). Above
one degree the largest of these edges are also named by `geometry-kink` warnings.

**How to give them.**

1. Take the normal from the surface at each grid point of the shells:
   - a surface given by its point `x(a, b)`: the cross product of the two partial derivatives of `x` at the parameters
     of the grid point;
   - a surface given by an equation `f(x, y, z) = 0`: the gradient of `f` at the grid point;
   - a CAD surface: the normal that its geometry kernel evaluates at the parameters of the grid point.
2. Its length and its sense play no part; its components are in the basic coordinate system.
3. Give it with the ID of the grid point, in the model file or through the program:

   | JavaScript / WebAssembly | Python | C++20 | Model file |
   | --- | --- | --- | --- |
   | `formulationGeometry: { normals: [[12, 0, 0.6, 0.8]] }` | `formulation_geometry={"normals": [(12, 0, 0.6, 0.8)]}` | `DeckOptions::formulationGeometry` (`normalGrids`, `normalDirections`) | `ShellNormal;12;;0.;0.6;0.8` |

   A model of the mixed formulation needs a geometry declaration. The normals given through the program are one.
   `ShellNormal` records alone are not, since the models of the classic shells have them too: a model file that
   declares nothing else also says `Parameter;GeometryDeclarations;Given`.
4. Where the surface folds at a grid point, give one normal for each side, with a shell element of that side as a
   last item (`[15, 0, 1, 0, 301]`, `ShellNormal;15;;0.;1.;0.;301`).
5. On a mesh so coarse that two neighbouring elements turn by more than the fold angle of the model
   (`ShellNormalAngle`, 20 degrees), the edge between them is read as a fold where no normal is given (the warning
   `geometry-fold-by-angle` names it). A normal given without an element says that the surface does not fold at its
   grid point: the edges there are then smooth whatever the angle, and nothing else is to be declared. Give the
   normal at every grid point of the smooth surface, not at some of them only.
6. Check what the run took: its `geometry-report` information counts the corners of shells that take a declared
   normal and gives the largest angle between such a normal and the normal of its shell; a normal farther than the
   fold angle of the model (`ShellNormalAngle`, 20 degrees) is counted by the warning `geometry-normal-far`, and one
   farther than 45 degrees is refused (a normal of another grid point or of another coordinate system).

**What to avoid.**

- A normal computed from the mesh, such as the mean of the normals of the elements around a grid point: it is farther
  from the surface than what the solver reads, and makes the results worse. Without the geometry, give nothing.
- Grid points moved off the surface. To distort a mesh for a study, move the grid points in the parameters of the
  surface and take the normal at the moved parameters: the mesh is distorted, the geometry is not.
- Comparing without saying so: the normals are data that the mesh alone does not hold. Report that they were given
  with each value. The same `ShellNormal` records are read by the classic shells, so one model file serves both
  formulations.

The [example](examples/declared_normals.py) does all of it in Python on the distorted torus of the first row: it
prints `9.33e-03` with the normals read and `2.70e-04` with those of the surface, and
`python/tests/smoke.py` checks both figures on every wheel. Section 4.4 of the
[specification](mixed-hybrid-formulation-spec.md) gives the rules in full.

## Transverse shear of a laminate

Two programs given the same stack can differ in its transverse shear stiffness before any element is involved. Written
as `H = κ Σ Gk tk` along a material axis (`Gk` the transverse shear modulus of ply k, `tk` its thickness):

- many programs and closed forms take κ = 5/6 for every stack, the factor of a homogeneous section;
- O_o_Solver by default takes the stiffness from the shear stresses that the equilibrium gives in the stack
  ([laminated shells](composites.md#section-of-the-laminate)). κ is then 5/6 for one material only: 0.78 along the
  fibres of the outer plies of a carbon/epoxy [0/90]s and 0.66 across them, a transverse shear stiffness 7 % and
  21 % below that of the factor 5/6.

On a thick laminate the difference is visible in the deflections, the frequencies and the critical loads, and it does
not shrink with the mesh: it is a difference of model, not of discretisation. Before comparing:

1. read the information `laminate-shear-factor` of a run, which counts the laminates whose factor is more than
   1 % from 5/6 and names the furthest, and `report.laminateShear` (Python: `report["laminate_shear"]`): one row per
   laminate property, with its stiffness and its factor κ along the two axes;
2. where a factor is not 5/6 and the reference uses 5/6, run the model with
   `Parameter;LaminateTransverseShear;FiveSixths`: both then solve the same plate, and what is left is the elements
   and the mesh;
3. to judge which convention is closer to the structure, compare with a solid model of the stack: the default follows
   it more closely.

A mesh convergence sequence separates the two kinds of difference: a discretisation error falls as the mesh is
refined, a difference of convention stays.

## Supports: soft and hard simple supports

A simply supported edge of a shear-deformable plate can be held in two ways:

- **soft**: the deflection alone is held; the rotation about the normal to the edge, in the plane of the plate, is free;
- **hard**: the deflection and that rotation are held.

Example, a plate in the x-y plane with an edge along x (normal to the edge: y). The bending rotation of that edge is
about x and stays free in both cases. The soft support holds component 3 (the deflection) along the edge; the hard
support holds components 3 and 5 (the deflection and the rotation about y, which would twist the edge). A thin plate
cannot twist an edge whose deflection is held, so the distinction exists only with transverse shear.

The thin-plate formulas are those of the hard support. A soft support on a shear-deformable plate has an edge layer
about a third of the thickness wide, in which the twisting moment drops to zero; its converged values are about t/a
softer than the formulas. On a square plate 1 m wide and 10 mm thick, measured with the mixed formulation: deflection
+0.91 %, first frequency −0.48 %, critical load −0.94 % against the thin-plate formulas.

A mesh that does not resolve that layer lands between the two values, so a coarse mesh can look closer to the formula
than a fine one. The mixed formulation signals it with the warning `edge-layer-not-resolved` when a soft support lies
along elements deeper than four thicknesses. To compare:

- with a thin-plate formula: hold the rotation too (hard support), or give the section no transverse shear;
- with the converged soft-support value: add a row of elements about one thickness wide along the supported edges;
  2 × 2 elements plus that row give the converged values to 0.01 %.

## Loads along an edge

A line load is often given as forces at the grid points of the edge (half a share at the ends). The classic elements
take them as they are. On the mixed formulation's continuum a force at a point is a concentrated force, which moves its
grid point more than the section; the formulation therefore reads forces given at both grid points of an outline edge
as the linear traction along the edge whose consistent nodal forces they are (resultant force and moment unchanged),
and reports it with the information `forces-read-along-edges`. A force alone at one grid point stays a point force:
compare displacements away from it, or spread it over an edge.

The same holds for a load on a surface given as a force at each grid point (a pressure times the area around the
point). The classic elements take these forces as the load vector of the pressure. The mixed formulation takes each
as a concentrated force: the plate dimples at every loaded grid point, and the displacement there grows as the mesh is
refined instead of converging. The run says so once per load set with the information `point-forces-on-shells`, which
counts the forces left at grid points of the shells. Give the load itself: `ShellPressureLoad` for a load per unit
area, forces at both grid points of each loaded outline edge for a load along it.

On solids, forces at every corner of a face are read as the traction over the face whose consistent nodal forces they
are, resultant force and moment unchanged (`forces-read-over-faces`), and so are the forces that a `RigidInterpolation`
gives the faces it has whole. A force at a grid point alone stays a concentrated force (`point-forces-on-solids`): it
moves that grid point without limit as the mesh is refined, so give `FacePressureLoad`, or spread the force with a
rigid or an averaging element that has every corner of the faces it is attached to.

Buckling loads given as forces along an edge are thus read as the edge compression they describe: the critical load of a
simply supported plate (hard support) is exact with shear on 2 × 2 elements.

## Shells on solids

A plate that shares a line of grid points with a block is not the same structure in the two formulations:

| | `ClassicFormulation` | `MixedHybridFormulation` |
| --- | --- | --- |
| Rotation of the shell along the line | Free: the solids have three translations per grid point, and the line is a hinge | Held: it follows the rotation of the skin of the solids over the thickness of the shell |
| A plate held by nothing else | One more mode at zero frequency (`shell-hinged-on-solids`) | Clamped in the block (`shell-clamped-on-solids`) |

The hinge is the usual behaviour of displacement elements, and a mechanism when nothing else holds the plate. To clamp
it, continue the shells by one row on the faces of the solids, or join their edge to the solids by rigid elements over
the thickness; a hinge that is meant is modelled in the mixed formulation with two grid points at the same place, joined
in translation.

## Glued meshes

Two shells are glued where their surfaces meet, wherever their grid points are: the distance held against the tolerance
of the pair counts their thicknesses, their offsets and those of their laminates (`bottomOffset`). The joint is then the
one of the same shells without offsets, in both formulations. One case is left out: a secondary shell of
`ClassicFormulation` whose grid points are far from its material and have rotations that another relation makes dependent
(a rigid element, a multipoint constraint) slips on the other surface, and the warning `glue-offset-secondary` says so.

The surfaces that meet are those of the model given. A design that thins a glued sheet moves its skin away from the
other one, since the grid points stay where they are; the joint holds all the same, by the point tie as by the
interface layer. The final thicknesses written in a model of their own are another model, whose surfaces are farther
apart: move its grid points, or give the pair a tolerance (`ContactDistanceTolerance`) that covers the gap; the warning
`glue-points-outside-tolerance` counts the points left out.

On curved sheets of `ClassicFormulation` the tie carries the motion of the flat facets between the grid points of the
primary shell to the other sheet, and the error of coarse facets grows with that distance: on a cylinder of 50 mm in
cells of 10 mm, primary grid points 4 mm inside the middle surface lower the first frequency of two sheets of 2 mm by
15 %, and by 3 % in cells of 1.25 mm. Put the grid points of the primary shell on its middle surface, or refine it.

Two bodies joined by a glued contact need not have the same mesh, but the glue holds the primary surface through the
grid points of the secondary one: a primary surface of much smaller elements gives way between them, and gives way more
as it is refined. Two plates glued face to face over their whole extent, on their first frequency against the same
plates glued cell on cell:

| Size of the secondary cells over that of the primary ones | Loss of the first frequency |
| --- | --- |
| up to 1.7 | 1 to 2 % |
| 2 | 4 to 17 % |
| 3 | 6 to 26 % |
| 1/3 to 1/2 (the finer surface is the secondary one) | 0 to 3 % |

The two-ply laminates lose the least and the isotropic plates the most. A coarse plate on each side of a fine one, a
stack of three, loses up to 36 % at 2 and 48 % at 3. Above 1.8 the warning `glue-coarse-secondary` gives the two sizes:
exchange the two bodies of the pair, refine the secondary one, or glue by an interface layer.

### The interface layer

A model in `MixedHybridFormulation` makes its glued contacts another way, and a classic one does with
`Parameter;GlueMethod;InterfaceLayer`: an elastic layer without thickness between the two surfaces, integrated over
their common area (`elements/glue/GlueLayerElement.hpp` gives its formulas). `Parameter;GlueMethod;PointTie` ties the
points in any formulation. Neither body is the master, so the order of the pair and the mesh ratio no longer matter, and
a rigid motion of the bodies meets no force. The layer is much stiffer than the material beside it, not rigid. Free
plates of 100 × 80 mm in sheets of 1 mm, their first frequency against the plate in one piece (24 × 20 cells):

| Sheets, and their cells | `ClassicFormulation`, point tie | with the layer | `MixedHybridFormulation`, point tie | with the layer |
| --- | --- | --- | --- | --- |
| two, 12 × 10 and 12 × 10 | −3.2 % | −2.2 % | −0.2 % | −0.1 % |
| two, 12 × 10 and 8 × 7 | −4.3 % | −3.2 % | −2.6 % | −0.1 % |
| two, 12 × 10 and 6 × 5 | −18.3 % | −4.7 % | −17.4 % | −0.1 % |
| two, 18 × 15 and 6 × 5 | −18.2 % | −4.2 % | −25.9 % | −0.1 % |
| three, 6 × 5, 12 × 10 and 6 × 5 | −38.4 % | −7.7 % | −36.5 % | −0.5 % |
| three, 6 × 5, 18 × 15 and 6 × 5 | −37.3 % | −6.6 % | −48.2 % | −0.4 % |

In `ClassicFormulation` what remains is mostly the error of the coarse plate itself. `GlueOption` has no part in the
layer: a shell that ends on the other body, by its edge, is held over the section of that edge, moment included.

- It runs wherever the elements do, in both formulations: linear statics, normal modes and buckling, on the full and the
  condensed path, in the sensitivities and the optimization, in the residual structure and in the parts of a run with
  superelements, and beside external units. The point tie does too, but a part whose boundary points it would tie to the
  other body is refused: they already follow the residual structure.
- A design changes the thickness, the offset and the materials of the glued shells, and the layer follows. The faces
  that meet are found once, in the model: the bodies stay glued where they are in it, and the move of a grid point of a
  glued face is refused.
- An external unit whose zone holds both bodies replaces their layer with them. In `ClassicFormulation` the layer may
  also join a zone to the rest: its points are contour points, added to those the caller gives. In
  `MixedHybridFormulation`, whose layer acts on edges and faces, that is refused (`external-unit-glue-contour`).
- It is a part of the structure: every subcase selects the same contact (`glue-layer-one-contact`), where the point tie
  takes one contact per subcase.
- It is an element of the results: `GlueLayer`, with IDs after those of the model, has rows in the grid point forces
  and in the strain energies. Its share of the energy says how much the joints give; its tractions are not listed.
- It asks for the whole surfaces of the bodies (`contactFacesTable` of O_o_Model, from version 0.7.3 on).
- Two coarse plates side by side on a finer one still lose up to 13 % on a mode that bends the finer one along their
  common edge; coarse flat elements of `ClassicFormulation` on a curved skin are closer to it than their thickness,
  and lose as much.
- Its cost against the point tie depends on the meshes. Two plates glued over their whole area, in modes: the same
  time in `ClassicFormulation` (80 × 80 cells on 60 × 60); in `MixedHybridFormulation`, 0.7 to 0.9 times the memory
  and a third of the time where the cells of the two have about the same size (24 × 24 on 22 × 22 to 32 × 32 on
  24 × 24), 1.6 to 2.1 times the memory and about the same time where one mesh is two or three times coarser.

## Eigenvalues

- The twist of `Bar2`: a `Bar2` has no inertia about its own axis, the convention of the input format, so a line of
  `Bar2` alone has no torsional mode. The run says so with the information `bar-without-torsional-inertia`.
  `Parameter;Bar2TorsionalInertia;Polar` gives them that of their section, ρ·(I1 + I2) per unit length, as `Beam2` has.
- An eigenvalue of normal modes below zero, beyond the rounding of a rigid-body mode, gives the warning
  `negative-eigenvalue`: the stiffness is not positive semi-definite (a spring of negative stiffness, a direct matrix).
- Buckling of bars and beams: the differential stiffness takes every force of the preload, so a beam loaded in bending
  buckles sideways and a shaft under torque buckles too. A moment applied at a grid point is a semi-tangential one,
  which is what makes the members of a frame that meet at an angle exchange it without a spurious term. Programs that
  leave out the torque or the bending moments give other factors for frames in space.
- Pressures in buckling follow the surface they act on, unless `Parameter;FollowerStiffness;No` keeps their direction
  ([preloads](preloads.md#pressures-that-follow-the-surface)): 3 against 4 times EI/R³ for a ring.
- Modes of a rotating structure: the stiffening by the tension and the softening −ω²·M are both taken, unless the same
  parameter is `No`; the gyroscopic forces are not ([preloads](preloads.md#rotating-structures)).
- Buckling without a load factor: the warning `no-buckling-mode` (an information when the method gives a range).
- Load factors below zero: without a range, a method takes the factors nearest zero of either sign, and a factor below
  zero is that of the preload reversed. The message `negative-load-factor` counts them and gives the lowest positive
  one; it is a warning when the search found no positive one, and an information otherwise (a plate in shear always has
  factors of both signs). A lower bound of 0 on the method leaves them out.
- Mass: the classic elements use a lumped mass unless the model sets `Parameter;CoupledMass;1`; consistent and lumped
  masses give frequencies that bracket the converged one differently. The mixed formulation always uses its consistent
  mass (and reports it with an information message when a lumped mass is requested).
- Rows of an eigenvalue table: `eigenvalue` is ω² (rad²/s²) for normal modes and the load factor for buckling;
  `cycles` is the frequency in Hz.
- A free structure has six zero frequencies (rounded zeros of either sign) before its first elastic mode.

## Mesh density

Compare convergence sequences: the same structure on two or three meshes refined by halving, with each value given with
its element count and formulation. A single coarse mesh says more about the elements than about the solver, and a
single fine mesh hides which solver gets there first. The [structural benchmark comparison](structural-benchmark-comparison.md)
shows both formulations on such sequences.

## Run time

- **Threads.** Natively (Python, C++) an analysis runs on every core of the machine unless `threads` asks otherwise; the
  results do not depend on the count. The default JavaScript package runs on its calling thread; the shared-memory
  package (`O_o_Solver-wasm-threads.zip`, [threading guide](threading.md)) runs on several.
- **What to time.** Reading the model file, building the snapshot and running the analysis are three steps; time each
  apart. The `report` of a run gives its wall time, the time of each stage (setup, assembly, factorisation, solve or
  eigenvalues, recovery), the threads, the dense kernels (`avx2` on a recent x86-64 processor), the degrees of freedom
  and the largest memory its budget held.
- **What to compare.** Compare times at the same accuracy rather than on the same mesh: the mixed formulation costs much
  more per element than the classic one, and reaches a given accuracy with far fewer. For size, the classic formulation
  is the one to compare. [Large models](large-models.md) gives the measured scaling.
- **Which path.** An analysis takes the full path, one factorisation of the whole model, unless its settings ask for
  the [condensed path](condensation.md) (`condensation`), which is slower on a model whose factor fits the memory
  with results asked everywhere. Time the full path against another direct solver.
- **First run and next runs.** The first analysis of a process maps its memory for the first time; the next ones take
  again the large blocks the solver kept (natively, 1 to 3 % faster on the measured case, 6 % when the application
  lets them add to the memory in use:
  [memory kept between analyses](large-models.md#memory-kept-between-analyses)). Say which one a time is.
