# Static aeroelasticity (SOL 144)

A static aeroelastic analysis couples the structure with a steady aerodynamic model: the air loads deform the
structure, and the deformed structure changes the air loads. O_o_Solver gives three things from it:

- the **trim** of each subcase that selects one: the values of the trim variables that balance the vehicle, the
  pressures of the boxes, the loads and the structural results of the trimmed state;
- the **stability and control derivatives** of each trim variable, rigid and elastic;
- the **divergence** dynamic pressures of each subcase that asks for them.

The aerodynamic model is laid on the boxes of the `AeroLiftingPanel1` panels, joined to the structure by splines:
the doublet lattice at zero frequency below Mach 1, panels of constant pressure [above](#supersonic-flow). This
page says what the analysis reads, the conventions it follows where the model format leaves a choice, and what it
gives back.

## Running it

The analysis is `aeroelastic` in the three interfaces; the deck has `SolutionSequence;144`.

```javascript
const run = solver.run(model, "aeroelastic");
for (const trim of run.aeroelastic.subcases) console.log(trim.subcase, trim.variables);
for (const divergence of run.aeroelastic.divergence) console.log(divergence.subcase, divergence.machs);
```

```python
run = oo_solver.model_from_reader(oo_model.read_model("wing.oos")).run("aeroelastic")
for trim in run["aeroelastic"]["subcases"]:
    print(trim["subcase"], trim["variables"])
for divergence in run["aeroelastic"]["divergence"]:
    print(divergence["subcase"], [(m["mach"], m["dynamic_pressures"]) for m in divergence["machs"]])
```

In C++, `oos::api::runAnalysis(model, oos::api::Analysis::Aeroelastic, settings)` returns the same results in
`AnalysisOutput::aeroelastic` (`oos::solutions::TrimResults`).

## What a subcase selects

| Case Control command | Card it selects | What it asks for |
| --- | --- | --- |
| `TrimSelection` | `AeroTrim`, `AeroTrim2` | A trim at one Mach number and dynamic pressure |
| `DivergenceSelection` | `AeroDivergence` | The divergence dynamic pressures at the Mach numbers of the card |
| `ControlScheduleSelection` | `AeroControlSchedule` | The schedules of the control surfaces of the trim |
| `StaticLoadSelection` | Load cards, `EnforcedMotionConstr` | Applied loads and enforced displacements of the trim |
| `TemperatureSelection` (load part) | Temperature cards | Thermal loads of the trim |

A subcase needs a trim, a divergence analysis or both. The constraints (`SinglePointConstrSelection`,
`MultiPointConstrSelection`) and the supports (`FreeBodySupport`) are those of the subcase; the subcases that share
them share one factorisation.

## The trim

The trim variables are the rigid-body motions the model declares (`AeroRigidTrimVariable`: the angle of attack, the
side slip, the three rates, the six accelerations), its control surfaces (`AeroControlSurface`) and its controllers
(`AeroController`). An `AeroTrim` card fixes some of them; the others are solved for, unless an `AeroTrimLink` ties
them to others or an `AeroControlSchedule` schedules them.

The equations are the equilibrium of the motions held by the `FreeBodySupport` degrees of freedom, one equation per
supported degree of freedom. With as many free variables as equations the trim is a linear system. With fewer it is
refused, naming the variables. With more, see [redundant control surfaces](#redundant-control-surfaces).

### Loads beside the air and the inertia

On the full path of an analysis, a trim subcase takes:

- **applied loads**: the load set of `StaticLoadSelection`;
- **thermal loads**: the temperatures of `TemperatureSelection`. They deform the structure, which changes the
  pressures, and the stresses are those of the thermal case (the thermal strain is subtracted);
- **enforced displacements**: the enforced values of the `SinglePointConstr` cards of the subcase's constraint set
  and the `EnforcedMotionConstr` of its load set.

The condensed path takes none of the three, and the design derivatives of a trim take the applied loads alone; a
subcase that asks for more is refused, naming it.

### Control surfaces

A control surface turns its boxes about the y axis of its hinge system. A surface with a **second component**
(`frameId2`, `boxListId2`) turns the boxes of its second list about the y axis of the second system by the same
angle: the two halves of an elevator on one hinge line, or two ailerons whose hinge systems are turned opposite ways
so that one variable deflects them opposite ways. A box may be in one list only. The hinge moment of the surface is
the sum of the moments of its components, each about its own hinge line, and each component has its hinge moment
monitor point (the second one is named after the surface with the suffix `-2`).

### Scheduled control surfaces

An `AeroControlSchedule` gives the deflection of a control surface as a table over the angle of attack and the Mach
number (`AeroFactorList` cards; angles in radians, the angles varying fastest in the table). A subcase applies the
schedules of the set its `ControlScheduleSelection` selects, to the control surfaces its trim card neither fixes nor
frees.

This solver reads the table as follows:

- the deflection is **linear between the listed values**, in the angle of attack and in the Mach number;
- **beyond the first or the last listed value the line of the two nearest ones goes on** (a linear extrapolation). A
  warning (`trim-schedule-extrapolated`) says when a schedule is read beyond its table;
- when the angle of attack is itself a free variable, the trim is solved on one range of the schedule at a time until
  the angle found is in the range it was solved on.

### Redundant control surfaces

A trim with more free variables than supported degrees of freedom has more than one solution. This solver takes the
one of **least control surface deflection**: it minimises the sum of the squares of the deflections of the control
surfaces, each divided by its largest allowed deflection (the larger of its two position limits in magnitude, π/2
by default), within

- the position limits of the control surfaces (`deflectionLowerLimit`, `deflectionUpperLimit`), and
- their hinge moment limits (`hingeMomentLowerLimit`, `hingeMomentUpperLimit`).

The free variables that are not control surfaces (an angle of attack, an acceleration) cost nothing and are found
from the equations; there may be at most as many of them as equations. A trim that no deflection within the limits
balances is refused. The result says that the trim was redundant (`isRedundant`) and what sits on a limit
(`limitsReached`), and an information diagnostic (`trim-redundant`) repeats it.

The least-deflection objective is a convention of this solver. Fix the surfaces, link them (`AeroTrimLink`) or
schedule them to impose another choice.

### Trim variables with user-defined aerodynamics

A controller (`AeroController`), or any trim variable, can be given aerodynamic effects the lattice does not compute:

| Card | What it adds to the variable |
| --- | --- |
| `AeroDownwash` | A downwash on the boxes, in radians (a positive one is a positive incidence) |
| `AeroPressureVector` | Pressure coefficients on the boxes, added to those the lattice computes |
| `AeroForceVector` on the structure | A load set, absolute or per unit dynamic pressure |

Each card is a vector for one state of the variables, its `AeroControlVector`. This solver reads it linearly: the
control vector must name **one** trim variable with a magnitude that is not zero, and the effect of a unit of the
variable is the vector divided by that magnitude. A card applies to the trims at its Mach number, on a model of its
two symmetries. A control vector with several variables, and a force vector on the aerodynamic mesh, are refused,
naming the card. The matrices are those of the direct matrix input: a `DirectMatrix` with one row per box, in the
order of the boxes, or a `DirectMatrixAeroJ` by box ID.

A free or linked variable that neither the lattice nor a user vector gives an effect to is refused
(`trim-user-variable`).

### A weighting of the theoretical forces

The matrix `AeroWeightingMatrix` of the direct matrix input (`AeroWeightingFactor` is its other name) corrects the
forces the lattice computes with measured or better-computed ones. It acts on the loads of the boxes at their centers,
two a box: the normal force, then the moment that works in the slope of the box. A `DirectMatrix` has two rows and
two columns a box, in the order of the boxes; a `DirectMatrixAeroK` names them by box ID with the component 3 (the
force) or 5 (the moment).

The weighted loads are what loads the structure, so the weighting enters the trim, the elastic derivatives and the
divergence; they are also what the rigid derivatives, the hinge moments, the monitor points and the box forces and
moments of the results sum. The pressure coefficients are not changed. A uniform weighting of 1.2, for instance,
gives the trim of a dynamic pressure 1.2 times higher. The identity is read as no weighting.

A weighting together with pressures given beside the lattice's (`AeroPressureMatrix`, an `AeroPressureVector`) is
refused: the ones would be weighted and not the others.

## Interference groups

Each panel and each body names its interference group. Lifting surfaces and bodies of different groups do not act
on each other: each group is solved as if the others were not there. Give one group to everything that flies
together; a blank group is the group 0.

## Slender bodies

An `AeroBody2` is a body along the flow (a fuselage, a tank, a nacelle), cut into slender elements, with the
half-width of its section at each cut (`AeroBodyProp2`: one value at each end of the elements, so one more than the
elements). It moves along z, along y or both, as its property says.

- **Its own forces.** A body at an incidence carries the plane flow about each of its sections, and each element
  takes the change of the crossflow momentum along it: between the half-widths a1 and a2, at the incidence α, a force
  2π·q·α·(a2² − a1²). A body alone so lifts by 2π·q·α times the square of its base radius, and a closed body carries a
  couple and no lift.
- **Its effect on the lifting surfaces.** The body turns the flow around it: beside a cylinder of radius a the flow
  rises by α·a²/y² at the distance y, and the boxes there see that much more incidence.
- **Its motion.** The elements are splined as boxes are (a beam spline on them runs along the body), and the trim
  variables act on them as on the boxes.

- **The effect of the lifting surfaces on it.** The lifting surfaces of its group see the body as its interference
  tube, a circular cylinder about its axis cut into interference elements (their number or their list on the
  `AeroBody2`; their radius is the width of the `AeroBodyProp2` or the mean of the two values of its list of
  interference half-widths at the ends of each element).
  - Each box has an image in the tube: the horseshoe vortex between the images of the two ends of its quarter-chord
    line, at the radius squared over their distance from the axis, with the opposite circulation. Where the flow is
    plane, far behind the box, a vortex and its image send no flow through the tube. The image is what the body does
    to the lifting surfaces around it (a wing that starts on the tube lifts as if it went on into the body), and
    the force on its bound vortex is the load the box gives the body: a wing from y1 to y2 beside a body of radius a
    carries over to it its lift times a²/(y1·y2) (Lennertz). The load is put on the slender element at the station
    of the quarter-chord line.
  - Near the quarter-chord lines the flow is not plane, and the images leave a flow through the tube. Each
    interference element answers the mean of it, read at the angles of the `AeroBodyProp2` around its mid section,
    by doublets on the axis whose strength is solved with the pressures of the boxes. They act on the boxes, and
    give the body a moment and no force: an element of length Δx and strength μ takes the moment −2·q·μ·Δx on its
    slope (nose up for a positive strength).
  - Only the boxes whose quarter-chord line is between the two ends of the tube have an image. An end of a
    quarter-chord line inside the tube is an error: start the surface on the tube.

In the results, an element of a body is a box of its own, with the ID of the element: its box force is the force of
the element, and its "pressure" is its normalwash. A body that moves along z and y has two entries of the same ID.
The interference elements follow, with the IDs after those of the slender elements of their body: their "pressure"
is the strength of their doublets, and they carry no force.

In a half model (`AeroStaticParams` symmetric or antisymmetric about the xz plane), a body on the plane is whole in
the model: it acts on the boxes with its whole strength, takes the images of the boxes and of their mirrors, and half
of its loads are those of the model, as half of the structure is. A body beside the plane has its mirror like any
box.

**Limits.** The interference needs interference elements with their angles (at least three an element) and a
circular section (aspect ratio 1); a body without them keeps its own forces and its effect on the lifting surfaces,
and the warning `body-interference-not-computed` names it. A section that is not a circle uses one line of doublets
of the strength of the ellipse. The slender elements of a body do not enter the mean flow of its own tube.

## Supersonic flow

Above Mach 1 each box of an `AeroLiftingPanel1` panel is a panel of constant pressure in the linearised supersonic
flow (B² = M² − 1). The model does not change: the same panels, splines, trim variables, control surfaces, monitor
points, divergence analysis, design derivatives and results. The Mach number of the `AeroTrim` or of the
`AeroDivergence` selects the method.

- **What a box is.** Its pressure is constant over its area and acts at the middle of its chord at mid span; the
  flow is met at 95 % of that chord. (Below Mach 1 the load of a box is on its quarter-chord line and the flow is
  met at three quarters of its chord.)
- **What the method reproduces.** A wing without ends carries the pressure of Ackeret, Δcp = 4α/B, on every box to
  round-off. A surface outside the Mach cones of another does not feel it: at Mach √2, two wings of the same chord
  one above the other, more than a chord apart, lift exactly as if each were alone. The wake of a surface is part
  of its panels: a tail inside the Mach cones of a wing feels its downwash.
- **One regime in a run.** The two methods place the points of the boxes differently, so a run takes the Mach
  numbers of one side of Mach 1; a model with subsonic and supersonic subcases is solved in two runs, with the
  `subcases` setting of the analysis. Mach 1 itself has no linearised flow and is refused.

The lift-curve slope of three half wings with their mirror, at Mach √2 (B = 1), against the linearised theory, with
n boxes along the span and n along the chord:

| Wing | Theory | n = 4 | n = 8 | n = 16 | n = 24 |
| --- | --- | --- | --- | --- | --- |
| Rectangular, aspect ratio 2: slope | 3 | 3.099 | 3.051 | 3.026 | 3.018 |
| Rectangular, aspect ratio 2: centre of pressure over the chord | 0.4444 | 0.4502 | 0.4465 | 0.4452 | 0.4449 |
| Delta, leading edges ahead of the Mach cone of the apex (B·tan ε = 2): slope | 4 | 4.136 | 4.068 | 4.034 | 4.023 |
| Delta, leading edges behind the Mach cone of the apex (B·tan ε = 0.5): slope | 2.594 | 3.195 | 2.874 | 2.726 | 2.680 |

A leading edge behind the Mach cone of its apex (a subsonic leading edge) carries an infinite pressure in the
theory, which boxes of constant pressure follow slowly: refine the mesh towards such an edge, and expect the lift
from above.

**Limits.** The slender bodies (`AeroBody2`) are computed below Mach 1 only: a model with bodies is refused above.
The two sides of a box must be along the flow, which they are when the chords of the panel are along the x axis of
the aerodynamic coordinate system. The theory is linear: it has no thickness, no shock of finite strength and no
leading-edge thrust, and it degrades near Mach 1 as B goes to zero.

## Splines

The splines carry the motion of the structure to the boxes and the loads of the boxes back to the structure.

| Card | Interpolation |
| --- | --- |
| `AeroSurfaceSpline1`, `AeroSurfaceSpline4` | The infinite plate spline (methods `InfinitePlateSpline`, `ThinPlateSpline`) |
| `AeroSurfaceSpline1`, `AeroSurfaceSpline4`, method `FiniteSurfaceSpline` | The finite plate spline: a plate of `elemCountX` by `elemCountY` elements laid over the points |
| `AeroSurfaceSpline4`, method `RigidSurfaceSpline` | The radial interpolation: a function of Wendland that vanishes beyond the core radius of the card (`WendlandFunction0`, `WendlandFunction2`) |
| `AeroBeamSpline2`, `AeroBeamSpline5` | The beam spline |
| `AeroSplineEquation3` | One component of one box as a combination of components of grid points |
| `AeroRigidSpline` | The boxes of a list as the rigid body that six components of grid points hold |

An `AeroSplineEquation3` gives the plunge of its box (component 3) or its rotation about its span (component 5); a
box may have one equation for each, and the components of the grid points are those of their displacement systems.
The six components of an `AeroRigidSpline` must fix the three translations and the three rotations of a body.

The radial interpolation keeps, as the plate spline does, a polynomial part that carries the rigid motions to every
box, whatever the core radius: a structural point then adds its own motion to the boxes within the radius only.
This is a choice of this solver.

The finite plate spline is a rectangular plate cut into elements, which passes through the structural points (or is
tied to them by springs of the flexibility of the card) and is free elsewhere: of the deflections its mesh can take,
the one of least bending energy. The plate covers the rectangle of the points and of the boxes, a twentieth wider on
each side, and its elements are bicubic. That extent, and a bending energy without the Poisson coupling (the one the
infinite plate minimises), are choices of this solver. Like the others, it carries a rigid motion exactly.

## Divergence

A structure held at its supports diverges at the dynamic pressure where the air loads of a deformation hold that
deformation with no other load. For each Mach number of its `AeroDivergence` card, a subcase gives the lowest of
these pressures, as many as the card asks for (`rootCount`).

They are the reciprocals of the largest positive real eigenvalues of the matrix that turns the pressures of the boxes
into the pressures their deformation of the structure induces at a unit dynamic pressure. Only positive real
eigenvalues are divergences; the eigenvalues below a millionth of the largest are taken as zero.

| Result | Meaning |
| --- | --- |
| `machs[].dynamicPressures` | The divergence dynamic pressures at that Mach number, increasing; empty: none |
| `machs[].isComplete` | False when the search stopped before every root was settled |
| `rootCount` | The roots the card asks for |

A Mach number without a divergence gives an information (`divergence-none`), fewer roots than asked for another
(`divergence-fewer-roots`). The divergence reads neither the loads nor the trim variables of the subcase.

As an example, a rigid wing of chord 1 and span 2 (16 boxes) that pivots at mid-chord on a pitch spring of 1000
diverges at a dynamic pressure of 605.7 at Mach 0, 590.9 at Mach 0.3 and 541.1 at Mach 0.6: the spring divided by
the pitching moment of a unit angle of attack about the pivot, which grows with the Mach number.

## Monitor points

A model can ask for the loads of a part of the vehicle at a point:

- a `MonitorIntegratedLoad1` sums the loads of a component, an `AeroComponent` or an `AeroComponentUnion`: the boxes
  of `AeroBoxList` cards, every box of aerodynamic panels, or the grid points of `IdListSet1` cards;
- a `MonitorNodeForceSum3` sums, at the grid points of a set, the forces of the elements of another set and the
  nodal loads its last field does not exclude: with the letter `S`, for instance, the load a section carries without
  the forces of its supports.

Each trim subcase gives their six loads, per contribution (the air on the rigid and on the elastic vehicle, the
inertia, the applied loads), beside the points the trim adds itself: the whole vehicle on the boxes and on the
structure, and the hinge moment of each control surface. A point whose component, list or set does not exist is
left out with a warning (`monitor-unresolved`).

Three related cards are read and reported as not computed (`output-not-computed`), and the analysis runs without
them: `MonitorDisplacement`, `MonitorChordNormalCoeffs` and `AeroControlSurfaceNodes`.

## Results of a trim subcase

| JavaScript | Python | Meaning |
| --- | --- | --- |
| `variables` | `variables` | The value of every trim variable, with its state in JavaScript |
| `derivatives`, `reference` | | The coefficients CX to CMZ of each variable: rigid, elastic restrained and unrestrained, inertial |
| `hingeMomentDerivatives`, `hingeMoments` | | The hinge moment coefficients and the trimmed hinge moments |
| `pressures`, `boxForces`, `boxMoments` | `pressures`, `box_forces`, `box_moments` | The trimmed pressure coefficient, normal force and moment of each box |
| `supportAccelerations` | | The accelerations of the supported degrees of freedom |
| `isRedundant`, `limitsReached` | `is_redundant`, `limits_reached` | A redundant trim and the limits it sits on |
| `monitorLoads`, `monitor3Loads` | | The loads of the monitor points |

The structural tables (displacements, constraint forces, element results) are those of the trimmed state, in the
tables of the run as for a static analysis.

## Diagnostics

| Code | Severity | Meaning |
| --- | --- | --- |
| `trim-missing` | error | A subcase with neither a trim nor a divergence analysis |
| `trim-applied-loads`, `trim-enforced` | error | Loads the condensed path or the design derivatives do not take |
| `trim-user-variable` | error | A free variable without an aerodynamic effect |
| `user-vector-control`, `user-vector-mesh` | error | A user vector this solver does not read |
| `trim-weighted-pressures` | error | A weighting together with the pressures of a user vector |
| `schedule-set-missing`, `schedule-list` | error | A schedule that is missing or whose lists do not agree |
| `divergence-set-missing`, `divergence-mach`, `trim-mach` | error | A divergence card that is missing, or a Mach number of 1 or below 0 |
| `trim-schedule-extrapolated`, `trim-schedule-unused` | warning | A schedule read beyond its table, or not applied |
| `monitor-unresolved` | warning | A monitor point left out: its component, list or set does not exist |
| `body-interference-not-computed` | warning | The effect of the lifting surfaces on the bodies named is missing |
| `output-not-computed` | warning | An output card this version does not compute |
| `divergence-search-stopped` | warning | Roots may be missing: ask for fewer |
| `trim-redundant` | information | The least-deflection trim was taken; what sits on a limit |
| `divergence-none`, `divergence-fewer-roots` | information | No divergence, or fewer roots than asked for |

## What is not supported

- Panels other than `AeroLiftingPanel1` and `AeroBody2` (Mach boxes, strips, piston theory).
- Mach 1, subsonic and supersonic Mach numbers in one run, and slender bodies above Mach 1.
- The effect of the lifting surfaces on a body whose section is not a circle or that has no interference elements
  with their angles; bodies together with a weighting of the forces, with pressures given beside the lattice's,
  with a symmetry about the xy plane, or in a design.
- The displacement of a monitor point, the strip coefficients of a panel, and the inertia of the structure of a
  control surface in its hinge moment.
- `AeroFiniteSurfaceSpline6`, `AeroFiniteBeamSpline7`, `AeroSplineRelaxation` and `AeroUserSpline`; the radial
  method of a beam spline.
- Force vectors on the aerodynamic mesh, and a weighting of the theoretical forces together with pressures given
  beside them.
- On the condensed path: applied loads, thermal loads, enforced displacements and force vectors of a trim.
- The design derivatives of a subcase with thermal loads, enforced displacements, scheduled or redundant control
  surfaces, user-defined vectors or a weighting of the forces, and of a divergence analysis.

Each is refused with a message that names the card or the subcase.
