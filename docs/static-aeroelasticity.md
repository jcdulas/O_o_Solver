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

Pressures given beside the lattice's (`AeroPressureMatrix`, an `AeroPressureVector`) are not theoretical, and a
weighting leaves them as they are: their forces q·Δcp·A act at the quarter chords of their boxes (at their centers
above Mach 1), unweighted, on the structure and in every sum of the results. The pressure coefficients of the results
are the sum of the two. The slender bodies leave them alone in the same way: a pressure given on a box of a wing gives
the body no carried-over lift, and a pressure given on an element of a body is refused.

## Interference groups

Each panel and each body names its interference group. Lifting surfaces and bodies of different groups do not act
on each other: each group is solved as if the others were not there. Give one group to everything that flies
together; a blank group is the group 0.

## Slender bodies

An `AeroBody2` is a body along the flow (a fuselage, a tank, a nacelle), cut into slender elements, with the
half-width of its section at each cut (`AeroBodyProp2`: one value at each end of the elements, so one more than the
elements). Its section is a circle, or an ellipse whose height is the aspect ratio of the property times its width. It
moves along z, along y or both, as its property says.

- **Its own forces.** A body at an incidence carries the plane flow about each of its sections, and each element
  takes the change of the crossflow momentum along it: between the half-widths a1 and a2, at the incidence α, a force
  2π·q·α·(a2² − a1²). A body alone so lifts by 2π·q·α times the square of its base radius, and a closed body carries a
  couple and no lift.
- **Its effect on the lifting surfaces.** The body turns the flow around it: beside a cylinder of radius a the flow
  rises by α·a²/y² at the distance y, and the boxes there see that much more incidence. Beside an elliptic section
  the flow is that about the ellipse: a wing from 1.5 to 2 half-widths from the axis sees 31 % more incidence beside
  a section half as high as wide, and 29 % beside one twice as high (a circle gives 33 %).
- **Its motion.** The elements are splined as boxes are (a beam spline on them runs along the body), and the trim
  variables act on them as on the boxes.

- **The effect of the lifting surfaces on it.** The lifting surfaces of its group see the body as its interference
  tube, a cylinder about its axis cut into interference elements (their number or their list on the `AeroBody2`;
  their half-width is the width of the `AeroBodyProp2` or the mean of the two values of its list of interference
  half-widths at the ends of each element). The section of the tube has the aspect ratio of the body: a circle of
  radius a, or an ellipse of half-width a and half-height b.
  - Each box has an image in the tube. In a circle it is the horseshoe vortex between the images of the two ends of
    its quarter-chord line, at the radius squared over their distance from the axis, with the opposite circulation.
    In an ellipse it is the image of the same plane flow, found by mapping the ellipse to a circle: a horseshoe
    vortex for the ends that are near the tube, and lines of doublets around the foci of the section. Where the flow
    is plane, far behind the box, a vortex and its image send no flow through the tube. The image is what the body
    does to the lifting surfaces around it (a wing that starts on the tube lifts as if it went on into the body), and
    its force is the load the box gives the body: a wing from y1 to y2 beside a body of radius a carries over to it
    its lift times a²/(y1·y2) (Lennertz), and beside an ellipse its lift times (e(y1) − e(y2))/(y2 − y1) with
    e(y) = a·(a + b)/(y + √(y² − a² + b²)). A flat body takes more of the lift of its wing than a circular one of the
    same width, a tall body less. The load is put on the slender element at the station of the quarter-chord line.
  - Near the quarter-chord lines the flow is not plane, and the images leave a flow through the tube. Each
    interference element answers the mean of it, read at the angles of the `AeroBodyProp2` around its mid section
    (the point of the angle θ is at a·cos θ along y and b·sin θ along z from the axis), by the doublets of its
    section, whose strength is solved with the pressures of the boxes. They act on the boxes, and give the body a
    moment and no force: an element of length Δx and strength μ takes the moment −2·q·μ·Δx on its slope (nose up for
    a positive strength; above Mach 1 the strength varies along the body and the length is that of its integral).
  - Cut the tube finely beside the lifting surfaces. The couples of the interference elements place the carried
    lift along the body: for a wing of chord 0.5 beside a cylinder of radius 1, elements as long as half the chord
    to the chord left a moment of a tenth of that of the carried lift about the quarter-chord line; elements of an
    eighth of the chord, three thousandths. Far from the lifting surfaces long elements do.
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

**Limits.** The interference needs interference elements with their angles (at least three an element); a body
without them keeps its own forces and its effect on the lifting surfaces, and the warning
`body-interference-not-computed` names it. The doublets of an elliptic section are on lines along the segment between
its foci (one line on the axis for a circle). The slender elements of a body do not enter the mean flow of its own
tube. The images in an ellipse cost more than those in a circle (some thirty lines a box in place of one horseshoe),
and a section flatter than about a third of its width, or taller than three times, loses precision for the boxes
whose images fall near its foci.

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
- **Both regimes in a run.** A run takes Mach numbers below and above 1 together, in its trims and in the list of
  an `AeroDivergence`: each subcase, and each Mach number of a divergence analysis, is solved by the method of its
  side of Mach 1, and gives what a run of that side alone gives. The two methods place the points of the boxes
  differently, so the run builds the aerodynamic model once for each side it meets (boxes, splines, hinge lines,
  monitor points); the structure, its factorisation and the supports are shared. A design may mix them as well. Mach
  1 itself has no linearised flow and is refused.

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

**Limits.** The two sides of a box must be along the flow, which they are when the chords of the panel are along
the x axis of the aerodynamic coordinate system. The theory is linear: it has no thickness, no shock of finite
strength and no leading-edge thrust, and it degrades near Mach 1 as B goes to zero.

### Slender bodies above Mach 1

The [slender bodies](#slender-bodies) of a model are taken above Mach 1 with the same cards, the same elements and
the same results as below.

- **What does not change.** The forces of the slender body theory do not depend on the Mach number: an element of a
  body takes the same force 2π·q·α·(a2² − a1²), a wing gives its body the same share of its lift through its images
  (a²/(y1·y2) of the lift of a box beside a circular tube), and an interference element takes a moment and no force.
- **What changes.** A body acts on a box only behind its Mach cones: a box ahead of the cone of the nose of a body
  does not feel it. The image of a box in a tube is a panel of constant pressure between the images of its two
  sides, at the stations of the box; the doublets of the slender and of the interference elements act by their
  supersonic flow, with a strength that varies smoothly along the body. Each interference element still answers the
  mean flow through its tube at its mid section, as below Mach 1. Far behind a change the flow is the plane flow of
  the subsonic method: a small wing far behind the nose of a long cylinder sees the incidence raised by α·a²/y² at
  any Mach number.
- **How to model.** Start the interference tube ahead of the lifting surfaces by B times its half-width or more,
  and carry it behind them as far as their Mach cones stay on the body. Cut it into elements of a quarter to a half
  of its half-width beside the surfaces. Beside an elliptic tube, keep the boxes smaller than the radius of curvature
  of the section where the surface meets it.

The method was checked against the linearised supersonic flow itself, computed apart from the solver by marching
the equation of the flow along the stream about a cylinder with two wings. Two rectangular wings of chord 2a and
span 2a on a cylinder of radius a, all at the same incidence, with 24 by 24 boxes a wing and interference elements
a/4 long; lift over the dynamic pressure and the incidence, for a = 1:

| Mach | | Wings alone | Wings from the tube: wings | body | Wings from 1.5a: wings | body |
| --- | --- | --- | --- | --- | --- | --- |
| 1.118 (B = 0.5) | linearised flow | 12.69 | 34.40 | 13.24 | 15.64 | 2.90 |
| | solver | 13.81 | 32.76 | 12.98 | 16.04 | 3.03 |
| 1.414 (B = 1) | linearised flow | 16 | 30.48 | 11.70 | 18.97 | 3.50 |
| | solver | 16.31 | 31.27 | 11.81 | 19.49 | 3.63 |
| 2.236 (B = 2) | linearised flow | 12 | 18.55 | 7.04 | 14.15 | 2.62 |
| | solver | 12.23 | 19.12 | 7.32 | 14.47 | 2.70 |

The wings alone show what the panels miss by themselves (2 % at B = 1 and 2, 9 % at B = 0.5, where the tips act on
the whole wing). With the body the lift of the wings is within 3 % and that of the body within 4 %, except near
Mach 1: at Mach 1.118 the wings that start on the tube keep 5 % too little lift however fine the boxes.

**Limits of the bodies above Mach 1.**

- The lift a wing gives its body is put at the stations of the boxes that give it. In the flow it comes with the
  waves, up to B times the radius further back: the sum is right, the bending of the body just behind a wing is
  taken a little early.
- A tapered box sheds vorticity between its two sides, and its image takes it on a straight line where the exact
  image is curved: an error of the second order in the span of the box (for a box as wide as the radius of the tube
  whose chord loses a sixth from one side to the other, 1.4 % of the flow of the box through the tube).
- Beside an elliptic tube, boxes as large as the radius of curvature of the section where the wing meets it make
  the lift depend on the length of the interference elements (3 % for a tube half as high as wide and boxes of a
  quarter of its half-width; 0.1 % with boxes of an eighth).
- The slender elements keep the strength of the slender body theory, which the flow follows over a length of B
  times the radius: beside a body whose incidence changes over four radii at Mach 1.41, the flow at a quarter of a
  radius from its side differs by up to a tenth of the change while it changes, and by 0.3 % far behind.
- No elliptic tube was checked against an independent flow above Mach 1; the circular tube was, as above.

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
- Mach 1.
- The effect of the lifting surfaces on a body that has no interference elements or no angles for them
  with their angles; bodies together with a weighting of the forces, with a symmetry about the xy plane, or in a
  design; a pressure given on an element of a body.
- The displacement of a monitor point, the strip coefficients of a panel, and the inertia of the structure of a
  control surface in its hinge moment.
- `AeroFiniteSurfaceSpline6`, `AeroFiniteBeamSpline7`, `AeroSplineRelaxation` and `AeroUserSpline`; the radial
  method of a beam spline.
- Force vectors on the aerodynamic mesh.
- On the condensed path: applied loads, thermal loads, enforced displacements and force vectors of a trim.
- The design derivatives of a subcase with thermal loads, enforced displacements, scheduled or redundant control
  surfaces, user-defined vectors or a weighting of the forces, and of a divergence analysis.

Each is refused with a message that names the card or the subcase.
