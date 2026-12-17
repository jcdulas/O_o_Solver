# Static aeroelasticity (SOL 144)

A static aeroelastic analysis couples the structure with a steady aerodynamic model: the air loads deform the
structure, and the deformed structure changes the air loads. O_o_Solver gives three things from it:

- the **trim** of each subcase that selects one: the values of the trim variables that balance the vehicle, the
  pressures of the boxes, the loads and the structural results of the trimmed state;
- the **stability and control derivatives** of each trim variable, rigid and elastic;
- the **divergence** dynamic pressures of each subcase that asks for them.

The aerodynamic model is laid on the boxes of the `AeroLiftingPanel` panels, joined to the structure by splines:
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

A trim subcase takes:

- **applied loads**: the load set of `StaticLoadSelection`;
- **thermal loads**: the temperatures of `TemperatureSelection`. They deform the structure, which changes the
  pressures, and the stresses are those of the thermal case (the thermal strain is subtracted);
- **enforced displacements**: the enforced values of the `SinglePointConstr` cards of the subcase's constraint set
  and the `EnforcedMotionConstr` of its load set.

The design derivatives of a trim take the three, and so do both paths (see [the condensed path](#the-condensed-path)).

### The condensed path

With a [condensation](condensation.md), the units of the plan are condensed statically, and the grid points of the
splines stay on the boundaries of their units: the air loads act there, and their motions give the slopes of the
boxes. The loads beside the air are solved as a static analysis solves the loads of a subcase, those of a unit
condensed on its boundary with it, so that they may act on its interior points:

- the applied loads, the thermal loads and the enforced displacements of a subcase are its own load case;
- each load set of an `AeroForceVector` on the structure is a load case of its own, solved once for each constraint
  set; the trimmed state adds its displacements at the trimmed value of its variable.

The results are those of the full path to round-off. Two uses of the force vectors stay on the full path, refused on
the condensed path naming the subcase: in a subcase whose design derivatives are asked for (`trim-applied-loads`), and
beside the enforced displacements of an `EnforcedMotionConstr` in the subcase's load set (`trim-enforced`; those of
the `SinglePointConstr` cards are taken). The [automatic units](condensation.md) of a model with an aerodynamic model
are cut on the model as a trim reads it.

### Control surfaces

A control surface turns its boxes about the y axis of its hinge system. A surface with a **second component**
(`frameId2`, `boxListId2`) turns the boxes of its second list about the y axis of the second system by the same
angle: the two halves of an elevator on one hinge line, or two ailerons whose hinge systems are turned opposite ways
so that one variable deflects them opposite ways. A box may be in one list only. The hinge moment of the surface is
the sum of the moments of its components, each about its own hinge line, and each component has its hinge moment
monitor points, named after the surface: one of its boxes, and one of the grid points of its
`AeroControlSurfaceNodes` list when it has one (see [monitor points](#monitor-points)); `surfaceComponent`, 1 or 2,
tells the components apart.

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

- the position limits of the control surfaces (`deflectionLowerLimit`, `deflectionUpperLimit`, or the
  `TableDynamic` of `lowerLimitTableId` and `upperLimitTableId` in their place: the limit at the dynamic pressure of
  the subcase, linear between two points of the table and along its first or last two points beyond them; another
  form of table is refused, naming the surface), and
- their hinge moment limits (`hingeMomentLowerLimit`, `hingeMomentUpperLimit`).

The free variables that are not control surfaces (an angle of attack, an acceleration) cost nothing and are found
from the equations; there may be at most as many of them as equations. A trim that no deflection within the limits
balances is refused. The result says that the trim was redundant (`isRedundant`) and what sits on a limit
(`limitsReached`), and an information diagnostic (`trim-redundant`) repeats it.

The least-deflection objective is a convention of this solver. Fix the surfaces, link them (`AeroTrimLink`) or
schedule them to impose another choice.

A model may ask for another rule with `Parameter;TrimRedundantRule;RollMoment` (`LeastDeflection` is the default):
every free control surface deflects in proportion to $\delta_{\max}^2\,C_l$, $\delta_{\max}$ its largest allowed
deflection (as above) and $C_l$ the roll moment coefficient (CMX) of a unit deflection of the restrained elastic
configuration, the one factor of proportion found from the equation:

$$\delta_i = t\,\delta_{\max,i}^2\,C_{l,i}, \qquad \sum_j A_{j}\,u_j(t) + b = 0 .$$

This is the choice another solver was measured to make, on trims with one equation left to the control surfaces
(see [comparing with another solver](comparing-solvers.md)): the deflections it gives are those of this rule to six
digits, with equal and with different limits and with two and four free surfaces, while the least-deflection rule
gives them in the ratio of the lift coefficients over the weights instead. With this rule

- the free variables that are not control surfaces must be one fewer than the supported degrees of freedom, so that
  one equation is left to the surfaces; a trim where they take every equation, or leave more than one, is refused
  (the other solver refuses the first too);
- the limits are held, one at a time, the one the deflections pass the most first (by the fraction of the width of
  its range): a surface beyond a position limit is fixed at it and the others move again along their directions; a
  hinge moment beyond its limit is held at it by one more equation, the surfaces moving along one more direction with
  a factor of its own, $W^{-1} h$, $h$ the rates of that hinge moment and $W$ the weights $1/\delta_{\max}^2$ (of the
  deflections of smallest weighted size, the direction that changes that hinge moment). Each limit held takes one
  degree of freedom from the surfaces; when none is left, the trim is refused (no trim within the limits). What is
  held is in `limitsReached`, in the order it was held. With two free surfaces, where one limit held leaves a square
  system, the other solver was measured to give the same deflections, for a position and for a hinge moment limit;
  with more surfaces the direction $W^{-1} h$ is this solver's;
- a half model whose symmetry cancels the roll moment (`SYMXZ = +1`) has no direction, and the trim is refused as
  singular.

### Trim variables with user-defined aerodynamics

A controller (`AeroController`), or any trim variable, can be given aerodynamic effects the lattice does not compute:

| Card | What it adds to the variable |
| --- | --- |
| `AeroDownwash` | A downwash on the boxes, in radians (a positive one is a positive incidence) |
| `AeroPressureVector` | Pressure coefficients on the boxes, added to those the lattice computes |
| `AeroForceVector` on the structure | A load set, absolute or per unit dynamic pressure |
| `AeroForceVector` on the aerodynamic mesh | A force and a moment at the center of each box, per unit dynamic pressure |

Each card is a vector for one state of the variables, its `AeroControlVector`. This solver reads it linearly: the
control vector must name **one** trim variable with a magnitude that is not zero, and the effect of a unit of the
variable is the vector divided by that magnitude. A card applies to the trims at its Mach number, on a model of its
two symmetries. A control vector with several variables is refused, naming the card. The matrices are those of the
direct matrix input: a `DirectMatrix` with one row per box, in the order of the boxes, or a `DirectMatrixAeroJ` by box
ID.

A force vector on the aerodynamic mesh gives loads at the centers of the boxes, two a box, as the
[weighting matrix](#a-weighting-of-the-theoretical-forces) orders them: a `DirectMatrix` of one column and two rows a
box (then two a slender element of a body), or a `DirectMatrixAeroK` by box ID. This solver reads its components as
follows (a convention of this solver, to confirm against a reference model):

- the component 3 is the force along the normal of the box, the component 5 the moment about its span, positive when
  it lifts the leading edge (the right-hand moment about the axis normal × flow). An element of a body that moves
  along y takes the components 2 (its side force) and 6 (its moment about z);
- the loads are **per unit dynamic pressure**: the trim multiplies them by its dynamic pressure, whatever the
  `PerDynamicPressure` field of the card says (that field is read for a load set on the structure only);
- they are not weighted: like the pressures of an `AeroPressureVector` kept beside a weighting matrix, they load the
  structure through the splines as they are given;
- they enter the rigid and elastic derivatives, the hinge moments, the box forces and moments, the monitor points and
  the chord strips, but not the pressures of the result, which stay those of the lattice and of the pressure vectors;
- a point or a component that the k set does not have is refused, naming it and the matrix.

A free or linked variable that neither the lattice nor a user vector gives an effect to is refused
(`trim-user-variable`).

### A weighting of the theoretical forces

The matrix `AeroWeightingMatrix` of the direct matrix input (`AeroWeightingFactor` is its other name) corrects the
forces the lattice computes with measured or better-computed ones. It acts on the loads of the boxes at their centers,
two a box: the normal force, then the moment that works in the slope of the box. A `DirectMatrix` has two rows and
two columns a box, in the order of the boxes; a `DirectMatrixAeroK` names them by box ID with the component 3 (the
force) or 5 (the moment).

With slender bodies, the weighting covers their elements too: the boxes of the lifting surfaces, then the slender
elements of the bodies, two rows each, in the order of the results (by body, its elements along z, then along y). The
interference elements, which carry no load, have no rows. By ID, an element that moves along z takes the components 3
and 5, one that moves along y 2 (its side force) and 6 (its moment). The weighting acts on the forces of the
body as they come out of the slender body theory and of the images of the boxes: the force a box carries over to a
body is weighted as a force of the body, not as one of the box.

The weighted loads are what loads the structure, so the weighting enters the trim, the elastic derivatives and the
divergence; they are also what the rigid derivatives, the hinge moments, the monitor points and the box forces and
moments of the results sum. The pressure coefficients are not changed. A uniform weighting of 1.2, for instance,
gives the trim of a dynamic pressure 1.2 times higher. The identity is read as no weighting.

Pressures given beside the lattice's (`AeroPressureMatrix`, an `AeroPressureVector`) are not theoretical, and a
weighting leaves them as they are: their forces q·Δcp·A act at the quarter chords of their boxes (at their centers
above Mach 1), unweighted, on the structure and in every sum of the results. The pressure coefficients of the results
are the sum of the two. The slender bodies leave them alone in the same way: a pressure given on a box of a wing gives
the body no carried-over lift.

A pressure coefficient may be given on a slender element of a body: it pushes the element along its motion over the
area the element shows that way, its length times the width 2a of its section when it moves along z, times its height
2·AR·a along y (a the mean of the half-widths at its ends): a force q·Δcp·S at the middle of the element, on its
axis. By ID (`DirectMatrixAeroJ`), an element that moves along z takes the component 3, one that moves along y the
component 2. The "pressure" of the element in the results stays its normalwash; the force given joins its box force.
A pressure on an interference element is refused: it carries no load. This area is the convention of this solver,
to be confirmed.

## Interference groups

Each panel and each body names its interference group. Lifting surfaces and bodies of different groups do not act
on each other: each group is solved as if the others were not there. Give one group to everything that flies
together; a blank group is the group 0.

## Slender bodies

An `AeroBody` is a body along the flow (a fuselage, a tank, a nacelle), cut into slender elements, with the
half-width of its section at each cut (`AeroBodyProp`: one value at each end of the elements, so one more than the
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
  tube, a cylinder about its axis cut into interference elements (their number or their list on the `AeroBody`;
  their half-width is the width of the `AeroBodyProp` or the mean of the two values of its list of interference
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
    interference element answers the mean of it, read at the angles of the `AeroBodyProp` around its mid section
    (the point of the angle θ is at a·cos θ along y and b·sin θ along z from the axis), by the doublets of its
    section, whose strength is solved with the pressures of the boxes. They act on the boxes, and give the body a
    moment and no force: an element of length Δx and strength μ takes the moment −2·q·μ·Δx on its slope (nose up for
    a positive strength). Above Mach 1 the body takes its loads by the pressure on its tube instead
    ([Slender bodies above Mach 1](#slender-bodies-above-mach-1)).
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

In a half model (`AeroStaticParams` symmetric or antisymmetric about the xz plane, or about the xy plane), a body on
the plane is whole in the model: it acts on the boxes with its whole strength, takes the images of the boxes and of
their mirrors, and half of its loads are those of the model, as half of the structure is. A body beside the plane has
its mirror like any box: the boxes take their images in it as in the body, and the body carries the loads of the
images it holds, so that the half model gives the loads of the whole one. A quarter model (both planes) does the same
with the three mirrors, and a body on both planes takes a quarter of its loads. Below and above Mach 1, a half or a
quarter model gives the loads of the whole model to the rounding (1e-9 of the largest in the checks).

About the xy plane, the symmetric model (1) is the image flow of a ground plane: the mirror goes down when the model
goes up. The antisymmetric one (−1) moves its mirror with it, the flow about a body and its copy above or below it
flying together. A body on the xy plane is cut by the plane; it lifts in the antisymmetric model and carries no side
force there.

**Limits.** The interference needs interference elements with their angles (at least three an element); a body
without them keeps its own forces and its effect on the lifting surfaces, and the warning
`body-interference-not-computed` names it. The doublets of an elliptic section are on lines along the segment between
its foci (one line on the axis for a circle). The slender elements of a body do not enter the mean flow of its own
tube. The images in an ellipse cost more than those in a circle (some thirty lines a box in place of one horseshoe),
and a section flatter than about a third of its width, or taller than three times, loses precision for the boxes
whose images fall near its foci.

## Supersonic flow

Above Mach 1 each box of an `AeroLiftingPanel` panel is a panel of constant pressure in the linearised supersonic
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
  1 itself has no linearised flow and is refused. Above Mach 1 the loads of a slender body with an interference tube
  depend on the Mach number: such a model is built once for each Mach number above 1, its flexibility in the space of
  the boxes with it.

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
  body takes the same force 2π·q·α·(a2² − a1²), and far behind a wing its body carries the same share of its lift
  as below Mach 1, that of its images (a²/(y1·y2) of the lift of a box beside a circular tube).
- **What changes.** A body acts on a box only behind its Mach cones: a box ahead of the cone of the nose of a body
  does not feel it, and an interference element ahead of the cones of the lifting surfaces carries nothing. The
  image of a box in a tube is a panel of constant pressure between the images of its two sides, at the stations of
  the box; the doublets of the slender elements act by their supersonic flow, with a strength that varies smoothly
  along the body. Far behind a change the flow is the plane flow of the subsonic method: a small wing far behind the
  nose of a long cylinder sees the incidence raised by α·a²/y² at any Mach number.
- **The interference elements.** Each one answers the flow that the boxes, their images and the other bodies send
  through its tube by a sheet of sources on the wall of the tube, of the shape of the plane flow about the section;
  its strength is still the doublet strength of that plane flow, and its equation still the mean flow through the
  tube at its mid section. The sheet acts on the wall where it stands at once, and elsewhere as the waves cross the
  section: it follows a flow that changes along the tube, where doublets on the axis, which reach the wall a length
  B·a behind their station, answered it as if it were plane.
- **Where the lift comes on a body.** The lift the lifting surfaces give a body is the linearised pressure on its
  tube, summed along it from the potential of the boxes, of their images, of the sheets and of the other bodies at
  the points of the mid section of each interference element. It comes with the waves, behind the Mach cones of the
  boxes, overshoots and settles far behind to the lift of the images; each slender element takes what comes along
  it, with its moment about its middle. A body that goes on behind its tube takes, at the end of the tube, what the
  plane flow far behind still gives; a body that ends with its tube does not take what has not reached it. (Below
  Mach 1 the lift a box gives its body is put at the station of the box.)
- **Swept and tapered boxes.** The image of a box follows its sweep, and a tapered box is imaged strip by strip
  along its span, with the vorticity it sheds between its two sides: nothing to do in the model.
- **How to model.** Start the interference tube ahead of the lifting surfaces by B times its half-width or more,
  and carry it along the body behind them: the lift keeps coming for several chords behind the wings. Cut it into
  elements of a quarter to a half of its half-width beside the surfaces, no longer than B·a/2 as far as the lift of
  the body is wanted, growing gently behind (see the limits), and cut the slender elements as finely there. 24 angles
  around the tube are enough. Beside an elliptic tube expect a longer
  run: the image of a box in an ellipse is some sixty lines of doublets a side.

The method was checked against the linearised supersonic flow itself, computed apart from the solver by marching
the equation of the flow along the stream about a cylinder with two wings. Two rectangular wings of chord 2a and
span 2a on a cylinder of half-width a, all at the same incidence, with 24 by 24 boxes a wing and interference
elements a/4 long read at 24 angles; lift over the dynamic pressure and the incidence, for a = 1.

Circular section:

| Mach | | Wings alone | Wings from the tube: wings | body | Wings from 1.5a: wings | body |
| --- | --- | --- | --- | --- | --- | --- |
| 1.118 (B = 0.5) | linearised flow | 12.69 | 34.40 | 13.24 | 15.64 | 2.90 |
| | solver | 13.81 | 34.15 | 13.25 | 16.44 | 3.08 |
| 1.414 (B = 1) | linearised flow | 16 | 30.48 | 11.70 | 18.97 | 3.50 |
| | solver | 16.31 | 30.94 | 11.77 | 19.42 | 3.61 |
| 2.236 (B = 2) | linearised flow | 12 | 18.55 | 7.04 | 14.15 | 2.62 |
| | solver | 12.23 | 19.08 | 7.33 | 14.47 | 2.70 |

The wings alone show what the panels miss by themselves (2 % at B = 1 and 2, 9 % at B = 0.5, where the tips act on
the whole wing). With the body, the lift of the wings is within 2.9 % and that of the body within 4.1 %, but for the
wings from 1.5a near Mach 1 (5.1 % and 6.2 % too much, where the panels alone give the wings 9 % too much).

Elliptic section of half-width a and half-height b, the wings from the side of the section or from 1.5a:

| b / a | Mach | | Wings from the tube: wings | body | Wings from 1.5a: wings | body |
| --- | --- | --- | --- | --- | --- | --- |
| 0.5 | 1.414 | linearised flow | 29.11 | 12.69 | 18.47 | 2.93 |
| | | solver | 28.89 | 12.36 | 18.91 | 3.03 |
| 0.8 | 1.414 | linearised flow | 30.13 | 12.17 | | |
| | | solver | 30.37 | 12.13 | | |
| 1.25 | 1.414 | linearised flow | 30.69 | 11.02 | | |
| | | solver | 31.47 | 11.29 | | |
| 2 | 1.414 | linearised flow | 30.20 | 8.94 | 19.06 | 3.63 |
| | | solver | 30.98 | 9.20 | 19.61 | 3.76 |
| 0.5 | 1.118 | linearised flow | 34.23 | 15.66 | | |
| | | solver | 34.96 | 15.90 | | |
| 0.5 | 2.236 | linearised flow | 18.49 | 8.09 | | |
| | | solver | 18.93 | 8.35 | | |
| 2 | 1.118 | linearised flow | 37.12 | 10.89 | | |
| | | solver | 36.54 | 10.74 | | |
| 2 | 2.236 | linearised flow | 17.84 | 5.16 | | |
| | | solver | 18.14 | 5.28 | | |

Tapered wings (chord 2a at the root and a at the tip, whose leading edge is a behind that of the root), Mach 1.414:

| b / a | | Wings from the tube: wings | body | Wings from 1.5a: wings | body |
| --- | --- | --- | --- | --- | --- |
| 1 | linearised flow | 27.05 | 10.07 | 17.67 | 3.18 |
| | solver | 27.64 | 10.32 | 18.03 | 3.28 |
| 0.5 | linearised flow | 26.30 | 11.05 | 17.19 | 2.65 |
| | solver | 26.31 | 11.00 | 17.59 | 2.75 |
| 2 | linearised flow | 26.45 | 7.65 | | |
| | solver | 26.92 | 7.84 | | |

Every section is as accurate as the circle: the lift of the wings within 2.9 % and that of the body within 3.8 %.
(With doublets on the axis in place of the sheets, a section half as high as wide with wings from its side kept 4.5 %
too little lift on the wings and 7 % on the body at Mach 1.414.)

Where the lift comes on the body: for the rectangular wings from the circular tube at Mach 1.414, the lift of the
body up to the station x behind the leading edge of the wings (16 by 16 boxes, interference elements a/2 long,
slender elements a/4 long; the solver's line is the forces of the slender elements up to x):

| x / a | 0.25 | 0.75 | 1.25 | 1.75 | 2.25 | 2.75 | 3.25 | 3.75 | 4.25 | 5.25 | 6.25 | 7.75 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| linearised flow | 0.03 | 0.66 | 2.28 | 4.80 | 7.93 | 10.75 | 12.73 | 13.88 | 14.34 | 14.10 | 13.36 | 12.45 |
| solver | 0.04 | 0.67 | 2.56 | 5.22 | 8.18 | 10.88 | 12.86 | 13.89 | 14.33 | 14.14 | 13.43 | 12.53 |

within 3 % of the most the body carries all along; the centre of the lift up to 40a behind is 0.98a behind the
leading edge, for 0.96a. With the lift of a box put at its station (the method below Mach 1), the solver's line was
1.37, 2.20, 0.54 and 2.98 up to x = 1.75a: off by up to a fifth.

**Limits of the bodies above Mach 1.**

- **Long interference elements.** The densities of the sheets ring behind a change of the flow, with a period of
  about B·2a (the waves cross the inside of the section); their flow outside does not. An element longer than about
  B·a/2 holds one value of that ringing, and the lift read on it is off: for a tube whose crossflow comes on at once at
  Mach 2.24, by 15 % on an element ten times longer than the one before it, and by up to 6 % on elements that grow by
  half from one to the next. Keep the elements shorter than B·a/2 where the lift of the body is wanted, and let them
  grow gently behind.
- **Near Mach 1** the wings away from the tube take 5 % too much lift, as the panels alone do.
- **The slender elements** keep the strength of the slender body theory, which the flow follows over a length of B
  times the radius: beside a body whose incidence changes over four radii at Mach 1.41, the flow at a quarter of a
  radius from its side differs by up to a tenth of the change while it changes, and by 0.3 % far behind.
- **Run time.** The cases above took 2.4 to 3.7 s beside the circular tube and 24 to 86 s beside an elliptic one
  (the image of a box in an ellipse is some sixty lines of doublets a side, twice for a box that is swept or
  tapered).

## Splines

The splines carry the motion of the structure to the boxes and the loads of the boxes back to the structure.

| Card | Interpolation |
| --- | --- |
| `AeroSurfaceSpline`, `AeroSurfaceSplineBoxList` | The infinite plate spline (methods `InfinitePlateSpline`, `ThinPlateSpline`) |
| `AeroSurfaceSpline`, `AeroSurfaceSplineBoxList`, method `FiniteSurfaceSpline` | The finite plate spline: a plate of `elemCountX` by `elemCountY` elements laid over the points |
| `AeroSurfaceSplineBoxList`, method `RigidSurfaceSpline` | The radial interpolation: a function of Wendland that vanishes beyond the core radius of the card (`WendlandFunction0`, `WendlandFunction2`) |
| `AeroBeamSpline`, `AeroBeamSplineBoxList` | The beam spline |
| `AeroBeamSplineBoxList`, method `RigidSurfaceSpline` | The radial interpolation along the beam, with the function and the core radius of the card |
| `AeroSplineEquation` | One component of one box as a combination of components of grid points |
| `AeroRigidSpline` | The boxes of a list as the rigid body that six components of grid points hold |

An `AeroSplineEquation` gives the plunge of its box (component 3) or its rotation about its span (component 5); a
box may have one equation for each, and the components of the grid points are those of their displacement systems.
The six components of an `AeroRigidSpline` must fix the three translations and the three rotations of a body.

The radial interpolation keeps, as the plate spline does, a polynomial part that carries the rigid motions to every
box, whatever the core radius: a structural point then adds its own motion to the boxes within the radius only.
This is a choice of this solver.

The radial interpolation of a beam spline moves the boxes as the beam spline does, by a deflection and a twist along
the axis of the spline, but interpolates them with the function of the card of the distance along the axis in place
of the bending and the torsion of a beam: the deflection with a straight line beside the functions of the points,
the twist with a constant. The slopes of the points (`rotationFlexibilityX` not negative) are interpolated beside the
deflections with `WendlandFunction2` only; `WendlandFunction0` has a kink at each point, and with it the slopes come
from the deflections. The flexibilities of the card attach the points as for the beam spline; the ratio of bending to
torsion (`bendingTorsionRatio`) has no part in it. Like the others, it carries the rigid motions exactly. These are
choices of this solver.

The finite plate spline is a rectangular plate cut into elements, which passes through the structural points (or is
tied to them by springs of the flexibility of the card) and is free elsewhere: of the deflections its mesh can take,
the one of least bending energy. The plate covers the rectangle of the points and of the boxes, a twentieth wider on
each side, and its elements are bicubic. That extent, and a bending energy without the Poisson coupling (the one the
infinite plate minimises), are choices of this solver. Like the others, it carries a rigid motion exactly.

## Divergence

A structure held at its supports diverges at the dynamic pressure where the air loads of a deformation hold that
deformation with no other load. For each Mach number of its `AeroDivergence` card, a subcase gives the lowest of
these pressures, as many as the card asks for (`rootCount`). When the subcase also selects a `ComplexEigenMethod`
(`ComplexEigenMethodSelection`, data contract 79) whose number of roots wanted is larger (ND0, or with search regions
the sum of their NDj, where the block Lanczos method gives it), the analysis gives that many roots of the eigenvalue
problem (`roots`), those of smallest modulus whatever their kind; the method of the card is given back by its neutral
name (`methodName`, `HessenbergMethod`), the roots are found the same way whatever it is.

The roots are the reciprocals of the eigenvalues of the matrix that turns the pressures of the boxes into the
pressures their deformation of the structure induces at a unit dynamic pressure. That matrix is not symmetric: its
eigenvalues are real or in conjugate pairs. Only the positive real ones are divergences, the lowest pressures the
largest of them; a complex root, or a negative one, is no static equilibrium, and is given among the `roots` only.
The eigenvalues below a millionth of the largest are taken as zero.

| Result | Meaning |
| --- | --- |
| `machs[].dynamicPressures` | The divergence dynamic pressures at that Mach number, increasing; empty: none |
| `machs[].roots` | The roots of smallest modulus at that Mach number as complex dynamic pressures, increasing modulus (a conjugate pair with its root of negative imaginary part first): `extractedCount` of them at most |
| `machs[].isComplete` | False when the search stopped before every root was settled |
| `rootCount` | The roots the card asks for |
| `extractedCount`, `methodId`, `methodName` | The roots found (those the method asks for when more), the method and its word |

A Mach number without a divergence gives an information (`divergence-none`), fewer roots than asked for another
(`divergence-fewer-roots`). The divergence reads neither the loads nor the trim variables of the subcase.

As an example, a rigid wing of chord 1 and span 2 (16 boxes) that pivots at mid-chord on a pitch spring of 1000
diverges at a dynamic pressure of 605.7 at Mach 0, 590.9 at Mach 0.3 and 541.1 at Mach 0.6: the spring divided by
the pitching moment of a unit angle of attack about the pivot, which grows with the Mach number.

In a design, the `Divergence` response of a `DesignRespStructural` reads these pressures: `attributeA` the root (1 the lowest,
blank 1), `attributeB` the Mach number of the card (blank: each of them, an item each), in the subcases that have a
divergence analysis, with a trim or alone. A root is an eigenvalue μ = 1/q_D of E·p = μ·D·p, so that along a
property or material variable

  dq_D = q_D²·vᵀ·∂K·u / (zᵀ·D·p),  u = K⁻¹·T·p,  v = K⁻¹·Sᵀ·z,

p and z its right and left vectors (found by inverse iteration), u and v the deformations they give the structure:
two solves for each root, none per variable. A repeated root has no derivative of its own and is refused, as is a
shape variable that moves grid points of the splines (the rates of the splines are not taken for it); a shape that
moves only other grid points changes the stiffness alone and is taken.

## Monitor points

A model can ask for the loads of a part of the vehicle at a point:

- a `MonitorIntegratedLoad` sums the loads of a component, an `AeroComponent` or an `AeroComponentUnion`: the boxes
  of `AeroBoxList` cards, every box of aerodynamic panels, or the grid points of `IdList` cards;
- a `MonitorNodeForceSum` sums, at the grid points of a set, the forces of the elements of another set and the
  nodal loads its last field does not exclude: with the letter `S`, for instance, the load a section carries without
  the forces of its supports.

Each trim subcase gives their six loads, per contribution, beside the points the trim adds itself: the whole vehicle
on the boxes and on the structure, and the hinge moment of each control surface. A point whose component, list or set
does not exist is left out with a warning (`monitor-unresolved`). The contributions split the trimmed loads by
superposition, the structure held at its supports:

- the rigid air: the pressures of the rigid vehicle at the trimmed variables;
- the elastic restrained air: the pressures of the variables on the elastic vehicle, the deformation the inertia of
  their accelerations gives it included;
- the inertia: the mass times the acceleration (with the sign of a load the air balances);
- the rigid applied: the applied loads alone (none on the boxes);
- the restrained applied: the applied loads with the air the deformation of the fixed loads brings (u_0 of the loads,
  temperatures and enforced displacements of the subcase, whose pressures Δcp_P are those of [the trim](#loads-beside-the-air-and-the-inertia));
  on the boxes, that air alone.

The trimmed state is then the elastic restrained air, less the inertia, plus the restrained applied. A structural
point leaves out the loads the held degrees of freedom take (the s set of SPC and AutoSingularityConstr, the supports
not among them): a load on a held DOF goes straight into the reaction of its constraint and loads no part of the
structure, and so does the part of the load of a dependent DOF its relation carries to a held one (a rigid element
hung on a held point). The structural coefficients of the derivatives (splined, elastic restrained and unrestrained)
leave them out the same way: a wing clamped at grid points of the spline loses, on the structure, the air the spline
puts on them. The inertia is zero there already.

A `MonitorNodeForceSum` gives its loads in the trimmed state (`monitor3Loads`) and per contribution as well, each one
the loads of its grid points under that part of the loads alone (one solve each on the structure held at its
supports: the rigid air, the elastic restrained air, the inertia as a load, the applied loads); its restrained applied
is the rest of the trimmed state, so that the three add up exactly. Across a cut whose last field is blank, each part
gives minus the resultant of what it puts beyond the cut. The condensed path solves no load inside its units apart:
it gives the trimmed state only, with an information (`trim-free-body-contributions`).

A `MonitorDisplacement` gives, in each trim subcase, the displacement of a point that follows a component: the rigid
motion that fits best, in the least-squares sense, the displacements its components (`COMP`, 123 when blank) sample
at the grid points of its `IdList` cards, or at the boxes of its aerodynamic component. The rotations are weighted
by the square of the mean distance of the points to the monitor point, so that the fit does not depend on the unit of
length. A box gives two samples of the elastic trimmed state, read through the splines: digit 3 its plunge along its
normal at its centre, digit 5 its rotation about its spanwise axis (minus its slope); its other digits are ignored.
The result is given in the frame `CD` (the basic frame when blank), for the digits of `AXES`; a component the samples
do not fix (three grid points in a line say nothing of the rotation about that line) is NaN, with a warning
(`monitor-displacement-undetermined`) that names it. On the condensed path, the units that hold the grid points of a
`MonitorDisplacement` are recovered.

A `MonitorChordNormalCoeffs` gives, on the boxes of the panels it names (all of them with `All`), the normal force and
pitching moment coefficients of each chordwise strip, rigid and elastic restrained:

  Cn = ΣF / (q·S),  Cm = Σ(F·(x_m − x_c) + M) / (q·S·c),

F and M the normal force and moment of a box at its centre x_c (with the weighting of the forces and the given
pressures, as the box forces give them), q the dynamic pressure, S and c the area and chord of the strip, x_m the
point at the fraction `MREF` (0.25 when blank) of the chord behind the middle of its leading edge along the flow; Cm is
positive nose up. A strip is a run of boxes, in the order of the panel, whose each leading edge is the trailing edge of
the one before; the runs of two panels join when the trailing edge of one is the leading edge of the other (a flap
behind a wing). The definition of these coefficients has no public reference: the one above is to be confirmed.

An `AeroControlSurfaceNodes` names the grid points of the structure of a control surface (`LIST1`, `LIST2` for a
second hinge line). Each list has a hinge moment monitor point of its own, named after the surface, its component the
list: the loads of these grid points about the hinge line, as a structural `MonitorIntegratedLoad` there would give
them (the air through the splines, the inertia, the applied loads); the point of the boxes has no inertia. The hinge
moment of the surface (`hingeMoments`, and what its limits hold) is that of the air on its boxes less that of the
inertia of these grid points, the mass times the acceleration (as the balance of the monitor points): what turns the
surface about its hinge line in the accelerated vehicle. Its hinge moment coefficients (`hingeMomentDerivatives`) have
two inertial columns beside the three of the air: restrained, the inertia of the accelerations a variable gives the
supports (an acceleration variable alone), over q; unrestrained, that of the acceleration its loads give the free
body. A surface whose list is missing is left out with a warning (`monitor-unresolved`).

In a design, the derivative of such a hinge moment is that of its two parts. With H = H_air − L(M·D_r·ü_r), L the
hinge moment of a load on the grid points of the list, M the mass, D_r the support modes and ü_r the support
accelerations, a design variable v gives dH/dv = dH_air/dv − L(∂M/∂v·D_r·ü_r) − Σ_k L(M·D_r·e_k)·dü_k/dv: the change of
the mass at the trimmed accelerations, and the change of the accelerations the trim derivative gives (zero for an
acceleration the trim case fixes). Along the dynamic pressure q only the air's part is a product of q: its derivative
adds H_air/q, and the inertia changes through dü_r/dq alone. The Hessian-vector products of a design that weights
such a hinge moment difference the native gradients (`usesTrimTangents` false): the second derivatives of the
inertial part are not taken.

## Results of a trim subcase

| JavaScript | Python | Meaning |
| --- | --- | --- |
| `variables` | `variables` | The value of every trim variable, with its state in JavaScript |
| `derivatives`, `reference` | | The coefficients CX to CMZ of each variable: rigid, elastic restrained and unrestrained, inertial |
| `hingeMomentDerivatives`, `hingeMoments` | | The hinge moment coefficients (five per variable: rigid, elastic restrained and unrestrained, inertial restrained and unrestrained) and the trimmed hinge moments |
| `pressures`, `boxForces`, `boxMoments` | `pressures`, `box_forces`, `box_moments` | The trimmed pressure coefficient, normal force and moment of each box |
| `supportAccelerations` | | The accelerations of the supported degrees of freedom |
| `isRedundant`, `limitsReached` | `is_redundant`, `limits_reached` | A redundant trim and the limits it sits on |
| `positionLimits` | `position_limits` | The position limits of each control surface at the dynamic pressure of the subcase, lower and upper |
| `monitorLoads`, `monitor3Loads` | `monitor_loads`, `monitor3_loads` | The loads of the monitor points, per contribution (a `MonitorNodeForceSum`: `loads` in the trimmed state, `contributions` per contribution where given) |
| `monitorDisplacements` | `monitor_displacements` | The six displacements of each `MonitorDisplacement` |
| `chordCoefficients` | `chord_coefficients` | Cn and Cm of each strip of each `MonitorChordNormalCoeffs`, rigid and elastic restrained |

The strips of a `MonitorChordNormalCoeffs` (their boxes, leading edge, chord and area) are given once for the run, in
`chordStrips` (`chord_strips` in Python), beside `monitorDisplacements`, which gives the definition of each point.

The structural tables (displacements, constraint forces, element results) are those of the trimmed state, in the
tables of the run as for a static analysis. `TrimLoadOutput` (with `= ALL` or a SET of grid points) adds a nodal table
of kind `trimLoads`: the loads of the trimmed state on the grid points, the aerodynamic loads of the elastic restrained
state plus the applied loads less the inertial loads, P = P_aero + P_applied − M·D_r·ü_r (the vector the structure is
solved for, the one `appliedLoads` gives in a trim). Another analysis reports the request as not produced.

## Diagnostics

| Code | Severity | Meaning |
| --- | --- | --- |
| `trim-missing` | error | A subcase with neither a trim nor a divergence analysis |
| `trim-applied-loads`, `trim-enforced` | error | Element deformations in a trim, or force vectors the condensed path leaves to the full path |
| `trim-user-variable` | error | A free variable without an aerodynamic effect |
| `user-vector-control` | error | A control vector that is missing, or that does not give one variable a magnitude |
| `schedule-set-missing`, `schedule-list` | error | A schedule that is missing or whose lists do not agree |
| `divergence-set-missing`, `divergence-mach`, `trim-mach` | error | A divergence card that is missing, or a Mach number of 1 or below 0 |
| `divergence-method-missing` | error | A method of complex eigenvalues a divergence subcase selects that the model does not have |
| `trim-schedule-extrapolated`, `trim-schedule-unused` | warning | A schedule read beyond its table, or not applied |
| `monitor-unresolved` | warning | A monitor point left out: its component, list or set does not exist |
| `body-interference-not-computed` | warning | The effect of the lifting surfaces on the bodies named is missing |
| `monitor-displacement-undetermined` | warning | Components of a `MonitorDisplacement` its samples do not fix (NaN) |
| `divergence-search-stopped` | warning | Roots may be missing: ask for fewer |
| `trim-redundant` | information | The rule of a redundant trim taken, and what sits on a limit |
| `divergence-none`, `divergence-fewer-roots` | information | No divergence, or fewer roots than asked for |

## What is not supported

- Panels other than `AeroLiftingPanel` and `AeroBody` (Mach boxes, strips, piston theory).
- Mach 1.
- The effect of the lifting surfaces on a body that has no interference elements or no angles for them; a direct
  matrix by the IDs of the interference elements (`DirectMatrixAeroJInterference`).
- `AeroFiniteSurfaceSpline`, `AeroFiniteBeamSpline`, `AeroSplineRelaxation` and `AeroUserSpline`.
- On the condensed path: the force vectors of a trim whose design derivatives are asked for, or beside the
  `EnforcedMotionConstr` of its load set.
- In a design: the derivatives of a redundant trim; along a shape, those of a free trim, of a trim with applied or
  thermal loads or force vectors, and of a divergence pressure; a repeated divergence root.

Each is refused with a message that names the card or the subcase.
