# Preloads: buckling and modes of a loaded structure

A structure that carries a load does not have the stiffness it has at rest: a string is stiff because it is in tension,
a column in compression loses its stiffness and buckles. The solver takes this in through the differential stiffness
$K_d$ of a static subcase, the preload, in two linear analyses:

| Analysis | Equation | Selection in the eigenvalue subcase |
| --- | --- | --- |
| Buckling (SOL 105) | $(K + \lambda K_d)\,\phi = 0$ | `StaticSubcaseSelection;n`, or none for the first static subcase |
| Buckling under a constant preload | $(K + K_d^0 + \lambda K_d)\,\phi = 0$ | the same, with `StaticSubcaseSelection;m;Preload` for $K_d^0$ |
| Normal modes of a prestressed structure (SOL 103) | $(K + K_d^0)\,\phi = \omega^2 M\,\phi$ | `StaticSubcaseSelection;m`, alone or with `Preload` |

`n` and `m` are static subcases of the same model. They are solved first, with their own supports, and give the results
they ask for.

## Modes of a prestressed structure

```text
SolutionSequence;103
[case]
SinglePointConstrSelection;1
SubcaseStart;1
StaticLoadSelection;2
SubcaseStart;2
EigenMethodSelection;6
StaticSubcaseSelection;1
```

Subcase 1 gives its displacements and stresses, subcase 2 the modes under the loads of subcase 1. A subcase that another
one names has no modes, even when it inherits a method from the global section. The frequencies of a beam on two supports
under an axial force $N$ come out as

$$ f_k = \frac{k}{2L}\sqrt{\frac{EI\,(k\pi/L)^2 + N}{\rho A}}. $$

A structure compressed beyond its buckling load gives negative eigenvalues, and the warning `negative-eigenvalue` says
so.

## A constant preload and a load that grows

A pressure, a temperature or a tightening that stays while another load grows is not multiplied by the load factor:

```text
SolutionSequence;105
[case]
SinglePointConstrSelection;1
SubcaseStart;1
LabelText;the load that grows
StaticLoadSelection;3
SubcaseStart;2
LabelText;what stays
StaticLoadSelection;2
SubcaseStart;3
EigenMethodSelection;6
StaticSubcaseSelection;1;Buckling
StaticSubcaseSelection;2;Preload
```

The load factors multiply subcase 1 alone. The variant `Buckling` may be left out. Both static states are those of the
structure at rest: their displacements are superposed, as everywhere in linear buckling. The structure must be stable
under the constant preload alone; the run stops on the stiffness otherwise.

## Pressures that follow the surface

A pressure stays normal to the surface it acts on, so its force turns when the structure deforms. `ShellPressureLoad`
and `FacePressureLoad` without a direction follow the surface in $K_d$: the load stiffness $-\partial f/\partial u$ is
added to it, its symmetric part, which is the whole of it where the outline of the loaded surface is held. It is not
small: a ring of radius $R$ buckles at $3EI/R^3$ under a pressure that follows it, and at $4EI/R^3$ under forces that
keep their direction.

The run says `pressure-follows-surface` when it takes this term. `Parameter;FollowerStiffness;No` leaves it out, for
forces that keep their direction in space. A pressure along a vector (`FacePressureLoad` with a direction) never has it,
nor do the forces of `PointsPressureLoad` on grid points (`grid-pressure-keeps-direction`).

## Rotating structures

The centrifugal forces of a rotation (`RotationalForceLoad`) act twice on the stiffness. They stretch the structure, and
this tension stiffens it through the stresses, as any other load. They also grow with the distance to the axis: a mass
$m$ that moves outwards by $u$ is pulled by $m\,\omega^2 u$ more, which takes $\omega^2 M$ off the stiffness across the axis.
Both are in $K_d$, and the run says `rotation-softening`. For a mass on a rod of stiffness $k$ and length $L$, held at the
distance $a$ from the axis:

| Motion | Eigenvalue |
| --- | --- |
| Along the rod | $k/m - \omega^2$ |
| Across it, in the plane of rotation | $\omega^2 a/L$ |
| Along the axis | $\omega^2 (a + L)/L$ |

In buckling the load factor multiplies both terms, as it multiplies the centrifugal forces, so the critical speed is
$\omega\sqrt{\lambda}$. The term takes the mass matrix of the preload (`CoupledMass`, `WeightToMass`, the non-structural mass
its subcase selects). `Parameter;FollowerStiffness;No` leaves it out.

The gyroscopic (Coriolis) forces are not taken: they couple the modes of a rotating structure and make them complex. They
vanish for a motion along the axis, such as the flapping of a blade, and are small where one direction of motion is
much stiffer than the other.

## What each element brings

- Bars and beams: the axial force, both bending moments, the shear forces and the torque of the preload. A beam in
  bending buckles sideways, a shaft under torque buckles too ([elements](../src/elements/README.md#differential-stiffness)).
- Shells: their membrane forces at each integration point. Solids: their stresses there.
- Springs, bushings, gaps and fasteners have no differential stiffness.

## On every path

The full path, the condensed path and the solvers of large models (`eigenSolver`) take both preloads. On the condensed
path the units keep the modes and the static shapes of their elastic stiffness, on which the differential stiffness is
projected: a direction inside a unit that only the prestress stiffens, such as that across a string, is held there.
Keep such a part whole (`fullUnits`).

## In a design

The gradients of `EIGN`, `FREQ`, `LAMA` and of the mode shapes take all of this: the change of the preloads with the
design, of a constant one too, and that of the load stiffness with the shape and the mass. A single vibration root reads
its prestress by the order chosen for the gradients, adjoint or direct; a constant preload in buckling, a repeated root
and a mode shape solve one static problem per design variable. The second derivatives under a prestress, a constant
preload or a rotation are differences of gradients.

## Limits

- The state of the preload is linear: the displacements before buckling are small and grow with the load. A structure
  that changes shape much before it buckles (a shallow arch, an imperfect shell) needs a nonlinear analysis.
- The modes of a rotating structure have no gyroscopic forces (above).
- The grid point forces of prestressed modes are not produced.
- A trimmed state (SAERO) prestresses the buckling of a design problem, not its normal modes.
