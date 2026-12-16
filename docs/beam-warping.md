# Warping of open sections

A thin-walled open section (an I, a channel, an angle) that twists also warps: its flanges move along the axis in
opposite directions. Where a support or a thick end plate prevents that movement, the flanges bend, and the beam is much
stiffer in torsion than its constant `J` says. This page says how a `Beam2` takes the warping, when to use it, and
what the solver computes.

## When it matters

With `L` the length between restraints and `CW` the warping constant of the section, the number to look at is

$$\alpha = L\sqrt{\frac{G\,J}{E\,C_W}}.$$

Below about 10, an open section whose ends cannot warp twists noticeably less than `J` alone gives. A closed section (a
tube, a box) has a large `J` and a small `CW`: its warping can be left out. The two examples below are an I section of
two flanges 100 × 10 and a web 190 × 6, 3 m long (α = 4.3):

| Case | Without the warping | With it |
| --- | --- | --- |
| twist of a cantilever under an end torque, one end restrained | 1 | 0.768 |
| the same, its two ends restrained | 1 | 0.547 |
| moment of lateral buckling, ends free to warp | 1 | 1.238 |

## Asking for it

Three things are needed:

1. the warping coefficients of the `BeamProp`, at end A and at end B (linear between them);
2. one scalar point per end of beam, whose displacement is the rate of twist dθ/dx of that end;
3. the two scalar points on the `Beam2` (`warpingPointA`, `warpingPointB`).

```text
ScalarPoint;1001
ScalarPoint;1002
ScalarPoint;1003
Beam2;1;1;1;2;0.;;0.;1.;;;;;;;;;;1001;1002
Beam2;2;1;2;3;0.;;0.;1.;;;;;;;;;;1002;1003
SinglePointConstrList;1;0;1001
```

What is done with a scalar point says what the end does:

| The end | The scalar point |
| --- | --- |
| cannot warp (a thick end plate, a wall) | constrained, as point 1001 above |
| goes on into the next beam on the same axis | shared by the two beams, as point 1002 |
| warps freely (a cut end, a web cleat) | left free, as point 1003 |

Between two beams that are not on the same axis, sharing a point is a choice of the analyst: the rate of twist of one
is not that of the other.

A beam without warping points keeps the torsion `G·J` alone. If its property has warping coefficients, the run says
that they are not used (`ignored-field`).

## What the solver computes

The strain energy of the twist θ(x) about the shear centre is (Vlasov 1961; Timoshenko & Gere 1961, article 5.3)

$$U = \tfrac12\int_0^L\left(G J\,\theta'^2 + E C_W\,\theta''^2\right)dx .$$

Its stiffness over $(\theta_A, \theta'_A, \theta_B, \theta'_B)$ is exact for a uniform section: it is that of a beam of
bending stiffness $E C_W$ under a tension $G J$. One element gives the exact twist under end torques. A tapered beam is
cut in eight parts between two stations, each with the section of its middle.

The forces of the beam give `totalTorque` and `warpingTorque`, the part of the torque carried by the bending of the
flanges, $-(E C_W \theta'')'$; the rest is $G J \theta'$. They also give the `bimoment` $B = -E C_W \theta''$.

## The stresses of the warping

The normal stress of the warping at a point of the section is

$$\sigma_\omega = \frac{B\,\omega}{C_W},$$

with $\omega$ the sectorial coordinate of the point, which the property of the beam does not give. It is to be added to
the stresses of the beam. For an I section of two equal flanges of width $b$ whose middles are $h$ apart, the four tips
have $\omega = \pm b h/4$, and $C_W = I_f h^2/2$ with $I_f$ the inertia of one flange in its plane: each flange bends
under the moment $B/h$. In the cantilever above, under an end torque $T$, the bimoment is the largest at the restrained
end, $-T\tanh(\alpha)\,L/\alpha$.

In buckling, the stiffness of the warping resists the twist of a torsional or lateral buckling mode. The beam takes the
twist as linear between its ends in the differential stiffness, so these load factors converge with the mesh: 1.3 %
too high with 8 elements along a simply supported beam and 0.3 % with 16, against the closed forms of Timoshenko & Gere
(articles 5.4 and 6.3).

## Limits

- The normal stresses of the warping are **not** in the stresses of the beam, and have to be added from the bimoment
  (above). At an end whose warping is restrained they can be as large as the bending stresses.
- The warping adds no mass.
- Refused, with a message: one warping point without the other, a grid point in place of a scalar point, a
  `BeamShapeProp`, a pin flag that releases the torsion, a distributed torque along the beam (divide the beam and give
  moments at its grid points), and the warping points in `MixedHybridFormulation`.
- The derivatives of the design with respect to the section of such a beam are differenced, not analytic.

## References

- V. Z. Vlasov, *Thin-Walled Elastic Beams*, 2nd edition, Israel Program for Scientific Translations, 1961.
- S. P. Timoshenko and J. M. Gere, *Theory of Elastic Stability*, 2nd edition, McGraw-Hill, 1961.
