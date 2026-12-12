# Curved beam — formulation

This document states the curved beam `CurvedBeam2`: a circular arc between two grid points with the section form of
its `CurvedBeamProp`, its arc (`elements/bars_beams/curvedBeam2/CurvedBeam2Arc`) and its family
(`elements/bars_beams/curvedBeam2/CurvedBeam2Element`). It is the curved bar of the flexibility method with the
stresses of the curved-beam theory of Winkler and Bach, from the open literature listed in section 6.

## 1. The arc

From the grid points A and B, the orientation vector v (X1-X3 in the displacement system of A, or from A to G0) and
the geometry option GEOM:

| GEOM | The arc |
|---|---|
| 1 | the centre of curvature on the line from A along v, as far from A as from B; the shorter arc |
| 2 | the tangent at A along v, turned towards B; the centre on the normal to it, as far from A as from B |
| 3 | the radius RB of the property; the centre on the side of the chord AB opposite to v; the shorter arc |
| 4 | the angle THETAB of the property (degrees, 0 to 360 excluded); the centre on the side of the chord opposite to v for an angle below 180°; the longer arc above 180° |

The axes of the section at the angle φ from A: x along the arc from A to B, y radial outward, z = x × y, normal to
the plane of the arc.

## 2. Flexibility and stiffness

The arc is a cantilever clamped at A and loaded at B by a force and a moment. At a section, the resultant of the load
beyond it gives the axial force N, the shears V1 (along y) and V2, the torque T and the moments M1 (about z, in the
plane) and M2 (about y). The flexibility of B is

$$F = \int_0^\theta s^T C\, s\, R\, d\varphi,\qquad C = \mathrm{diag}\left(\frac{1}{EA}, \frac{1}{K_1GA},
\frac{1}{K_2GA}, \frac{1}{GJ}, \frac{1}{EAeR}, \frac{1}{EI_2}\right)\ \text{and}\ C_{N M_1} = C_{M_1 N} =
-\frac{1}{EAR},$$

the strain energy of a bar with a circular axis, $M_1^2/(2EAeR) + N^2/(2EA) - M_1N/(EAR)$ per unit length in its
plane (Timoshenko): e is the offset of the neutral axis towards the centre (section 3), so that the first term is
$M_1^2/(2EI_1)$ with $e = I_1/(AR)$, and the last term couples the axial force and the moment, $M_1$ counted positive
when it opens the arc and N in tension. Under a radial force at the end of a quarter circle the end moves by
$(\pi/4)\,F R\,(R^2/EI_1 + 1/EA - 2/EA)$ and turns by $F\,(R^2/EI_1 - 1/EA)$: the coupling takes $2I_1/(AR^2)$ off the
first and $I_1/(AR^2)$ off the second. $s(\varphi)$ is the section forces of a unit load at B, integrated by five Gauss points on pieces of at most an eighth of
a turn (the integrand is made of sines and cosines of φ: round-off). A shear factor K of 0 (blank) is no shear
flexibility. The stiffness of B relative to A is $D = F^{-1}$; with $G$ the motion of B under a rigid motion of A
($u_B = u_A - [r_{AB}\times]\theta_A$, $\theta_B = \theta_A$), the stiffness of the element on (A, B) is

$$K = \begin{bmatrix} G^T D G & -G^T D \\ -D G & D \end{bmatrix}$$

(Przemieniecki, the flexibility method). The mass is half that of the arc, $(\rho A + m_{NS}) R \theta$, at the
translations of each end, lumped and coupled alike.

## 3. Recovery

The load at B is $D (d_B - G d_A)$; the forces of the two ends follow from it by statics. The shear of the plane 2 is
written with the sign the files of the format give it (the opposite of the component along z).

The normal stress of a point (y, z) of the section (C, D, E, F of the property):

$$\sigma = \frac{N}{A} - \frac{M_1 (y + e)}{A e (R + y)} - \frac{M_2 z}{I_2}$$

with $e$ the offset of the neutral axis towards the centre (DELTAN, or $I_1 / (A R)$ when blank: the offset of the
section of two concentrated areas at $\pm\sqrt{I_1/A}$), $y + e$ the distance of the point from the neutral axis and
$R + y$ its radius (Winkler and Bach). A point on the centroidal line of the section (y = 0) takes no bending in the
plane: so the files of the format give it. The rows of the two ends give the stresses of the four points, their
largest and smallest, and the margins of safety of the element (ST, SC of the IsoMat) on the row of the end that has
the extreme, undefined on the other; the strains are the stresses over E, with the same margins.

Not yet: the pipe form of the property (the flexibility factors of elbows), an offset centroid (RC, ZC), thermal and
line loads, differential stiffness. Each is refused with its diagnostic.

## 4. What the files of the format give

A public binary result file of the reference solver with a quarter circle clamped at one end and loaded at the other
(GEOM 3) holds the forces and the stresses of its two ends: the forces are those of statics, the stresses of the
four points those of section 3 with the default DELTAN to the six digits of the file (C and E by Winkler and Bach, D
and F, on the centroidal line, N/A alone), and the margins of safety on the row of the end with the extremes. A public
listing of the reference solver gives the forces of a second arc, whose shear of the plane 2 has the sign of
section 3.

## 5. Measured

`checks/bars_beams/CurvedBeamChecks.cpp`:

| Check | Result |
|---|---|
| The four geometry options of a quarter circle; an orientation along the chord, a radius below half the chord | the centre, radius and angle to 10⁻¹²; refused |
| The flexibility of a quarter circle under a radial force (deflection and rotation, with the coupling of the axial force and the moment), a normal force, with shear flexibility | Castigliano's closed forms to 10⁻¹² |
| The six rigid motions | no force |
| The forces of the ends of a cantilever, the stresses of the four points | statics; Winkler and Bach |

## 6. References

- J. S. Przemieniecki, Theory of Matrix Structural Analysis, McGraw-Hill, 1968, chapter 6 (the flexibility method).
- S. Timoshenko, Strength of Materials, part I, chapter 12 (bars of large curvature: Winkler and Bach).
- R. J. Roark, W. C. Young, Formulas for Stress and Strain, the curved beams (Castigliano's deflections).
