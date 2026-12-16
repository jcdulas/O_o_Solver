# Plane elements — formulation

This document states the plane stress and plane strain elements of three, four, six and eight grids
(`PlaneStressTria3`, `PlaneStressQuad4`, `PlaneStressTria6`, `PlaneStressQuad8`, `PlaneStrainTria3`,
`PlaneStrainQuad4`, `PlaneStrainTria6`, `PlaneStrainQuad8`), their kernel (`elements/planes/PlaneKernel`) and their
family (`elements/planes/PlaneElement`). They are the textbook isoparametric membranes of the open literature listed
in section 8; section 7 gives what was measured.

## 1. Data and conventions

- N grids: the corners in the order of the card, then the grids at the middle of the sides (N = 6: sides 1-2, 2-3,
  3-1; N = 8: sides 1-2, 2-3, 3-4, 4-1), every one of them given.
- The grids lie in a coordinate plane of the basic system: the X-Z plane (one Y for all) or the X-Y plane (one Z for
  all), within 10⁻⁶ of the extent of the element. The in-plane axes are $a$ along X and $b$ along Z or Y; the third
  axis is the normal $n$. The element stiffens the translations along $a$ and $b$ and nothing else: the automatic
  constraint of singular degrees of freedom, or the constraints of the model, hold the others.
- A displacement system of a grid that is not the basic system is taken through its rotation: the in-plane
  displacements of grid $i$ are $q_i = T_i u_i$, $T_i = [\mathbf e_a^T; \mathbf e_b^T] R_i$, and a matrix $K$ of the
  in-plane degrees of freedom becomes $T_i^T K_{ij} T_j$ on the translations.
- The section: the IsoMat of the PlaneProp ($E$, $\nu$, $\rho$) and the thickness $t$: PlaneProp T, or on a
  `PlaneStressTria3` and a `PlaneStressQuad4` the corner thicknesses of the card (TFLAG 0 the values, 1 factors of T;
  a blank one takes T), carried over the element by the functions of its corners. A plane strain element without T
  takes $t = 1$, the depth of the slice.

## 2. Material

$$\boldsymbol\sigma = (\sigma_a, \sigma_b, \tau_{ab}) = D\,\boldsymbol\varepsilon,\qquad
\boldsymbol\varepsilon = (\varepsilon_a, \varepsilon_b, \gamma_{ab})$$

with $\gamma_{ab}$ the engineering shear strain and

- plane stress: $D = \dfrac{E}{1-\nu^2}\begin{bmatrix}1&\nu&0\\\nu&1&0\\0&0&\tfrac{1-\nu}{2}\end{bmatrix}$,
  $\sigma_n = 0$, $\varepsilon_n = -\dfrac{\nu}{1-\nu}(\varepsilon_a+\varepsilon_b)$;
- plane strain: $D = \dfrac{E}{(1+\nu)(1-2\nu)}\begin{bmatrix}1-\nu&\nu&0\\\nu&1-\nu&0\\0&0&\tfrac{1-2\nu}{2}\end{bmatrix}$,
  $\varepsilon_n = 0$, $\sigma_n = \nu(\sigma_a+\sigma_b)$.

$\nu$ must lie in $(-1, 1)$ for plane stress and in $(-1, \tfrac12)$ for plane strain, whose matrix an incompressible
material does not have. An element refuses an angle of its material (THETA): its isotropic material has none.

## 3. Shapes and rules

$K = \int B^T D B\, t\, dA$ on the isoparametric map $(\xi, \eta) \to (a, b)$, $|\det J|$ in the measure, so that an
element whose corners turn clockwise in $(a, b)$ is the same element:

| Shape | Functions | Stiffness rule |
|---|---|---|
| Tria3 | linear, $L_1 = 1-\xi-\eta$, $L_2 = \xi$, $L_3 = \eta$: the constant strain triangle | one point |
| Quad4 | bilinear, with two incompatible modes (section 4) | 2 × 2 Gauss |
| Tria6 | quadratic, $L_i(2L_i-1)$ and $4L_iL_j$ | seven points (Hammer, Marlowe & Stroud) |
| Quad8 | serendipity | 3 × 3 Gauss (the full rule: no spurious mode, even on one element) |

An element whose Jacobian is zero or changes sign at a point of its rule, at a corner or at its centre is refused.

## 4. The incompatible modes of the four-node element

The bilinear quadrilateral locks in bending. It takes the two modes $P_1 = 1-\xi^2$, $P_2 = 1-\eta^2$ on both
directions (Wilson, Taylor, Doherty & Ghaboussi 1973), with parameters $\boldsymbol\alpha$ condensed per element:

$$K = K_{uu} - K_{u\alpha} K_{\alpha\alpha}^{-1} K_{\alpha u},\qquad \boldsymbol\alpha = -K_{\alpha\alpha}^{-1}K_{\alpha u}\,q.$$

Their derivatives are taken through the Jacobian $J_0$ of the centre and scaled by $\det J_0/\det J$, so that
$\int B_\alpha\, dA = 0$ and a constant strain is represented on any shape (Taylor, Beresford & Wilson 1976, the
element known as QM6). Pure bending is then exact on a rectangle.

## 5. Mass

The consistent mass $\int (\rho t + m_{NS})\, N^T N\, dA$ on both directions, with the rule of the stiffness raised to
3 × 3 for the quadrilaterals and to three points for the three-node triangle; the lumped mass is its diagonal scaled
to the total (HRZ: Hinton, Rock & Zienkiewicz 1976), positive at every grid. $m_{NS}$ is the NSM of the PlaneProp and
the share of the NonStructMass cards.

## 6. Recovery

The states at the centre and at the corners, the three-node triangles at their centre only: the strains of the
displacements at the centre; at the corners of the six-node triangle the strains of the displacements there; at the
corners of the quadrilaterals the bilinear extrapolation of the states of the 2 × 2 Gauss points (Hinton & Campbell
1974), the incompatible modes in the strains of the four-node element. The rows give the normal components along X,
Y and Z of the basic system (one of them $\sigma_n$ or $\varepsilon_n$), the in-plane shear and the von Mises value,
$\sqrt{\tfrac12[(\sigma_x-\sigma_y)^2+(\sigma_y-\sigma_z)^2+(\sigma_z-\sigma_x)^2]+3\tau^2}$ for the stresses and
$\tfrac{\sqrt2}{3}\sqrt{(\varepsilon_x-\varepsilon_y)^2+(\varepsilon_y-\varepsilon_z)^2+(\varepsilon_z-\varepsilon_x)^2+\tfrac32\gamma^2}$
for the strains. No forces.

**Thermal loads.** The temperature changes of the grids, the load less the initial or the reference temperature, carried
over the element by its functions, give the free strain $\boldsymbol\varepsilon_0=\alpha\,\Delta T\,(1,1,0)$ in plane
stress and $(1+\nu)\,\alpha\,\Delta T\,(1,1,0)$ in plane strain, the normal strain held. The loads are
$\int B^T D\,\boldsymbol\varepsilon_0\,t\,dA$, less $K_{u\alpha}K_{\alpha\alpha}^{-1}$ times those of the incompatible
modes; the stresses are $D(\boldsymbol\varepsilon-\boldsymbol\varepsilon_0)$, with
$\sigma_n=\nu(\sigma_a+\sigma_b)-E\alpha\Delta T$ in plane strain, and the strains are the total ones. A free element of
any shape has no stress under a uniform change.

**Tractions on an edge.** `AxisymTractionLoad`, the record of the sides of the axisymmetric elements, gives a traction
per unit area on the edge between two neighbouring corners, linear from one to the other, along the normal into the
element turned by an angle from X towards the second axis (0: a pressure). Its loads are $\int N_i\,q\,t\,ds$, with the
thickness $t$ of the element along the edge.

Not yet: element-wise temperatures (`PlateTemperatureLoad`), differential stiffness, an anisotropic material. Each is
refused with its diagnostic.

## 7. Measured

`checks/planes/PlaneKernelChecks.cpp`, on elements of each shape with distorted corners:

| Check | Result |
|---|---|
| Rigid motions (two translations, the rotation in the plane) | no force, to 10⁻⁸ of the largest stiffness term |
| A linear displacement field (constant strain), plane stress and plane strain | the exact state at every place, to 10⁻⁹ |
| Pure bending of a rectangle of four or eight grids | the exact energy, the exact stresses at the corners, 0 at the centre, to 10⁻⁹ |
| Pure bending on a distorted six-node triangle | the exact stresses at the corners, to 10⁻⁹ |
| Mass, lumped and consistent | the total $(\rho t + m_{NS})A$, to 10⁻¹² |
| A re-entrant and a flat quadrilateral | refused |

Through a whole run (the deck `tests/decks/runs/statics_planes.bdf` of O_o_Nastran): strips of each shape pulled in
plane stress and in plane strain give the stress, the strain and the elongation of the closed form to 10⁻⁹; a
cantilever of four four-node elements bent by a couple deflects by $ML^2/(2EI)$ to 10⁻⁹.

## 8. References

- E. L. Wilson, R. L. Taylor, W. P. Doherty, J. Ghaboussi, "Incompatible displacement models", in Numerical and
  Computer Methods in Structural Mechanics, Academic Press, 1973, 43-57.
- R. L. Taylor, P. J. Beresford, E. L. Wilson, "A non-conforming element for stress analysis", International Journal
  for Numerical Methods in Engineering 10 (1976) 1211-1219.
- E. Hinton, T. Rock, O. C. Zienkiewicz, "A note on mass lumping and related processes in the finite element
  method", Earthquake Engineering and Structural Dynamics 4 (1976) 245-249.
- E. Hinton, J. S. Campbell, "Local and global smoothing of discontinuous finite element functions using a least
  squares method", International Journal for Numerical Methods in Engineering 8 (1974) 461-480.
- P. C. Hammer, O. J. Marlowe, A. H. Stroud, "Numerical integration over simplexes and cones", Mathematical Tables
  and Other Aids to Computation 10 (1956) 130-137.
- O. C. Zienkiewicz, R. L. Taylor, The Finite Element Method, vol. 1, chapters 4 and 8 (the linear and quadratic
  triangles, the serendipity quadrilateral, plane stress and plane strain).
