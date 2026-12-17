# Axisymmetric elements — formulation

This document states the axisymmetric solids of revolution under loads symmetric about their axis, `AxisymTria6InlineMat`
(three or six grids, its material on the card), `AxisymQuad4` and `AxisymQuad8` (a SolidProp), their kernel
(`elements/planes/AxisymKernel`) and their family (`elements/planes/AxisymElement`). They share the shapes and rules of
the [plane elements](plane-elements.md) (`elements/planes/PlaneShapes`) and are the textbook isoparametric
axisymmetric solids of the open literature listed in section 6.

## 1. Data and conventions

- The grids of an element lie in the X-Z plane of the basic system (Z the axis of revolution) or in its X-Y plane (Y
  the axis), at a radius $r = X \ge 0$; the axial coordinate $z$ is Z or Y. A grid at a negative radius is refused.
- `AxisymTria6InlineMat`: corners G1, G3, G5, the grids at the middle of the sides G2, G4, G6, all of them or none (the
  three-node triangle). `AxisymQuad4`, `AxisymQuad8`: the corners first, then the grids at the middle of the sides.
- The element stiffens the radial and the axial translations; the others are held by the automatic constraint of
  singular degrees of freedom or by the constraints of the model. A grid on the axis is free radially unless the
  model holds it: its radial displacement must be held there.
- **The whole ring.** The matrices are those of the solid of revolution over 2π: a force at a grid is the force on
  the whole circle of its radius, and the mass is the mass of the ring.

## 2. Strains, material

$$\boldsymbol\varepsilon = (\varepsilon_r, \varepsilon_z, \gamma_{rz}, \varepsilon_\theta) =
\left(\frac{\partial u_r}{\partial r}, \frac{\partial u_z}{\partial z},
\frac{\partial u_r}{\partial z} + \frac{\partial u_z}{\partial r}, \frac{u_r}{r}\right)$$

with on the axis $\varepsilon_\theta = \partial u_r / \partial r$, its limit. The isotropic material in three
dimensions, $\nu \in (-1, \tfrac12)$:

$$D = \frac{E}{(1+\nu)(1-2\nu)}\begin{bmatrix}1-\nu&\nu&0&\nu\\\nu&1-\nu&0&\nu\\0&0&\tfrac{1-2\nu}{2}&0\\
\nu&\nu&0&1-\nu\end{bmatrix}.$$

## 3. Matrices

$$K = 2\pi\int B^T D B\, r\, dA,\qquad M = 2\pi\int \rho\, N^T N\, r\, dA$$

on the rules of the plane elements, but three points for the three-node triangle, whose hoop strain $u_r/r$ varies
over the element: one point for the stiffness would leave a mode without energy. The lumped mass is the HRZ diagonal
(Hinton, Rock & Zienkiewicz 1976). The quadrilaterals have no incompatible modes: a four-node element in bending
along the axis is stiff, as the bilinear solid is.

## 4. Recovery

The states at the centre and at the corners: the strains of the displacements at the centre and at the corners of
the triangles, extrapolated from the 2 × 2 Gauss points at the corners of the quadrilaterals (Hinton & Campbell
1974). A row gives the radial, azimuthal (hoop), axial and shear components, the principal value of largest magnitude
among the two principal values of the r-z plane and the hoop value, the largest shear ((largest − smallest) / 2 for
the stresses, largest − smallest for the engineering strains) and the von Mises value (the forms of the plane
elements). No forces.

**Loads.** The temperature changes of the grids give the free strain $\alpha\,\Delta T$ on the radial, axial and hoop
strains, its loads $2\pi\int B^T D\,\boldsymbol\varepsilon_0\,r\,dA$ and the stresses
$D(\boldsymbol\varepsilon-\boldsymbol\varepsilon_0)$. `AxisymTractionLoad` gives a traction per unit area on a side
between two corners, linear from one to the other, along the normal into the element (0°) or turned from it by an angle,
positive from the radius towards the axial direction: $f_i=2\pi\int N_i\,t\,r\,ds$ on the side and its middle grid,
the forces of the whole ring.

Not yet: element-wise temperatures (`PlateTemperatureLoad`), differential stiffness, an anisotropic material, a material
angle, harmonic (non-symmetric) loads. Each is refused with its diagnostic.

## 5. Measured

`checks/planes/AxisymKernelChecks.cpp`, on elements of each shape with distorted corners, the triangles with a corner
on the axis:

| Check | Result |
|---|---|
| A translation along the axis; a radial one | no force, to 10⁻⁸ of the largest stiffness term; forces (it stretches the circles) |
| Uniform strains ($u_r = a r$, $u_z = c z + g r$) | the exact state at every place, the corner on the axis included, to 10⁻⁹ |
| Mass, lumped and consistent | $2\pi\rho$ times the first moment of the area about the axis (Pappus), to 10⁻¹² |
| The derived values of a state | those of its three principal values |

Through a whole run (the deck `tests/decks/runs/statics_axisymmetric.bdf` of O_o_Nastran): solid cylinders of each
shape pulled along their axis give the stress, the elongation and the change of radius of the closed form to 10⁻⁹;
a thick tube of four eight-node elements under an internal pressure, held along its axis, gives the change of its
inner radius of Lamé's solution to 7 × 10⁻⁵.

## 6. References

- O. C. Zienkiewicz, R. L. Taylor, The Finite Element Method, vol. 1, chapter 6 (axisymmetric stress analysis) and
  chapter 8 (the isoparametric shapes).
- E. Hinton, T. Rock, O. C. Zienkiewicz, "A note on mass lumping and related processes in the finite element
  method", Earthquake Engineering and Structural Dynamics 4 (1976) 245-249.
- E. Hinton, J. S. Campbell, "Local and global smoothing of discontinuous finite element functions using a least
  squares method", International Journal for Numerical Methods in Engineering 8 (1974) 461-480.
- S. Timoshenko, J. N. Goodier, Theory of Elasticity, the thick-walled cylinder (Lamé).
