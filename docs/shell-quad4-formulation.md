# Four-node quadrilateral shell element with 24 degrees of freedom — formulation

This document states a linear four-node shell element completely enough to implement
it: stiffness, mass, equivalent loads, stress resultants and differential stiffness. It
is self-contained. Every constant is listed in section 13 with its origin; the methods
used are those of the open literature listed in section 15.

## 1. Data

- Four grids $\mathbf X_i$ (i = 1..4, counter-clockwise) in a global Cartesian system, with
  the thicknesses $t_i$.
- Six degrees of freedom per grid: translations $\mathbf u_i$ and rotations
  $\boldsymbol\theta_i$ (global components).
- Section stiffnesses in the material axes, functions of the local thickness t:
  membrane $A$, coupling $B$, bending $D$ (3 × 3, engineering shear), transverse shear
  $H$ (2 × 2), or no $H$ when the section has no transverse shear flexibility. Mass
  moments per unit area $I_0, I_1, I_2$. For a homogeneous section
  $A\propto t$, $B\propto t^2$, $D\propto t^3$, $H\propto t$.
- Material axis: an angle φ from the reference direction of section 2, or a given
  direction projected on the element plane.
- Offset d of the reference surface from the grids, along their directors, and whether the loads applied to the
  element are taken on the offset (data of the model, section 11).
- Drilling factor $c_d$ (a datum of the model, section 13).
- A director $\mathbf n_i$ at each grid: the normal of the element there, or the normal the grid shares with its
  neighbours (section 3).

Conventions: the director increment of a rotation is
$\boldsymbol\beta=\boldsymbol\theta\times\mathbf n$; in a local frame $(x,y,z)$ with z along the
normal,

$$
\mathbf e_0=(\varepsilon_x,\varepsilon_y,\gamma_{xy}),\quad
\boldsymbol\kappa=(\beta_{x,x},\ \beta_{y,y},\ \beta_{x,y}+\beta_{y,x}),\quad
\begin{Bmatrix}\mathbf N\\ \mathbf M\end{Bmatrix}=\begin{bmatrix}A&B\\B&D\end{bmatrix}
\begin{Bmatrix}\mathbf e_0\\ \boldsymbol\kappa\end{Bmatrix},\quad \mathbf Q=H\boldsymbol\gamma .
$$

## 2. Element axes

With the diagonals $\mathbf d_{13}=\mathbf X_3-\mathbf X_1$, $\mathbf d_{24}=\mathbf X_4-\mathbf X_2$:

$$
\mathbf e_z=\frac{\mathbf d_{13}\times\mathbf d_{24}}{\|\mathbf d_{13}\times\mathbf d_{24}\|},\qquad
\mathbf e_x=\frac{\hat{\mathbf d}_{13}-\hat{\mathbf d}_{24}}{\|\hat{\mathbf d}_{13}-\hat{\mathbf d}_{24}\|},\qquad
\mathbf e_y=\mathbf e_z\times\mathbf e_x ,
$$

origin $\mathbf X_c=\tfrac14\sum\mathbf X_i$. $T$ = 3 × 3 matrix whose rows are
$\mathbf e_x,\mathbf e_y,\mathbf e_z$; local coordinates $\mathbf x_i=T(\mathbf X_i-\mathbf X_c)$.
Everything below is written in these axes until section 11.

Reference direction: the projection of $\mathbf X_2-\mathbf X_1$ on the plane normal to
$\mathbf e_z$. The material direction $\mathbf m$ is this direction turned by φ about
$\mathbf e_z$, or the projection of the given direction on that plane.

The quadrilateral must be convex: the Jacobian of the bilinear map, projected on the plane normal to e_z, is linear
along each side, and is positive everywhere when it is at the four corners. An element with a re-entrant corner is
refused, though the four integration points may all see a positive Jacobian.

## 3. Geometry and kinematics

Natural coordinates $(\xi_i,\eta_i)=(-1,-1),(1,-1),(1,1),(-1,1)$,
$N_i=\tfrac14(1+\xi\xi_i)(1+\eta\eta_i)$, $\zeta\in[-1,1]$ through the thickness.

Directors: the own normal of the element at grid i is
$\widehat{\mathbf x_{,\xi}\times\mathbf x_{,\eta}}$ evaluated there, with $\mathbf x=\sum N_i\mathbf x_i$. It is the
director $\mathbf n_i$ of an element alone at a grid, of a grid whose elements have the same normal (a flat mesh), and
on each side of a fold or a junction. Elsewhere $\mathbf n_i$ is the normal the grid shares with the neighbouring
elements whose normals there are, in direction, within the angle $\alpha_n$ (20° by default) of each other, taken on
the side of the own normal; a normal may also be given at a grid, for all its elements or for the side of one of
them. Section 3 of
[shell-tria3-formulation.md](shell-tria3-formulation.md) states the rule, which the quadrilaterals and the triangles
of a model follow together (of all the models of a superelement run, at the grids they share). Everything below holds
for any unit directors $\mathbf n_i$; the element of the checks of section 14 has its own normals.

$$
\mathbf X(\xi,\eta,\zeta)=\sum_iN_i\big(\mathbf x_i+\zeta\tfrac{t_i}2\mathbf n_i\big),\qquad
\mathbf u(\xi,\eta,\zeta)=\sum_iN_i\big(\mathbf u_i+\zeta\tfrac{t_i}2\,\boldsymbol\theta_i\times\mathbf n_i\big).
$$

Covariant vectors $\mathbf g_1=\mathbf X_{,\xi}$, $\mathbf g_2=\mathbf X_{,\eta}$,
$\mathbf g_3=\mathbf X_{,\zeta}=\sum N_i\tfrac{t_i}2\mathbf n_i$; $J(\zeta)$ = matrix of rows
$\mathbf g_1,\mathbf g_2,\mathbf g_3$.

Local frame at $(\xi,\eta)$, from the vectors at ζ = 0:

$$
\mathbf e_3=\widehat{\mathbf g_1\times\mathbf g_2},\qquad
\mathbf e_1=\mathsf R\,\mathbf e_x,\qquad \mathbf e_2=\mathsf R\,\mathbf e_y,\qquad
\mathsf R\,\mathbf v=\mathbf v-\frac{\mathbf e_3\cdot\mathbf v}{1+\mathbf e_3\cdot\mathbf e_z}\,(\mathbf e_z+\mathbf e_3)
\quad(\mathbf v\perp\mathbf e_z),
$$

E = matrix of rows $\mathbf e_1,\mathbf e_2,\mathbf e_3$; $j=\|\mathbf g_1\times\mathbf g_2\|$ at ζ = 0.

$\mathsf R$ is the smallest rotation that carries $\mathbf e_z$ on $\mathbf e_3$, about
$\mathbf e_z\times\mathbf e_3$: the element axes are laid on the tangent plane without turning about the normal. It
depends on $\mathbf e_z$ and $\mathbf e_3$ alone, so when the element axes turn about $\mathbf e_z$ the frame of
every point turns by the same angle about its normal. An element written from another corner is such a case: its
axes of section 2 turn by quarter turns. Sections 6 and 7 put together components taken in the frames of several
points (the enhanced strains, given in the frame of the centre, with the strains of a point; the shear of a point
with that of its mirror point), and they give the same element whatever its first corner only if these frames turn
together. A frame made from one of the two axes, such as $\mathbf e_1$ along $\mathbf e_y\times\mathbf e_3$, does
not: where the normal leans on both axes, it turns by another angle than the quarter turn, and the eigenvalues of
the warped element of section 14 moved by up to $2\cdot10^{-3}$ with its first corner. On a flat element
$\mathbf e_3=\mathbf e_z$ and the frame is the element axes; $1+\mathbf e_3\cdot\mathbf e_z>1$ on a convex element.

Displacement gradient in the local frame, $L_{ab}=\partial u_b/\partial x_a$, at $(\xi,\eta,\zeta)$:

$$
L=\Big(E\,J(\zeta)^{-1}\Big)\begin{bmatrix}\mathbf u_{,\xi}\\ \mathbf u_{,\eta}\\ \mathbf u_{,\zeta}\end{bmatrix}E^{\mathsf T},
$$

the three rows $\mathbf u_{,\xi},\mathbf u_{,\eta},\mathbf u_{,\zeta}$ being kept (the third column of
$J^{-1}$ is not dropped).

## 4. Section at a point

Thickness $t=\sum N_it_i$; $A, B, D, H$ at that thickness. Angle of the material direction
in the local frame, $\varphi=\operatorname{atan2}(\mathbf m\cdot\mathbf e_2,\ \mathbf m\cdot\mathbf e_1)$,
$c=\cos\varphi$, $s=\sin\varphi$:

$$
(A,B,D)\leftarrow T_\varphi^{\mathsf T}(A,B,D)\,T_\varphi,\quad H\leftarrow R_\varphi^{\mathsf T}HR_\varphi,\qquad
T_\varphi=\begin{bmatrix}c^2&s^2&cs\\ s^2&c^2&-cs\\ -2cs&2cs&c^2-s^2\end{bmatrix},\quad
R_\varphi=\begin{bmatrix}c&s\\-s&c\end{bmatrix}.
$$

Without transverse shear flexibility:
$H=c_K\,\dfrac{12\max(D_{11},D_{22})}{4j}\begin{bmatrix}1&0\\0&1\end{bmatrix}$.

## 5. Membrane strains and curvatures

In-plane strains $\boldsymbol\varepsilon=(L_{11},\ L_{22},\ L_{12}+L_{21})$ at ζ = +1 and ζ = −1:

$$
\mathbf e_0=\tfrac12(\boldsymbol\varepsilon^++\boldsymbol\varepsilon^-)=B_m\mathbf d,\qquad
\boldsymbol\kappa=\frac{\boldsymbol\varepsilon^+-\boldsymbol\varepsilon^-}{2h}=B_b\mathbf d,\qquad h=\mathbf g_3\cdot\mathbf e_3 ,
$$

$\mathbf d$ = the 24 local degrees of freedom $(\mathbf u_i,\boldsymbol\theta_i)$.

## 6. Enhanced strains

Eight internal parameters $\boldsymbol\alpha=(\boldsymbol\alpha_m,\boldsymbol\alpha_b)$, four on the
membrane strains and four on the curvatures. At the element centre: local frame $E_0$,
$J_0=\begin{bmatrix}\mathbf g_1\cdot\mathbf e_1&\mathbf g_1\cdot\mathbf e_2\\ \mathbf g_2\cdot\mathbf e_1&\mathbf g_2\cdot\mathbf e_2\end{bmatrix}$,
$j_0=\det J_0$, $\mathbf j=J_0^{-1}$. With

$$
\mathsf M=\begin{bmatrix}\xi&0&0&0\\0&\eta&0&0\\0&0&\xi&\eta\end{bmatrix},\qquad
T_0=\begin{bmatrix}j_{11}^2&j_{12}^2&j_{11}j_{12}\\ j_{21}^2&j_{22}^2&j_{21}j_{22}\\ 2j_{11}j_{21}&2j_{12}j_{22}&j_{11}j_{22}+j_{12}j_{21}\end{bmatrix},\qquad
G=\frac{j_0}{j}\,T_0\,\mathsf M ,
$$

$$
\mathbf e_0\leftarrow B_m\mathbf d+G\boldsymbol\alpha_m,\qquad
\boldsymbol\kappa\leftarrow B_b\mathbf d+G\boldsymbol\alpha_b .
$$

## 7. Transverse shear

**Tied strains.** Covariant shear at ζ = 0:

$$
\tilde\gamma_\alpha=\mathbf g_3\cdot\mathbf u_{,\alpha}+\mathbf g_\alpha\cdot\sum_iN_i\tfrac{t_i}2\,\boldsymbol\theta_i\times\mathbf n_i ,\qquad\alpha=\xi,\eta ,
$$

evaluated at the mid-sides: $\tilde\gamma_\xi$ at $(0,-1)$ and $(0,1)$, $\tilde\gamma_\eta$ at
$(-1,0)$ and $(1,0)$, and interpolated:

$$
\tilde\gamma_\xi=\tfrac{1-\eta}2\tilde\gamma_\xi(0,-1)+\tfrac{1+\eta}2\tilde\gamma_\xi(0,1),\qquad
\tilde\gamma_\eta=\tfrac{1-\xi}2\tilde\gamma_\eta(-1,0)+\tfrac{1+\xi}2\tilde\gamma_\eta(1,0).
$$

Local components at a point, with the contravariant vectors $\mathbf g^k$ (rows of
$J(0)^{-\mathsf T}$):

$$
\gamma_a=\sum_{\alpha=1}^2\tilde\gamma_\alpha\big[(\mathbf g^\alpha\!\cdot\mathbf e_a)(\mathbf g^3\!\cdot\mathbf e_3)+(\mathbf g^3\!\cdot\mathbf e_a)(\mathbf g^\alpha\!\cdot\mathbf e_3)\big],\qquad a=1,2 .
$$

**Side lengths.** With $(\bar x_i,\bar y_i)$ the components of $\mathbf x_i$ on
$\mathbf e_1,\mathbf e_2$ of the centre frame:
$a=\tfrac12|\bar x_2+\bar x_3-\bar x_1-\bar x_4|$, $b=\tfrac12|\bar y_3+\bar y_4-\bar y_1-\bar y_2|$.

**Factors.** At each of the 2 × 2 integration points, with the local section,
$s(z)=z/(1+z)$ and

$$
D^*_{kk}=D_{kk}-\frac{B_{kk}^2}{A_{kk}}\quad(k=1,2,3;\ D^*_{kk}=D_{kk}\text{ when }B=0\text{ or when this value is not positive}),
$$

$$
s_{x0}=s\Big(\frac{12D^*_{11}}{H_{11}a^2}\Big),\qquad
s_{x1}=s\Big(\frac{12\,(D^*_{11}/a^2+c_tD^*_{33}/b^2)}{H_{11}}\Big),
$$

$$
s_{y0}=s\Big(\frac{12D^*_{22}}{H_{22}b^2}\Big),\qquad
s_{y1}=s\Big(\frac{12\,(D^*_{22}/b^2+c_tD^*_{33}/a^2)}{H_{22}}\Big).
$$

**Modified strains.** At the point $p=(\xi_p,\eta_p)$, with $p_\eta=(\xi_p,-\eta_p)$ and
$p_\xi=(-\xi_p,\eta_p)$, each $\gamma$ being evaluated with the frame of its own point:

$$
\gamma'_x=\sqrt{s_{x0}}\,\tfrac12\big[\gamma_1(p)+\gamma_1(p_\eta)\big]+\sqrt{s_{x1}}\,\tfrac12\big[\gamma_1(p)-\gamma_1(p_\eta)\big],
$$

$$
\gamma'_y=\sqrt{s_{y0}}\,\tfrac12\big[\gamma_2(p)+\gamma_2(p_\xi)\big]+\sqrt{s_{y1}}\,\tfrac12\big[\gamma_2(p)-\gamma_2(p_\xi)\big],
$$

$\boldsymbol\gamma'=(\gamma'_x,\gamma'_y)=B_s\mathbf d$.

## 8. Drilling

At a point, at ζ = 0:

$$
r=\omega-\theta_n,\qquad \omega=\tfrac12(L_{12}-L_{21}),\qquad
\theta_n=\sum_iN_i(\boldsymbol\theta_i-\bar{\boldsymbol\theta})\cdot\mathbf n_i+\bar{\boldsymbol\theta}\cdot\mathbf e_3,\quad
\bar{\boldsymbol\theta}=\tfrac14\sum_i\boldsymbol\theta_i ,
$$

$r=\mathbf b_d\mathbf d$. The term is zero for a rigid motion.

The energy of the term is $\tfrac12c_dA_{33}\int r^2\,dA$, taken at the integration points of the stiffness
(section 9). A model may ask for it at the corners of the element instead (`Parameter;ShellDrillingRule;GridPoints`;
`Integrated` is the default):

$$
\Pi_d=\tfrac12c_dA_{33}\sum_{i=1}^{4}a_i\,r_i^2,\qquad a_i=|\mathbf e_a\times\mathbf e_b|_i=4j_i ,
$$

$r_i$ the value of r at corner i, where the shape functions leave the rotation of that grid point alone against the
rotation ω of the element there, and $a_i$ the area of the parallelogram of the two sides of the corner (the area of
the element when it is a parallelogram). The grid points are then held one by one: the term gives no stiffness
between the rotations of two grid points, and under a rigid rotation of the element with its grid point rotations
held it is four times the integrated one. A solver that holds the rotation about the normal in this way is followed
with this rule: the moments about the normal at held grid points and the rotations about it are then its own. The
check values of section 14 and the measures of the documents of this solver were made with the integrated term.

## 9. Stiffness

2 × 2 Gauss points $(\pm1/\sqrt3,\pm1/\sqrt3)$, unit weights. With
$\mathsf B=\begin{bmatrix}B_m\\B_b\end{bmatrix}$ (6 × 24),
$\mathsf G=\begin{bmatrix}G&0\\0&G\end{bmatrix}$ (6 × 8),
$\mathsf C=\begin{bmatrix}A&B\\B&D\end{bmatrix}$:

$$
K_{dd}=\sum_pj_p\Big(\mathsf B^{\mathsf T}\mathsf C\mathsf B+B_s^{\mathsf T}HB_s+c_dA_{33}\,\mathbf b_d^{\mathsf T}\mathbf b_d\Big),\qquad
K_{d\alpha}=\sum_pj_p\,\mathsf B^{\mathsf T}\mathsf C\mathsf G,\qquad
K_{\alpha\alpha}=\sum_pj_p\,\mathsf G^{\mathsf T}\mathsf C\mathsf G,
$$

$$
K=K_{dd}-K_{d\alpha}K_{\alpha\alpha}^{-1}K_{d\alpha}^{\mathsf T}.
$$

A section without membrane stiffness, or without bending stiffness, drops the
corresponding four parameters; the drilling term is present when the section has both.

## 10. Mass

With $N_u=[N_i\mathbf I_3]$ on the translations and $N_\beta$ such that
$\boldsymbol\beta=\sum N_i\,\boldsymbol\theta_i\times\mathbf n_i$:

$$
M=\sum_pj_p\big(I_0N_u^{\mathsf T}N_u+I_1(N_u^{\mathsf T}N_\beta+N_\beta^{\mathsf T}N_u)+I_2N_\beta^{\mathsf T}N_\beta\big).
$$

Lumped form: on the three translations of grid i, $m_i=\sum_pj_pI_0N_i$; nothing on the
rotations.

## 11. Offset and global system

The reference surface is at the offset d from the grids along their directors, and moves with them as a rigid arm:

$$
\mathbf X_i^{ref}=\mathbf X_i+d\,\mathbf n_i,\qquad
\mathbf u_i^{ref}=\mathbf u_i+\boldsymbol\theta_i\times d\,\mathbf n_i .
$$

Sections 2 to 10 are written on the $\mathbf X_i^{ref}$, with the directors $\mathbf n_i$ of the grids. In the element
axes, with $\mathbf n_i=(n_x,n_y,n_z)$:

$$
T_{6,i}=\begin{bmatrix}T&d\,S_iT\\0&T\end{bmatrix},\qquad
S_i=\begin{bmatrix}0&n_z&-n_y\\-n_z&0&n_x\\n_y&-n_x&0\end{bmatrix}.
$$

Where the directors are all $\mathbf e_z$ (a flat surface), the element keeps its shape and
$\mathbf u^{ref}=T\mathbf u_g+d\,(\theta_y,-\theta_x,0)$.

**Why along the directors.** On a curved surface the normals $\mathbf e_z$ of two elements that meet at a grid make an
angle, of about $h/R$ for elements of size h. With an offset along $\mathbf e_z$, the rotation $\theta_n$ about the
normal of the grid moves the offset nodes of the two elements along the surface in opposite directions, by
$\pm d\,\theta_nh/2R$: a shear strain of the membrane of $d\,\theta_n/R$, which does not depend on h. The rotation
$\theta_n$ has no stiffness of its own but the stabilisation of section 8, and takes the value that cancels the
true shear of the membrane. The shell then loses stiffness, on any mesh: the first frequencies of clamped cylinders
with $d=R/50$ were 9 to 24 % too low. The displacement $\boldsymbol\theta\times d\,\mathbf n$ of a director
that the elements share does not depend on $\theta_n$. An element that keeps its own normals (a fold above the angle of
the shared normals) still has that coupling, which is there the bending of the next shell.

With $\mathsf T=\operatorname{diag}(T_{6,1},\dots,T_{6,4})$:
$K_g=\mathsf T^{\mathsf T}K\mathsf T$.

The mass of the element is that of its reference surface, the offset one, carried by $\mathsf T$ as the stiffness
is, under every OffsetDefinition: it is the inertia of the material, which is where the offset puts it. The loads
applied to the element (pressure) take the offset only when the model asks for them on the offset (OffsetDefinition
LoadRecoveryOffsets or ElemOffsetZ); by default the pressure is that of the surface of the grids $\mathbf X_i$, taken
at the grids through $\mathsf T_0$, the matrix $\mathsf T$ at d = 0 (the rotation alone):

$$
M_g=\mathsf T^{\mathsf T}M\,\mathsf T,\qquad\mathbf f_g=\mathsf T_f^{\mathsf T}\mathbf f,\qquad
\mathsf T_f=\mathsf T_0\ \text{by default, }\mathsf T\text{ when the model puts the loads on the offset.}
$$

With $\mathsf T_f=\mathsf T_0$ a pressure leaves out the moments $d\,\mathbf n_i\times\mathbf F_i$ of the forces
$\mathbf F_i$ of the element at its grids, which the stiffness $\mathsf T^{\mathsf T}K\mathsf T$ has. Carried by
$\mathsf T_0$, the mass lost the products of the mass by the offset: the frequencies of a free plate offset by twice
its thickness fell by up to 56 %, and a cylinder offset outward weighed what the cylinder of its grids weighs.

## 12. Loads, resultants, differential stiffness

- **Pressure** p along the element normal:
  $\mathbf f_i=\sum_pp\,N_i\,(\mathbf X_{,\xi}\times\mathbf X_{,\eta})$ on the translations of grid i
  (global components, 2 × 2 points, surface of the grids, or of the offset when the model puts the loads on it).
- **Initial (thermal) resultants** $\mathbf S_0=(\mathbf N_0,\mathbf M_0)$ given in the material axes
  at each point, turned to the local frame by $T_\varphi^{\mathsf T}$:

$$
\mathbf f_d=\sum_pj_p\mathsf B^{\mathsf T}\mathbf S_0,\quad\mathbf f_\alpha=\sum_pj_p\mathsf G^{\mathsf T}\mathbf S_0,\quad
\mathbf f=\mathsf T_f^{\mathsf T}\big(\mathbf f_d-K_{d\alpha}K_{\alpha\alpha}^{-1}\mathbf f_\alpha\big),
$$

  $\mathsf T_f$ of section 11. The dilatation ε of the free strain (the mean of its two in-plane strains) is taken
  apart: $\mathbf S_0$ above is the rest, and the dilatation gives $\varepsilon\,K\mathbf d_h$, $\mathbf d_h$ the
  homothety of the middle surface of the section: the positions $\mathbf X_i^{ref}+z_m\mathbf n_i$ on the
  translations, no rotation, $z_m$ the distance from the reference surface to the middle of the section (that of a
  laminate whose bottomOffset puts it off its reference surface, 0 otherwise); the rigid arms of an offset and of
  $z_m$ are carried with the surface. A free uniform temperature rise is then that homothety, without stress, on a
  warped element, with shared directors and with an offset. The thermal loads go through the offset under every
  OffsetDefinition ($\mathsf T_f=\mathsf T$ for them): they are $\mathsf T^{\mathsf T}K\mathbf d$ of the free
  deformation $\mathbf d$, not loads applied to the element. With the homothety of the reference surface instead of
  the middle one, a curved laminate whose middle is e from its reference surface, on a radius R, took the strain
  $(e/R)\,\varepsilon$ that no stiffness relieves; a ring of fibres along it (its dilatation 30 times its free strain
  along the fibres) expanded by 29 % too much for e/R = 1 %.
  The temperature change of an element is the mean of those of its grid points. A model may ask that the element
  follow the change of each grid point instead (`Parameter;ShellTemperatureField;GridPoints`; `Mean` is the
  default): the mean is still loaded as above, and the departure $\delta T_i$ of each grid point from it adds, at
  each integration point, the resultants of the free strain of $\sum_iN_i\,\delta T_i$ to $\mathbf S_0$, with no
  dilatation taken apart. A free strip under a temperature linear along it then takes the compatible free field
  $u=a(x^2-y^2)/2$, $v=a\,x\,y$ at its grid points, where the mean of each element leaves the elements stressed
  (`wasm/test/cases/connections.mjs`). The stresses are recovered with the change at the centre, the mean, either
  way.

- **Resultants** at the integration points, in the local frames:

$$
\boldsymbol\alpha=K_{\alpha\alpha}^{-1}(\mathbf f_\alpha-K_{d\alpha}^{\mathsf T}\mathbf d),\qquad
\begin{Bmatrix}\mathbf N\\\mathbf M\end{Bmatrix}=\mathsf C\,(\mathsf B\mathbf d+\mathsf G\boldsymbol\alpha)-\mathbf S_0 .
$$

- **Values at the grids.** With the transverse shear forces of an integration point taken as
  those conjugate to its tied shears $\gamma_a(p)$ in the energy $\sum_pj_p\boldsymbol\gamma'^{\mathsf T}H\boldsymbol\gamma'$
  ($\mathbf Q'=H\boldsymbol\gamma'$, $p_\eta$ and $p_\xi$ as in section 7),

$$
Q_x(p)=\tfrac12\big(\sqrt{s_{x0}}+\sqrt{s_{x1}}\big)_pQ'_x(p)+\frac{j_{p_\eta}}{j_p}\tfrac12\big(\sqrt{s_{x0}}-\sqrt{s_{x1}}\big)_{p_\eta}Q'_x(p_\eta),
$$

  and $Q_y(p)$ alike with $p_\xi$, the values $f_p$ of the four integration points (resultants,
  strains $\mathsf B\mathbf d+\mathsf G\boldsymbol\alpha$, fibre stresses), each brought from its local
  frame to the element axes turned onto its tangent plane, give at grid i the value of the
  bilinear surface through them:

$$
f_i=\sum_p\tfrac14\,(1+3\,\xi_i\xi_p)(1+3\,\eta_i\eta_p)\,f_p .
$$

  The curvature along a direction in which the rotations vary linearly is constant over the
  element: the moment of a grid differs from the moment of the centre only by what the
  enhanced strains and the variation across that direction give, the linear part of the moment
  under a shear force being carried by the factors of section 7.
- **Differential stiffness** of the membrane forces $\mathbf S=(S_{11},S_{22},S_{12})$ that the reference surface
  carries in the preload, taken at each integration point p (an element in bending in its plane has no force at its
  centre, and its whole preload in their variation): with
  $G_a$ (3 × 24) the local gradient $\partial\mathbf U/\partial x_a$ of the translations of the
  reference surface (the part of L at ζ = 0 that multiplies the $\mathbf u_i$),

$$
K_\sigma=\mathsf T^{\mathsf T}\Big[\sum_pj_p\big(S_{11}^pG_1^{\mathsf T}G_1+S_{22}^pG_2^{\mathsf T}G_2+S_{12}^p(G_1^{\mathsf T}G_2+G_2^{\mathsf T}G_1)\big)\Big]\mathsf T .
$$

  $\mathbf S$ is the force conjugate to the in-plane gradient $L_0$ of the translations at ζ = 0, as the resultants
  $(\mathbf N,\mathbf M)$ of the preload (the thermal resultants removed) do their work through the strains of
  section 5, taken at the faces. The translations enter the face strains through the metric of the faces:
  $\boldsymbol\varepsilon^\pm=\operatorname{sym}(Q^\pm L_0)$ for the translations, with
  $Q^\pm_{\alpha c}=\sum_{k=\xi,\eta}(\mathbf e_\alpha\cdot\mathbf g^k(\pm1))(\mathbf g_k(0)\cdot\mathbf e_c)$. The work
  $\mathbf N\!:\!\delta\mathbf e_0+\mathbf M\!:\!\delta\boldsymbol\kappa=\sum_\pm\mathbf F^\pm\!:\!\delta\boldsymbol\varepsilon^\pm$,
  $\mathbf F^\pm=\mathbf N/2\pm\mathbf M/(2h)$ (tensors, h of section 5), gives

$$
\mathbf S=\operatorname{sym}\Big(\sum_\pm Q^{\pm\mathsf T}\mathbf F^\pm\Big).
$$

  Where the directors are the normal of a flat element, $Q^\pm=\mathbf I$ and $\mathbf S=\mathbf N$. Where they are
  shared on a curved surface, the faces are curved while the element stays flat: along a surface of radius R,
  $Q^\pm\approx1/(1\pm h/R)$ and $S=N-M/R$, the axial force of the element, in equilibrium with its nodal forces. An
  arc in bending carries a moment M with $M/R$ of the order of its axial force; with $\mathbf N$ in its place, the
  buckling factor of a strip bent over 1.5 rad was 6.7 times too high, and its prestressed modes did not fall
  (`wasm/test/cases/review-shells.mjs`).

## 13. Constants

| Constant | Value | Origin |
|---|---|---|
| 12 in $s_{x0}$, $s_{y0}$ | exact | A beam segment of length a under end loads has a linear moment and a constant shear force; its complementary energy gives the stiffness of the mean shear strain, $1/K=1/H+a^2/(12D)$. |
| 12 and $D^*_{11}/a^2$ in $s_{x1}$ | exact | The same relation on each line across the element, for a shear strain varying linearly. |
| $c_t$ | 99 | Tolerance. The twisting curvature measured with the rotations can be relieved by the linear part of the shear; a thin strip one element wide keeps $\mu/(1+\mu)$ of its torsional rigidity, $\mu=c_t+(D_{11}/D_{33})(b/a)^2$. $c_t=1/\epsilon-1$ with ε = 1 %. |
| $D^*_{kk}$ | — | Bending stiffness of a strip in cylindrical bending whose membrane force along the strip is zero. |
| $c_d$ | $10^{-6}k$, k = 100 by default ($c_d=10^{-4}$); no drilling term with $k\le0$ | A datum of the model. Stabilisation of the rotation about the normal; results are insensitive to it between 10⁻⁷ and 10⁻³. |
| $c_K$ | 10⁴ | Sections without transverse shear flexibility: shear flexibility below 10⁻⁴ of the bending one. |

## 14. Checks of an implementation

1. Six zero-energy modes and no other, on flat, tapered, skewed and warped elements;
   $K\boldsymbol\Phi=0$ for the six rigid motions to round-off. The eigenvalues of the stiffness of a warped
   element are the same whichever of its corners is given first.
2. Constant membrane, bending and coupled states are reproduced exactly on any mesh of
   flat elements (patch test), for any section.
3. A cantilever strip with ν = 0 under a tip force has the tip deflection
   $PL^3/(3EI)+PL/(GA_s)$ with any number of elements, one included.
4. A thin strip one element wide, without transverse shear flexibility, twisted by end
   torques: torsional rigidity $\mu/(1+\mu)$ times $Gbt^3/3$, μ of section 13.
5. Numerical values. Isotropic section, E = 1000, ν = 0.3, t = 0.05 at the four grids:
   $A=\frac{Et}{1-\nu^2}\begin{bmatrix}1&\nu&0\\\nu&1&0\\0&0&\frac{1-\nu}2\end{bmatrix}$,
   $B=0$, $D=\frac{t^2}{12}A$, $H=\frac56\frac{Et}{2(1+\nu)}\mathbf I$, $I_0=0.05$, $I_1=0$,
   $I_2=t^3/12$, φ = 0, d = 0, $c_d=4\cdot10^{-4}$ (k = 400, the value these check values were computed with: not
   the default of section 13), $c_t=99$, the directors the own normals of the element. The eighteen non-zero
   eigenvalues of the 24 × 24 stiffness and the trace of the consistent mass:

| Grids | Eigenvalues of K | trace M |
|---|---|---|
| (0, 0, 0), (1.2, 0, 0), (1.0, 0.9, 0), (−0.1, 0.8, 0) | 2.099463·10⁻⁴, 6.305329·10⁻⁴, 6.315727·10⁻⁴, 2.485962·10⁻³, 4.669159·10⁻³, 5.546885·10⁻³, 6.624600·10⁻³, 7.210094·10⁻³, 1.706078·10⁻², 1.015927·10⁻¹, 2.908098·10⁻¹, 3.286997·10⁻¹, 2.864322, 11.95446, 22.46793, 33.57019, 40.52063, 82.02336 | 6.567579·10⁻² |
| (0, 0, 0), (1.2, 0, 0), (1.0, 0.9, 0.1), (−0.1, 0.8, 0) | 2.107253·10⁻⁴, 6.341381·10⁻⁴, 6.352187·10⁻⁴, 2.497716·10⁻³, 4.687390·10⁻³, 5.421409·10⁻³, 7.279762·10⁻³, 8.967976·10⁻³, 1.706008·10⁻², 1.017664·10⁻¹, 2.899897·10⁻¹, 3.303940·10⁻¹, 2.877280, 11.99449, 22.46535, 33.60335, 40.46917, 81.86718 | 6.592780·10⁻² |

## 15. Literature

- S. Ahmad, B. M. Irons, O. C. Zienkiewicz, Analysis of thick and thin shell structures by
  curved finite elements, Int. J. Numer. Methods Eng. 2 (1970): shell kinematics with
  directors at the nodes.
- E. N. Dvorkin, K.-J. Bathe, A continuum mechanics based four-node shell element for
  general non-linear analysis, Eng. Comput. 1 (1984): transverse shear strains tied at the
  mid-sides.
- T. H. H. Pian, K. Sumihara, Rational approach for assumed stress finite elements, Int. J.
  Numer. Methods Eng. 20 (1984); J. C. Simo, M. S. Rifai, A class of mixed assumed strain
  methods and the method of incompatible modes, Int. J. Numer. Methods Eng. 29 (1990):
  five-parameter stress field and its enhanced-strain form.
- R. H. MacNeal, A simple quadrilateral shell element, Comput. Struct. 8 (1978): residual
  bending flexibility of the transverse shear.
- T. J. R. Hughes, F. Brezzi, On drilling degrees of freedom, Comput. Methods Appl. Mech.
  Eng. 72 (1989): rotation about the normal.
- E. Hinton, J. S. Campbell, Local and global smoothing of discontinuous finite element
  functions using a least squares method, Int. J. Numer. Methods Eng. 8 (1974); J. Barlow,
  Optimal stress locations in finite element models, Int. J. Numer. Methods Eng. 10 (1976):
  values at the grids from those of the 2 × 2 points.
- S. P. Timoshenko, J. M. Gere, Mechanics of Materials: beam with shear deformation.
