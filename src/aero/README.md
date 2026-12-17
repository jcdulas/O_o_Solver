# `aero`

Aerodynamics of the static aeroelastic solution (SOL 144): boxes, doublet-lattice at zero frequency below Mach 1 and
panels of constant pressure above, splines, trim.

It may use `base`, `linalg`, `input`, `elements`, `assembly`, `reduction`. The trim solution itself is
`solutions/sol144/TrimSolution`, one layer up, because it needs the structural solver.

Folders: `geometry/`, `dlm/`, `supersonic/`, `splines/`, `trim/`, `divergence/`, `outputs/`. Where to start reading:
the folders in that order, which is the order in which the pieces depend on one another.

## `geometry/`

- `AeroReference`: the AeroStaticParams (ACSID, RCSID, REFC, REFB, REFS, SYMXZ, SYMXY) read from O_o_Model's
  `aeroReferenceTable`, with the frames of ACSID and RCSID from `coordsTable`.
- `AeroBodies`: the slender bodies (AeroBody, AeroBodyProp): axis, slender elements, half-widths, directions of
  motion, and the interference tube (its elements, their radius and their angles). `AeroBoxes` gives each of their
  degrees of freedom, slender then interference, a box of its own after the lifting boxes.
- `AeroBoxes`: the boxes of the AeroLiftingPanel panels (`aeroBoxesTable`) in the aerodynamic frame: the quarter-chord line
  (the doublet line, at k = 0 the bound vortex) oriented along n × x, the control point at three quarters of the
  chord at mid span, the force point at the middle of the quarter-chord line, with the interference group of the
  panel (boxes and bodies of different groups do not act on each other), and its four corners. Laid out for the
  supersonic regime (`FlowRegime`, from a Mach number; a run with both regimes lays the boxes out twice), a box
  has its control point at 95 % of its chord at mid span and its force point at its center, and its sides must be
  along the flow.
  Other panels (AeroMachBoxPanel, AeroStripPanel and AeroPistonPanel) are refused. `projectedAreaOf` gives the area of a slender
  element seen along its motion, on which a pressure given on it acts.
- `PlaneMirrors`: the mirrors of the symmetry keys (about the xz plane, the xy plane, both) and what each does to a
  point, a velocity or a force; the lattice, the panels and the bodies take their images from it.

## `dlm/`

- `BodyInterference`: the effect of the lifting surfaces on the bodies of their interference group, by the method
  of images (Giesing, Kalman and Rodden; Lennertz): the image of the horseshoe of a box in the tube of a body (a
  horseshoe in a circle; horseshoes and lines of doublets in an ellipse), the points where the mean flow through an
  interference element is read, and the loads the images and the doublets of the interference elements give the
  bodies, as terms of the force map.
- `EllipseImage`: the plane image of the two legs of a horseshoe in an ellipse, by the map of Joukowski: image
  vortices at points of the section, doublets on a contour around the foci, and the points of the force on the
  image.
- `SlenderBodyTheory`: the steady slender body theory beside the lattice (Munk; Giesing, Kalman and Rodden): the
  doublet strength of a slender element from its normalwash, the velocity the doublets of a section induce at a box
  (one line on the axis of a circle, lines between the foci of an ellipse), and the forces of the elements as terms
  of the force map (`ForceWeighting`).
- `DoubletLatticeSteady`: the normalwash factors D at k = 0, the horseshoe vortex of the vortex-lattice method with
  the Prandtl-Glauert stretch and the images of the symmetry keys; `solvePressures` on `linalg::DenseLu`.

## `supersonic/`

- `ConstantPressurePanels`: the normalwash factors D above Mach 1, by panels of constant pressure (Carmichael and
  Woodward, NASA TN D-3685; Woodward, NASA CR-2228): a box is the region behind its leading edge less the region
  behind its trailing edge, and the velocity of the region behind an edge has closed forms, in the plane of the panel
  and off it, derived in the header from the supersonic vortex; the images of the symmetry keys and the interference
  groups as in the lattice. `steadyNormalwashFactors` gives the factors of the boxes by the method of their regime,
  the doublet lattice or these panels: it is what the trim, the divergence and the rigid derivatives call. The
  potential of a panel (the same integrals as its velocity) and its sums over points of the tubes of the bodies.
- `SupersonicLineDoublets`: the flow and the potential of a line of doublets along the stream whose strength varies
  as a spline of degree 2 (closed form behind the Mach cone of each knot), the splines of the elements of a body and
  the rise of a strength over a chord.
- `InterferenceSheet`: the sheet of sources on the wall of an interference element above Mach 1, its plane densities
  for the section, its flow and its potential.
- `SupersonicBodies`: the slender bodies beside the panels, with the elements and the unknowns of the lattice: the
  image of a box in a tube as panels of constant pressure (and lines of doublets in an ellipse; a swept box by the
  mean circulation of its two sides, a tapered one by strips along its span), the columns of the slender and of the
  interference elements, the equation of an interference element, and the loads of the bodies by the pressure on
  their tubes (`forceTerms`); the header gives what was measured against the linearised flow, about circular and
  elliptic sections, and the limits.

## `splines/`

- `SurfaceSpline`: the infinite plate spline (Harder & Desmarais) of AeroSurfaceSpline and AeroSurfaceSplineBoxList (METH IPS, TPS), and
  the radial interpolation of AeroSurfaceSplineBoxList with a Wendland function of compact support (WendlandFunction0, WendlandFunction2), with the
  attachment flexibility DZ.
- `FinitePlateSpline`: the finite plate spline (method FiniteSurfaceSpline, after Appa 1989): a mesh of bicubic Hermite rectangles
  (Bogner-Fox-Schmit) over the points and the boxes, of least bending energy through the points.
- `BeamSpline`: the beam spline of AeroBeamSpline and AeroBeamSplineBoxList (deflection, slopes when DTHX ≥ 0, twist when DTHY ≥ 0, DTOR).
- `RadialBeamSpline`: the radial interpolation of AeroBeamSplineBoxList (method RigidSurfaceSpline): the deflection and the
  twist of the beam spline interpolated with the Wendland function of the card along the axis, the slopes as Hermite
  data with WendlandFunction2.
- `SplineMatrix`: the splines of a model from `splinesTable`, `splineNodes` and the AeroBeamSpline, AeroBeamSplineBoxList and AeroBoxList
  card tables: the plunge and slope of each box at its center from the motions of the grid points (GKA), and the box
  forces given back to the grid points by the transpose. An AeroSplineEquation (one component of a box from components
  of grid points) and an AeroRigidSpline (the rigid body six components hold) fill their rows themselves, from their
  card tables. AeroFiniteSurfaceSpline, AeroFiniteBeamSpline and AeroUserSpline are refused.
  The CID of a beam spline is a rectangular system (its y axis is the axis of the spline): a cylindrical or spherical
  one is refused, as for the aerodynamic and reference systems and the hinge lines.

## `trim/`

- `TrimVariables`: the normalwash of a unit value of AngleOfAttack, SideSlip, RollRate, PitchRate, YawRate and of each AeroControlSurface (linear
  downwash; the boxes of a second component turn about the hinge line of its own system), and the limits of each
  control surface, its position limits at a dynamic pressure from the TableDynamic of TQLLIM and TQULIM.
- `RigidStabilityDerivatives`: the rigid, unsplined stability and control derivatives of the trim listing, in the
  reference frame.
- `TrimCase`: the trim case of a subcase from `aeroTrimCasesTable` (Mach, Q, AEQR, the variables and their states) and
  the AeroTrimLink of its linked variables (u_D + Σ C_i·u_i = 0, given by the caller with the tables).
- `TrimSystem`: the trim, the equilibrium of the supported motions solved for the free variables: every variable is
  first written with the free ones (fixed values, links, the lines of the schedules on one range of the angle of
  attack), then the square system is solved, or, with more free variables than equations, the quadratic program of
  the least weighted deflections within the position and hinge moment limits (`linalg::QuadraticProgram`).
- `ForceWeighting`: the loads of the boxes at their centers (the k set: a force and the moment that works in the slope, two a
  box) from the forces at their force points, weighted by W_kk; their resultant. `weightedMap` gives W·B, the map B
  of the forces of the bodies weighted.
- `ControlSchedules`: the AeroControlSchedule cards of a subcase's set and their AeroFactorList, a table of deflections
  over the angle of attack and the Mach number, brought to one Mach number for `TrimSystem`.
- `UserVectors`: the AeroDownwash, AeroPressureVector and AeroForceVector cards with their AeroControlVector, read
  linearly: the effect of a unit of the one variable the control vector names.
- `ReferenceCoefficients`: the six coefficients of a resultant about the RCSID origin, the images of a half model
  added (shared with the rigid derivatives).
- `TrimCorrections`: the direct matrix input of a trim: the DownwashMatrix and AeroPressureMatrix in effect of
  O_o_Model's `directMatricesTable` applied to the boxes, a DirectMatrix by the positions of the j set and a
  DirectMatrixAeroJ by box ID and component (3, or 2 for an element of a body that moves along y), one column for
  every subcase. DownwashMatrix is a normalwash added to the downwash of the trim variables; AeroPressureMatrix is a
  set of pressure coefficients used as they are, on a slender element of a body over its projected area
  (`scaleOnBodies`). A AeroWeightingMatrix or AeroWeightingFactor gives the terms of the weighting of the theoretical
  forces (`ForceWeighting`) on the boxes and the slender elements, by position for a DirectMatrix and by box ID and
  component (3 or 5; 2 or 6 along y) for a DirectMatrixAeroK; the refusals are named. `boxVector` reads any named
  matrix of the j set, for the user vectors.
  `solutions::TrimSolution` solves these corrections as a fixed trim variable (an intercept term).

## `divergence/`

- `DivergenceCase`: the AeroDivergence card a subcase selects (the Mach numbers, the number of roots).
- `DivergenceSystem`: the lowest divergence dynamic pressures of a restrained structure at one Mach number, the
  reciprocals of the largest positive real eigenvalues of D⁻¹·E (`linalg::ArnoldiEigenSolver`).

## `outputs/`

- `HingeMoments`: the hinge moments of the AeroControlSurface about their hinge lines (each component of a surface
  about its own), of the weighted loads at the centers of the boxes when the model weights the theoretical forces.

The monitor points are `output/monitors/MonitorPoint1` (MonitorIntegratedLoad, plus the whole-vehicle and hinge
moment points, of the boxes and of the grid points of AeroControlSurfaceNodes), `output/monitors/MonitorPoint3`
(MonitorNodeForceSum, on the cut loads of `output/sections/CutLoads`), `output/monitors/MonitorDisplacementPoint`
(MonitorDisplacement, on the boxes through their plunge and slope) and `output/monitors/ChordStripCoefficients`
(MonitorChordNormalCoeffs).
