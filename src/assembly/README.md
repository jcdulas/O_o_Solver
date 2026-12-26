# `assembly`

From elements to systems: DOF sets, constraints, rigid elements, singularities, assembly, loads.

It may use `base`, `linalg`, `input`, `elements`.

Folders: `dofs/`, `constraints/`, `singularities/`, `assemble/`, `loads/`, `relief/`. Where to start reading: the
folders in that order, which is the order in which the pieces depend on one another.

## The g set and its reduction

- `dofs/DofMap`: the g set, six DOFs per grid point in its CD system and one per scalar point, numbered node-major as
  linalg's node blocks (grid row r, component c → 6·r + c − 1; scalar points after the grids). The CD-to-basic
  rotations and the positions come from the snapshot.
- `constraints/SpcSet`: the single-point constraints of a subcase — sg from Node PS, sb from the SinglePointConstr/SinglePointConstrList rows of the
  selected SinglePointConstr set and the EnforcedMotionConstr rows of the selected LoadCombination set (singlePointConstrTable of O_o_Model, SinglePointConstrUnion expanded), and the
  nonzero enforced values (EnforcedMotionConstr overrides the SinglePointConstr value of the same DOF). A selected set that no card defines
  is an error (`spc-unknown-set`).
- `constraints/MpcEquations`: the MultiPointConstr equations of the selected MultiPointConstr set (multiPointConstrTable, MultiPointConstrUnion expanded), first term
  dependent. A selected set that no card defines is an error (`mpc-unknown-set`).
- `constraints/RigidElementEquations`: the dependent DOFs of one rigid element as combinations of its other DOFs:
  RigidBodyMulti, RigidBodyStar, RigidBar by the rigid transfer from six independent DOFs, RigidRod by the extension equation, RigidInterpolation by the
  weighted least-squares fit (rotational weights scaled by Lc², REFC or UM dependent), its rows read over the faces of
  the solids of an element formulation that has unknowns there (`FormulationModel::readForcesOverFaces`). Other rigid
  cards are refused.
- `constraints/FastenerConstraints`: the six rows of each Fastener or Weld GA or GB that is a grid point of the model,
  dependent on the grid points its side is tied to (those under the footprint of the fastener, or those of the
  element it pierces) by the interpolation of `elements/fasteners/PiercingInterpolation`, with the rotation of the
  sheet the model asks for (`Parameter;FastenerSheetRotation`: the rotations of its grid points, the default, or the
  slopes of its translations) (the fastener elements
  condense their auxiliary points themselves; these rows recover a given GA or GB and pass what is attached to it to
  the shells; a point named by two fasteners is constrained once). Handed to RigidElimination as its last argument, built
  from `snapshot.fastenerPiercings()` when the snapshot has the table. A side that pierces a shell of an element
  formulation with entities reads the shells under its footprint over all their DOFs
  (`elements::resolveSideMotion`, FormulationModel::shellPointMotion).
- `constraints/GlueConstraints`: the glue equations of glued contact, the node-to-surface tie of the open-source
  solver CalculiX (G. Dhondt, CalculiX CrunchiX User's Manual 2.21, section 7.132 *TIE). The two surfaces come from
  O_o_Model's contactNodePairs taken with the reader's own rule (rule="components"): the grid points of each
  secondary surface near its primary surface and the faces of that surface, nothing else of the rows.
  `constraints/GlueSearch` projects every candidate point on the primary faces near it; a point is tied to the face
  whose nearest point is nearest when its orthogonal distance is within the position tolerance (the pair's
  ErrorHandling, else the default) and its projection within the face or no farther outside, parallel to it, than the
  default tolerance, 2.5 % of the typical element size (here the mean edge length of the primary faces). The distance is
  that between the surfaces of the shells on either side, their thicknesses and their offsets counted: those of the
  model given on a design point too (`input::ModelSnapshot::contactModel`), so that a design opens no contact.
  On the face of a solid the tie is u_s = R_sᵀ·Σ N_i·R_i·u_i on the translations, as in CalculiX. On the face of a shell the point
  follows the normal fibre of the shell (docs/shell-quad4-formulation.md, sections 3 and 8): u_s = R_sᵀ·(Σ N_i·R_i·u_i +
  θ_P × d), θ_P the rotation of the grid points about the axes of the face and that of the sheet in its plane about its
  normal, d the vector from the tied point to the glued point, so that a rigid motion gives no tie force whatever the
  gap between the mid-surfaces. Of an offset shell, the point tied is that of its middle surface, on its own fibre, so
  that an offset changes nothing of the joint (the rotations of the grid point in ClassicFormulation, the rotation
  FormulationModel::fibreRotationAt gives with a formulation that has its own unknowns); where another relation makes
  those rotations dependent, the slip that remains is warned (`glue-offset-secondary`). IGLUE 3 and 4 tie the rotations of the glued
  grid point to θ_P too (a single line of glued points then carries a moment); on the face of a solid they are warned.
  Grid points are never moved (CalculiX's ADJUST=NO; its default, moving them onto the face, is not done: the snapshot
  geometry is immutable), a gap kept on the face of a solid is warned. Exact elimination only (no penalty); the
  weights are those at the tied point within the face (`input/tables/FaceShapeFunctions`: linear or quadratic,
  quadrilateral or triangular faces, absent mid-side points; `clampToFace`). `constraints/GluedContactPairs` selects the pairs of the
  subcase's BCONTACT, refuses touching contact (IGLUE 0) and a model without the columns the glue reads
  (ContractError). A component an SinglePointConstr holds or another relation makes dependent keeps it (never a glue through an
  SinglePointConstr'd DOF); a point tied by an earlier pair keeps that tie, an equation closing a loop of glue equations is left
  out; each case is reported per pair, and so is a secondary surface much coarser than the primary one
  (`COARSE_SECONDARY_RATIO`), which holds it too far apart. A primary face of an element of a formulation with
  entities (`GlueContext::formulation`) gives the displacement of that element at the tied point over all its DOFs
  (FormulationModel::facePointMotion) instead of Σ N_i·R_i·u_i. With such a formulation the edges and the interiors of
  shells and the edges and faces of the skin of solids between tied grid points are tied over their extent: each of
  their unknowns is a function of the motion of the points of the edge or face (FormulationModel::boundaryTraces), made
  that function of the motion of the face under it (with IGLUE 3 and 4 the rotation of an edge of shells about
  itself too); these rows (`boundaryRow`) are relations of the formulation, which FormulationConstraints takes.
  They are most of the cost of a glue and depend on the surfaces alone, not on the supports: `constraints/GlueBoundaryRows`
  holds them for every unknown, made on the pool (`GlueBoundaryTies.cpp`) and kept by the index of the model
  (`GlueContext::index`), so that the constraint sets of a run share them, each taking the rows of its free unknowns.
  Handed to RigidElimination after the MPCs. With the model parameter GlueMethod = InterfaceLayer (the default in
  MixedHybridFormulation) there is no such row: the elements of the layer (`elements/glue`) hold the pairs, and this
  class reports them alone.
- `constraints/FormulationConstraints`: what an element formulation with unknowns outside the grid points adds to a
  constraint set (the mixed hybrid formulation, docs/mixed-hybrid-formulation-spec.md sections 5.4 to 5.6): its ties,
  the edges and faces that follow the grid components a relation of the model makes dependent (as they follow a
  support; an edge or a face between grid points of a glued contact follows the face under it instead, by the rows
  of `GlueConstraints::boundaryRow`), the observer relations of the rotations of shell grid points that something
  else uses, the excluded set of those nothing uses, and the tied rows of a rotation held or dependent at a grid
  point about what its edges do not take (`FormulationModel::takenRotationAxes`; the mean rotation of the shells
  written on one of their unknowns). Its relations name the independent DOFs of the model's relations, never their
  dependent ones. The supports along a direction that is no basic axis
  (`FormulationModel::supportRows`: a plane of symmetry in any orientation), and the rotation about the conormal of a
  shell edge held with its normal displacement free, are rows eliminated with the tied ones.
  `withFormulationSupports` adds the supports of the entity DOFs the formulation derives from an SPC set, each with
  the map that reports its reaction at the grid points. Handed to RigidElimination first.
- `constraints/DeterminateSupports`: the supports whose reaction the loads of their body alone give, which the
  formulation leaves at their grid points, and the loads that make these reactions act along the edges
  (`SpcSet::determinateSupports`; docs/mixed-hybrid-formulation-spec.md section 5.6).
- `dofs/EntityForceCarry`: the forces on the entity DOFs carried to the grid points of their entities with their
  resultant force and moment (the set of least norm), for the grid point force balance; a derived support takes its
  own map. The six rigid motions on the entity DOFs it reads are formed once for a DOF map and kept with it
  (`keptEntityRigidModes`).
- `constraints/RigidElimination`: Gm, u_m = Gm·u_n, from all of them, chains resolved in dependency order (a cycle and a
  DOF dependent twice are diagnostics); `expandToG`, `reduceToN` (loads by virtual work) and `computeMpcForces`
  (MPCFORCES: q_m = (K·u − P)_m, q_n = −Gmᵀ·q_m).
- `dofs/DofSets`: the exclusive set of every DOF (m, sb, sg, AutoSingularityConstr, o, r, b) and the combined sets under their
  usual names (g, n, s, f, a, l...), with the overlap rules; `withAutoSpc` after the singularity processor;
  `eliminationFlags` for linalg::DofSelection. `dofs/Uset` prints the UserDofSet table.
- `singularities/GridPointSingularities`: the grid point singularity processor (AutoSingularityConstr, PivotZeroThreshold, PrintSingularities) on the 3 × 3
  diagonal blocks of Knn handed over through `NodeDiagonalBlocks`, and the table of the singularities it found.
  `singularities/SmallSymmetricEigen`: cyclic Jacobi for the 3 × 3 blocks and the 6 × 6 RigidInterpolation normal matrix.

## Assembly and loads

- `assemble/ElementSet`: the element batches with a family in the registry (the others are refused by the run's
  support catalog), the element check of every family (with a pool, a long batch of a family is checked row by row by
  ranges on its threads: `ElementFamily::checkRows`).
- `assemble/ElementConnectivity`: the nodes each element couples, from the DOFs of its stiffness (the mass for a mass
  element): the groups of the node graph. It takes one pass over the element matrices because the connectivity
  columns O_o_Model gives do not cover the springs, Bushing and Bar2. The stiffness matrices it computes are kept for
  the assembly of Kgg in an `assemble/ElementMatrixStore` within a share of the budget (on a 1 M DOF plate model,
  setup and assembly went from 1.57 s to 1.2 s), dropped beyond it (the assembly then computes them again). The
  solutions that assemble Kgg right after the pass ask for the store: statics and normal modes. Where no store keeps
  the stiffness (the planner of a condensation), a family that lists the DOFs of its elements without their matrices
  is asked for them alone (`ElementFamily::appendStiffnessDofs`: the shells of the mixed hybrid formulation).
- `assemble/StiffnessAssembler`, `assemble/MassAssembler`: Kgg and Mgg through linalg's `SparseAssembler`
  (ElementDof → NodeDof); the mass lumped or coupled (Parameter CoupledMass), times Parameter WeightToMass once assembled, with the
  non-structural mass of an NonStructMass set (`assemble/NonStructuralMassShares`: NonStructMass and NonStructMassList per unit length or area;
  NonStructMassLumped and NonStructMassLumpedList refused). `assemble/ParamLookup` reads the PARAMs: a value that is not what a PARAM expects stops the run (`bad-param`).
- `constraints/MsetCouplings`: the node couplings the m-set elimination adds (each element group touching a dependent
  point, extended with the points of its Gm rows; each dependent point with its Gm points), so that Kgg and Knn share
  one pattern. `constraints/MsetElimination`: Knn = K̄nn + K̄nm·Gm + Gmᵀ·K̄mn + Gmᵀ·K̄mm·Gm on the block structure,
  in place, by the products of `constraints/MsetProducts` (one node with dependent DOFs at a time, on the thread pool,
  the same bits for any number of threads): Knn is written over Kgg (the terms read are in the columns of the
  dependent DOFs, the terms written are of two independent DOFs, so the sums are those of a reduction into a copy).
  What reads Kgg afterwards reads Knn with the blocks the elimination changed, saved before it (`reduceSaving`,
  linalg's `SavedBlocks` and `OriginalMatrix`): the forces of constraint keep their bits, and no second matrix is
  held.
- `singularities/NodeDiagonalBlockSet`: the 3 × 3 blocks of Knn for `GridPointSingularities`.
- `loads/LoadVectorBuilder`: Pg of a load set from loadsTable (PointForceLoad, PointForceLoadAlongLine, PointForceLoadNormal, PointMomentLoad, PointMomentLoadAlongLine, PointMomentLoadNormal in
  basic turned into CD; ScalarPointLoad; GravityLoad as Mgg·r), pressureTable (ShellPressureLoad, FacePressureLoad through the pressure facet; PointsPressureLoad on the
  face of its grid points: a triangle's P·A·n in thirds, a quadrilateral as two sets of overlapping triangles at half
  the pressure each) and lineLoadsTable (BeamDistributedLoad through the line-load facet); everything else is a diagnostic.
  `lineLoadsOf` gives the BeamDistributedLoad of a load set per batch, grouped by element, for the recovery under line loads.
  The forces of a load set at both grid points of an edge of the outline of the shells of a formulation with
  entities are read as a traction along the edge (`edgeForcesOf`, `elements::FormulationModel::readForcesAlongEdges`;
  docs/mixed-hybrid-formulation-spec.md section 7): their rows give no force at their grid point, and the loads of
  the traction, on the grid points and on the DOFs of the edges, take their place with the same resultant.
  `checkThermalLoads` and `addThermalLoads` add the thermal loads of every family under the temperatures of a subcase.
- `loads/TemperatureField`: the temperatures of a TEMPERATURE(LOAD) set and of the TEMPERATURE(INITIAL) set from
  temperatureTable (NodeTemperatureLoad per grid point, the DefaultTemperatureLoad default, PlateTemperatureLoad and LineElemTemperatureLoad per element), and the element
  deformations of a AxialDeformationLoad set from the deform table (the initial strains of a subcase, a AxialDeformationLoad with or without
  temperatures), as the element facets read them (`elements::ElementTemperatures`); `LoadVectorBuilder::
  checkThermalLoads` refuses a AxialDeformationLoad on an element that is not a Rod2, Rod2InlineSection, Tube2, Bar2 or Beam2.

## Loads by family, the load basis, inertia relief

- `loads/LoadFamily`: concentrated, distributed, inertial, thermal, enforced. `LoadVectorBuilder::addFamilyLoads`
  makes the vector of one family of a load set; `concentratedEntries` and `distributedValues` give the compact values
  of the rank test (the loaded DOFs; the card values of the pressures and line loads, with their written precision
  when asked). `loads/LoadSetIndex` finds the rows of a set by binary search and the text columns are read once: a
  deck of thousands of load sets was quadratic without them. `checkLoads` reports every problem of a set without
  assembling it (a case of a combination is never assembled on its own).
- `loads/InertialLoads`: GravityLoad, AccelFieldLoad, AccelNodeLoad, RotationalForceLoad (METHOD 1) as Mgg times a rigid acceleration field, from
  inertialLoadsTable or the GravityLoad rows of loadsTable. `addAccelerations` (and
  `LoadVectorBuilder::addInertialAccelerations`) gives the field itself, Σ factor·a of the rows of a set: the design
  sensitivities form the inertial loads of a mass derivative element by element from it.
- `loads/CompactLoadMatrix`, `loads/LoadBasis`: the smallest exact basis of a family (load sets as written, loaded DOFs,
  rank at round-off by column-pivoted Householder QR, the cases), every case reconstructed and checked against
  LOAD_BASIS_RESIDUAL_LIMIT (the written-precision tolerance: within the written precision of each value, root mean square), a case
  that fails joining the basis; the constants LOAD_RANK_TOLERANCE, LOAD_BASIS_RESIDUAL_LIMIT,
  WRITTEN_PRECISION_CHECK_CASES are justified in LoadBasis.hpp. When the cases are the smallest candidate and number
  RANK_CERTIFICATE_MIN_CASES or more, a full-rank certificate (`linalg::FullRankCertificate`, the unpivoted blocked QR
  of the scaled cases, σ_min ≥ 1/‖R⁻¹‖_F) may prove that the pivoted QR would take every case, which then does not
  run (the proof and its margins in LoadBasis.hpp); the reconstruction check runs over the cases in parallel (each case
  alone, the same bits). `loads/FieldPrecision`: half a unit of the last written digit from the written numeric precision
  O_o_Model gives for the load cards (the finest precision of the cards of a load set and type, a LoadCombination set taking those
  of the sets it combines).
- `relief/RigidBodyModes` (D of the grid point weight generator), `relief/GridPointWeight` (Parameter WeightReferenceNode: MO, S, the
  masses and centres of gravity, I(S) with the products of inertia printed as +Σ m·x·y, the opposite sign of the
  tensor terms of MO, I(Q) and Q from one cyclic sweep of Jacobi rotations of positive tangent over the tensor, the
  order and orientation of the axes of the table), `relief/InertiaRelief` (FreeBodySupport, FreeBodySupportSet from dofSetsTable; Parameter InertiaRelief −1 with the
  support modes of the stiffness, −2 with the supports `chooseAutomaticSupports` picks and the rigid motion removed in
  the mass metric).

## How a static solve uses them

```
DofMap dofMap(snapshot.nodes(), snapshotIndex.points());
SpcSet spc = SpcSet::forSubcase(&snapshot.constraints(), snapshot.subcases(), dofMap, subcase, budget, sink);
MpcEquations mpc(&snapshot.constraints(), dofMap, snapshot.subcases().selectedSet(subcase, "mpc"), budget, sink);
FastenerConstraints fasteners(snapshot.hasTable(TableRole::FastenerPiercings) ? &snapshot.fastenerPiercings() : nullptr,
                              dofMap, budget, sink);
GlueConstraints glue(snapshot, subcaseContact, subcase, dofMap,
                     {&snapshot.rigidElements(), &mpc, &fasteners, spc.sbDofs(), spc.sgDofs()}, budget, sink);
RigidElimination gm(&snapshot.rigidElements(), &mpc, dofMap, budget, sink, &fasteners, &glue);
DofSets sets(dofMap, {gm.mDofs(), spc.sbDofs(), spc.sgDofs(), {}, {}}, budget, sink);
//  stop if sink.hasErrors()
//  NodeGraph from ElementConnectivity + MsetCouplings; Kgg (StiffnessAssembler); Knn (MsetElimination);
//  its diagonal node blocks (NodeDiagonalBlockSet)
GridPointSingularities singularities(dofMap, sets, blocks, SingularityOptions::fromParams(params, subcase, sink),
                                     budget, sink);
DofSets solveSets = sets.withAutoSpc(singularities.autoSpcDofs());
//  DofSelection from dofMap.nodeDofCounts() and solveSets.eliminationFlags(DofSet::F); factorise Kff
//  (solutions::FsetSolver does these two)
//  loads: Pg (LoadVectorBuilder) → gm.reduceToN(Pg); enforced values: Pf −= Kfs·us (spc.enforcedDisplacements())
//  solve, then u_s = enforced values, gm.expandToG(ug)
//  gm.computeMpcForces(Kgg·ug, Pg, qMpc); SinglePointConstr forces q_s = (Kgg·ug − Pg − qMpc)_s
```

`solutions/sol101/StaticSolution.cpp` is this sequence.

## Rules of the input format this module applies

These rules are stated in the code where they are applied and tested on hand-made and analytic cases:

- EnforcedMotionConstr DOFs join the s set, and an EnforcedMotionConstr value overrides the SinglePointConstr value of the same DOF. An EnforcedMotionConstr whose DOF is not in the
  subcase's SinglePointConstr set still makes that DOF a member of the s set; whether such an EnforcedMotionConstr should rather be ignored is an
  open question.
- An SinglePointConstr on a Node PS component is accepted (the DOF stays in sg); an SinglePointConstr on a dependent DOF is an error.
- AutoSingularityConstr tests the free components only (not m, not s), so the PS components are never listed as singular.
- A free component with no stiffness at all (a diagonal term of exactly zero) is held whatever AutoSingularityConstr
  says, with the warning `degree-of-freedom-without-stiffness`: it is absent from the structure, not a mechanism of
  it. With the parameter off, only the weak components that are not empty are left to the factorisation.
- The singular directions are removed by constraining the components maximising |det V_C|; "aligned" when that
  determinant is at least cos 1°.
- A scalar point is singular when its diagonal is at most PivotZeroThreshold times the largest diagonal term.
- AutoSingularityConstr DOFs are printed in sb, the NEW UserDofSet union as "S".
- The RigidInterpolation rotational weights are WTi·Lc², Lc the mean distance of the independent grid points to the reference point.
- The UserDofSet table layout is this project's own.
- GravityLoad is Mgg·r with r the rigid translation by the acceleration, WeightToMass applied to Mgg.
- A blank BeamDistributedLoad P2 is taken as P1, as O_o_Model gives it, also when X2 is given (a uniform load from X1
  to X2); a null `p2` of a table built by hand is read as P1 too.
- A set a subcase selects must be defined by a card: an SPC set without a row of a constraint card in
  singlePointConstrTable (`spc-unknown-set`, SpcSet), an MPC set without a row in multiPointConstrTable
  (`mpc-unknown-set`, MpcEquations), a TEMPERATURE(LOAD) or TEMPERATURE(INITIAL) set without a row in temperatureTable
  (`load-unknown-set`, TemperatureField) and a LOAD set without a row in any table that can carry it (loadsTable,
  pressureTable, lineLoadsTable, inertialLoadsTable, temperatureTable, an EnforcedMotionConstr of
  singlePointConstrTable: `load-unknown-set`, LoadVectorBuilder) are errors, as is a set a LoadCombination combines that
  no card defines: a mistyped ID would otherwise hold, tie or load nothing without a word. A snapshot taken without
  the table of a kind of set is not checked for it. Each model of a run with superelements defines the sets its
  subcases select in its own Bulk Data.
- A FacePressureLoad written as a line load (its surfaceOrLine word is Line: a load per unit length along the edges of
  the element) is refused (`load-unsupported`), never applied as a pressure; a pressureTable without the column is
  read as pressures on faces.
- The thermal expansion of a rigid element (rigidElementsTable's optional `alpha`) is a displacement of its dependent
  DOFs, `u_m = Gm·u_n + u0` (`constraints/RigidExpansion`): the growth along the arms of the element, carried through
  the chains, the relations of the element formulation included (`FormulationRelations::growthTerms`: an edge of shells
  between two points of a star). Linear statics on the full path adds it (`sol101/StaticSolution`: the n set takes the
  loads less `Gmᵀ·Kgg·u0`). The condensed path and the trim take it as a load `−K·u0` and a displacement `u0` to add to
  the solution (`constraints/RigidGrowth`, one per load case), so that the reactions are the same; the units whose points
  it moves are recovered. The derivatives of a design point need nothing more, `−∂K/∂v·u` on the whole displacement, but
  for a shape that changes the arms of an element that expands, which is refused, and the compliance, whose adjoint is
  not the displacement. With superelements, external units or a load basis handed over, such an element under a thermal
  load is an error (`rigid-expansion-unsupported`, LoadVectorBuilder::checkThermalLoads).
- A non-structural mass on a property reaches the elements whose property card is the one the card names
  (nonStructMassTable's optional `propertyType` against the `propType` of the element batches); a table without the
  column reaches every element of the property ID.

## Differential stiffness

`assemble/DifferentialStiffnessAssembler`: K_d of the g set under a preload, from the facet
`ElementFamily::computeDifferentialStiffness` of every batch with stiffness (the inert types add nothing), assembled on
the pattern of K in the order of the stiffness assembly; `check()` reports the element types without the facet.
`assemble/PreloadState` is the state it comes from: the displacements, the temperatures and the pressures that follow
their surface, whose load stiffness (`ElementFamily::computeFollowerStiffness`) is added element by element, as is that of
the centrifugal forces of a rotation, from the mass of the elements (`computeCentrifugalStiffness`).
The mass of an eigenvalue solution is `MassAssembler` on the pattern of K (its structural zeros kept), reduced to the n
set by `MsetElimination::reduce` as K is.
