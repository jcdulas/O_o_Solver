# `solutions`

The drivers of SOL 101, 103, 105 and 144, on the full path and (SOL 101, 103, 105) on the condensed path.

This is the top layer: it may use `base`, `linalg`, `input`, `elements`, `assembly`, `reduction`, `aero`, `output`.

Folders: `common/`, `sol101/`, `sol103/`, `sol105/`, `sol144/`, `superelements/`. Where to start reading:
`sol101/StaticSolution`, then the sections below in order.

## The static solution

- `sol101/StaticSolution`: SOL 101 on the full model, from a `ModelSnapshot` to `output::ResultArrays`. Its class
  comment lists the steps; `src/assembly/README.md` ("How a static solve uses them") the assembly pieces it calls.
  Subcases are grouped by constraint set (same MultiPointConstr set and same constrained DOFs, EnforcedMotionConstr included): one assembly and one
  factorisation per group, all the subcases of a group solved at once. A deck without SUBCASE is solved as subcase 1
  (O_o_Model gives its selections as the global section, subcase 0). A subcase with TEMPERATURE(LOAD) or AxialDeformationLoad
  gathers its initial strains (`assembly::TemperatureField`, with TEMPERATURE(INITIAL) when given and the element
  deformations of its AxialDeformationLoad; `sol101/StaticSubcases`: `initialStrainsOf`, one field per `InitialStrainKey`), adds the
  elements' thermal and deformation loads to Pg (so that the SinglePointConstr forces balance them) and hands them to the recovery
  (σ = E (ε − α ΔT − D/L)). After the solve, each subcase gives its element stresses, strains and forces
  (`output::ElementResultBuilder`), and the ply tables of the laminates.
- `sol101/StaticSubcases` (SUBCASE and SUBCOM rows, the SUBSEQ coefficients from subcasesTable; SYM, SYMCOM, REPCASE
  refused), `sol101/StaticLoadCases` (the compact load matrices of the cases of one constraint set per family, the
  elementary load sets of the LoadCombination combinations from loadsTable's source_sid and scale, the basis of each family, the
  basis vectors made on demand). The PARAMs read in addition: InertiaRelief (inertia relief), WeightReferenceNode (grid point weight
  generator, and the reference point of the resultants). Element results are recovered case by case from the combined
  displacements (see output/arrays/ResultCombination.hpp): the non-linear columns stay exact without a per-family rule,
  and for more than a few tens of basis vectors a recovery costs no more than a combination.
- With Parameter DofSetPrint >= 0 the static solution keeps the UserDofSet table of each constraint set (`StaticResults::usetTables`: the sets G, M, S, F, R, L;
  DofSetPrintSelection is not read). That table and the grid point weight generator (Parameter WeightReferenceNode)
  are made on the full path, from its DOF sets and its mass: on the condensed path an information
  diagnostic `output-not-produced` says that they are not.
- `StaticOptions::appliedLoads` (loads the caller adds to one case) is taken on the full path only: refused
  (`std::invalid_argument`) with a condensation plan that condenses a unit.
- `common/FsetSolver`: the ordering, symbolic analysis, l-set numbering (the f set without the r set of FreeBodySupport),
  and positive definite factorisation of Knn (MaxDiagonalRatio, SingularityBailOut), read in its node blocks front by
  front (`linalg::BlockFrontSource`: no scalar copy of the stiffness is made), and the solves; reusable by every
  sequence that factorises Kff.
- `common/RunCatalog`: the support catalog of a static run (the element registry, the constraint, load and rigid
  cards the assembly applies), and the cards a static run ignores with a warning (damping, frequency-dependent
  properties, thermal-only materials, plot elements, eigenvalue methods, and the tables of one variable, which act
  only through the cards that name them; `checkStaticSupport`). With control surfaces in the model, a static
  aeroelastic analysis refuses the dynamic tables: they may give deflection limits it does not follow. An
  unsupported card stops the run before any computation (`UnsupportedCardError`); the problems found by the element
  check, the constraint and load builders stop it with every diagnostic listed (`SolverError`).
- `common/MaterialTemperatures`: the temperature-dependent isotropic materials (IsoMatTemperature and its tables
  TableMaterial to 4), evaluated at the temperature of the materials of the subcases (TEMPERATURE(MATERIAL), else
  TEMPERATURE(LOAD) in linear statics), before any analysis of `api::runAnalysis`. One temperature for the model is laid
  over the materials of the snapshot (`input::ColumnOverlay`); several give the snapshot an
  `input::MaterialTemperatureField`, through which `elements::resolveIsotropicMaterial` reads the constants of each
  element at the mean temperature of its grid points (the units of a condensation are then not kept in its cache).
- `common/AutomaticSupports`: the force taken by the automatic constraint of singular components, with the warning
  `automatic-support-loaded` of a load that acts on nothing or on a component that should have moved.
- `common/ProgressMonitor`: the stages ("connectivity", "assembly", "factorisation", "solve", "recovery") polled by
  the calling thread, which may report the progress and cancel the analysis.

The PARAMs read (through the typed Parameter table, defaults when absent): AutoSingularityConstr, PivotZeroThreshold, PrintSingularities (singularities),
MaxDiagonalRatio, SingularityBailOut (factorisation), CoupledMass, WeightToMass (mass, for GravityLoad), DofSetPrint (the UserDofSet table). The effective `NonStructMassSelection` of each subcase selects added mass from `nonStructMassTable`
for full statics, for the mass of a real eigenvalue analysis and for the preload of a buckling analysis
(full path); different selections have separate mass matrices and load bases, and separate eigenvalue solves. See
[static input checks and added mass](../../docs/static-inputs.md) for supported kinds and explicit restrictions.

## Pre-flight check and mechanism shapes

- `common/FullPathMemory`: the memory the full path of an analysis needs, estimated before any matrix exists from the
  planner's symbolic analysis of the whole model (`CondensationPlanner::fullPathEstimate`, which counts the DOFs an
  element stiffens): the model, the matrices in node blocks (with the diagonal of the mass, or its few terms that are
  not zero, which the products of normal modes read), the factor and the fronts of one thread, the Lanczos basis, the
  vectors of the load cases and the result tables, summed with a margin. It is the smallest budget the run passes in;
  `api::estimateRun` gives it beside the memory plan of the condensed path (`CondensedStage::MemoryPlan`), and the
  automatic choice of the path of a static analysis reads the same figure (`common/PathChoice`).
  [docs/memory-estimate.md](../../docs/memory-estimate.md) compares it with the smallest budgets measured.
- `common/MechanismShapes`: the zero-energy shapes of a stiffness that cannot be factorised (a failed ratio test or a
  zero pivot): shifted subspace inverse iteration on the factor of K + 1e-14·diag(K) kept despite its failed pivots,
  then a Rayleigh-Ritz projection that keeps the vectors of energy ratio below 1/MaxDiagonalRatio. The static solution attaches
  them to its SingularityError (`mechanisms()`), from which the caller can make a result table.
- `common/StabilisationEnergy`: the warning `stabilisation-carries-load`. The drilling term of the ShellQuad4,
  ShellTria3, ShellQuad8 and ShellTria6 is a stabilisation (PARAM ShellDrillingStiffness), which holds next to nothing
  of the strain energy of a sound model. After each static subcase (on the condensed path, when every unit is
  recovered: the check reads the displacements of every element) and each mode of the full path, the sum of the
  elements' stabilisation energies (`ElementFamily::computeStabilisationEnergies`, computed on the pool by ranges of
  elements and summed in element order) is compared with the strain
  energy (½ u·(p + q) of the applied loads and support forces; ½ s² λ of a mode): above 1 % the run names the
  subcase or the mode, the share and the elements that hold the most. It means that a moment about the normal of a
  shell reaches a single grid point (a bar attached at one grid point, a rigid element with its rotations on one grid
  point, a moment load, a point inertia), where the result depends on the factor and on the size of the elements.
  Not made for a case with temperatures (its loads are not all in p), with the element formulation that has
  unknowns outside the grid points, nor on the condensed and buckling paths.

## The eigenvalue solutions

- `common/AnalysisModel` and `common/ConstrainedSystem`: the steps of every solution before its factorisation: the
  support check of the analysis (`RunCatalog::checkSupport` with `AnalysisKind`: SOL 103 reads LanczosEigenMethod and RealEigenMethod, SOL 105
  LanczosEigenMethod and BucklingEigenMethod), the element check, the DOF map, the connectivity; per constraint set Gm, the sets, the pattern, Kgg,
  Knn, AutoSingularityConstr, and `reduce()` for the other g-set matrices on the pattern (the mass, the differential stiffness).
  One matrix holds the stiffness: Knn is written over Kgg and the blocks the elimination changes are saved before it,
  so `knn()` is the matrix and `kgg()` reads it with the saved blocks (`linalg::OriginalMatrix`, the bits of the
  assembled Kgg); `reduce()` works in place too, and `reduceSaving()` keeps the changed blocks of a matrix that is
  read on the g set afterwards (the mass of normal modes, for the inertia forces of the recovery).
  The static solution uses them too, with the same bits: it adds the checks of its subcases and output plans and its
  output volume estimate to the model (`AnalysisModelOptions`; `expectsElementRecovery` tells the model of an element
  formulation whether a result of the elements will be read), the r set of FreeBodySupport or the supports of Parameter
  InertiaRelief = −2 and the element matrices kept by the connectivity pass to the constraint set
  (`ConstrainedSystemOptions`). `common/RunChecks` (`stopOnErrors`, `reportSupport`) is shared by all.
- `common/FactorisedSet`: a constraint set of a static run kept with its factor (`StaticOptions::keepsSystems`,
  `StaticResults::systems`): the DOF map, Gm, the solved sets, Kgg (the stiffness and its saved blocks) and the l-set
  factor, shared with the parts of the run, budgeted until the results are dropped. The static sensitivities of a
  design point solve on it (`design/sensitivity/SensitivitySystem`): `DesignProblem::evaluateStatics` asks for it when
  gradients are wanted, and `gradients()` then makes no factorisation.
- `common/FsetOrdering`: the ordering, the symbolic factor and the equation numbering of a DOF set, shared by
  `FsetSolver` (the static factorisation) and the pencils of the eigenvalue solutions (one symbolic factor for K and
  for every shift).
- `common/StructureCache`: what depends only on the node graph and the solved sets kept between the analyses of one
  model (the caller holds one, its `DesignProblem`s use it): the sparse pattern (keyed by the graph and the node DOF
  counts), the `FsetOrdering` and the `SolvePlan` of its first positive definite factorisation (keyed besides by the
  elimination flags of every DOF, the grid positions and the ordering method), all compared exactly, so that a new
  design point or a run again that changes no topology is factorised numerically only with the bits of a fresh
  analysis. Each kept object in a budget of its own (`base::KeptObject`), its bytes reserved in the budget of each
  analysis that takes it (`StaticOptions::structures`, `ModesOptions`, `BucklingOptions`; the counts and bytes in
  `StaticResults::structureReuse`). It also keeps the panels' memory of the factors freed (`FactorStorageSlot`): an
  `FsetSolver` takes the storage of its shape and gives its own back when it goes, so that a design loop's points
  factorise in memory already mapped. `common/AnalysisTimings`: the parts of the setup and the factorisation.
- `common/EigenMethod`: the method of a subcase from the method tables (LanczosEigenMethod; RealEigenMethod with METHOD = LAN, its other
  methods refused naming them; BucklingEigenMethod with its inverse power method replaced by the Lanczos solver over its range) and
  the `linalg::EigenRequest` from the LanczosEigenMethod's V1, V2 and ND (which of them are given decides between a range and a mode
  count; frequencies converted to λ = sign(f)·(2πf)²).
- `common/EigenvectorScaling`: NORM = MASS (sign: the largest component positive), MAX, GeomPoint (falling back to MAX
  with a warning).
- `common/FullPathEigen`: the eigenvalue solver of the full path of normal modes and buckling
  (`EigenSolverOptions`, from `api::AnalysisSettings::eigenSolver`): the block Lanczos solver on a factor in memory,
  multilevel substructuring (approximate to its cut-off), or the Lanczos solver with its factor out of core. The last
  two take their pencil from the elements by default (`common/ElementPencil`, `EigenPencil::Elements`, each element
  placed at the front that eliminates its first equation by `common/ElementPlacement`, the diagonal blocks of the
  singularity processor summed element by element by `common/ElementDiagonalBlocks`): no matrix of
  the analysis set is assembled, and the outputs that need Kgg or Mgg (the constraint forces, the modal effective
  mass, the grid point weight) are not produced, which an information diagnostic says.
- `common/ModeRecovery`: the tables of one mode (eigenvectors, SinglePointConstr and MultiPointConstr forces from the residual
  Kgg·φ − λ·Mgg·φ, or Kgg·φ + λ·K_d·φ for a buckling shape, element stresses, strains, forces, ESE, and with the full
  path's constrained system the grid point forces, whose total at a grid point is its mass times its acceleration,
  −λ·M·φ), stamped with the analysis, the mode number (`step`) and the eigenvalue.
- `sol103/ModesSolution` (its class comment lists the steps): the subcases grouped by constraints and method, one
  block Lanczos solve per group, whose subcases share its modes in turn (the k-th subcase the k-th mode, the last
  every mode left; the eigenvalue table and MEFFMASS on the first subcase of the group) (`linalg::SparsePencil`, `BlockLanczos`), the eigenvalue table (λ, radians, cycles,
  generalised mass s², generalised stiffness s²·λ), MEFFMASS (participation factors, effective masses, effective
  weights and fractions about the Node= point, the effective mass matrix Σ pᵢᵀ·pᵢ / mᵢ), Parameter WeightReferenceNode, the output volume checked before the recovery. FreeBodySupport is not separated as an r
  set (a warning: the rigid-body modes come from the free stiffness). The element stiffness matrices of the
  connectivity pass are kept for the first assembly of Kgg, as in the static solution
  (`KEPT_STIFFNESS_BUDGET_FRACTION`), and released before the first eigenvalue solve; the condensed path and the
  pencil from the elements keep none.
- `sol105/BucklingSolution`: the static solution of the preload subcases (`StaticOptions::keptDisplacements` keeps
  their g-set displacements; `StaticOptions::analysis` makes its support check read the method cards), K of the
  buckling subcase's constraints, K_d from `assembly::DifferentialStiffnessAssembler` on K's pattern reduced to the n
  set, the solve on `linalg::BucklingPencil`, the eigenvalue table (generalised stiffness s², "generalised mass"
  s²/λ), the tables of the shapes appended to the static result arrays. The preload takes the index of the buckling
  model (`StaticOptions::snapshotIndex`), so that what was computed once on it (the model of a formulation and the
  element kernels it keeps) serves both. The preload of a buckling subcase: the column
  `staticSubcaseSelection` of subcasesTable when O_o_Model gives it; else the first static subcase of the deck (the
  first subcase without a method that is not a combination, wherever the buckling subcase stands and whatever it
  selects itself); in a deck without a static subcase, the subcase itself when it has a LoadCombination or
  TEMPERATURE(LOAD). A method range of a buckling analysis may lie wholly below 0 (the load factors are of
  either sign: `common/EigenMethod`).

`sol101/EigenPreloads` is what the two share: the static subcases an eigenvalue subcase names (`preloadSelectionOf`:
`staticSubcaseSelection`, and `preloadSubcaseSelection` from data contract 80), the options of their static solution
(`shareWithPreload`) and the state each gives (`SolvedPreload`): displacements, initial strains and the loads that
change with the displacements, pressures and rotations (`sol101/FollowerLoads`, `Parameter;FollowerStiffness`). `assembly::PreloadState` carries it, and
`PreloadOnElements::appendDifferentialStiffness` makes the differential stiffness of an element from it, for every way
of assembling. The state a load factor multiplies makes the second matrix of the buckling pencil; a constant one (the
variant Preload, the prestress of normal modes) is added to the stiffness: to Kgg before the m set is eliminated
(`ConstrainedSystemOptions::addStiffness`), to the terms of the fronts and to the diagonal blocks of the singularity
processor (`ElementPencil`, `ElementDiagonalBlocks`), or projected on the basis of each unit
(`InterfaceUnit::constantDifferential`). See [preloads](../../docs/preloads.md).

The PARAMs read in addition: CoupledMass and WeightToMass for the mass of the modes, WeightReferenceNode for both.

## The condensation plan

- `common/CondensationPlanner`: what `reduction::CondensationPlan` needs from a static solution, without assembling:
  the analysis model, the subcases (a DOF constrained in every subcase leaves the units, a DOF constrained in some
  subcases only puts its point on its unit's boundary; an MultiPointConstr set some subcases do not select stays in the connection
  system), Gm of the rigid elements, the fasteners and the MultiPointConstr set of every subcase, the node graph with the m-set
  couplings, the FreeBodySupport points; then `plan()` runs the connection system, the cluster absorption, the boundaries and
  the plan (src/reduction/README.md). Its analysis model's index (`analysisModel().sharedIndex()`) goes to the static
  solution (`StaticOptions::snapshotIndex`), which takes it in place of a new one with what it computed once: the model
  of an element formulation and the kernels of its elements.
  `dissect()` cuts the model into automatic units on the same graph (`reduction::DissectionUnits`: the subtrees of
  the elimination tree of a nested dissection whose recovery fits a bound, the FreeBodySupport points on the
  interface), for the caller to regroup the units by (`reduction::Regrouping`, `api::AutomaticUnits`). The planner
  the units were made with is kept with them (`api::KeptPlanner`) and plans the first static analysis of the model;
  with the model of an element formulation that analysis also takes its index and runs in the memory budget of the
  planner, where the model reserved what it keeps of its elements: the model is built once for the cut, the plan and
  the analysis.
- `common/GlueUnitCheck`: the glued points whose equations join units (their face's corners in another unit), handed
  by `plan()` to the plan as interface relations; the glue of the BCONTACT every subcase selects is in the planner's
  Gm, one relation per glued point (`reduction::glueRelationKey`).
- `common/GlueLayerScope`: the check of the model parameter GlueMethod.
- `common/GlueLayerPlacement`: the unit of each element of the interface layer of a glued contact, which no list of
  O_o_Model names: that of a full unit it joins when there is one, else the only unit it has interior points of, else,
  between two units, the one with the more DOFs under the layer (one choice for the pair of units, whose boundary then
  takes the points of the other side alone). The unit is condensed again when a design changes the other unit too
  (`reduction::UnitPlan::readUnits`): the layer reads the sections of both.

## The condensed SOL 101

- `common/AnalysisPath`: `Full` or `Condensed`, in `StaticResults::path`.
- `common/CommonConstraints`: what every subcase shares, as the planner and the condensed path both need it: the MultiPointConstr
  cards common to all subcases, the glued contact of every subcase, the DOFs held in every subcase; with an element
  formulation, its constraints of each selection (derived supports and excluded DOFs counted with the supports, the
  relations every subcase has, the nodes of those that vary: docs/mixed-hybrid-formulation-spec.md section 5.11).
- `sol101/StaticLoadCases`: its family descriptions (`familyDescription`: cases, load sets, the DOF of each compact
  row, the element and face of a distributed row) and basis vectors (`familyVector`), kept for the condensed path
  (`Inputs::keepsFamilies`).
- `sol101/CondensedStatics` (its class comment lists the steps): with `StaticOptions::condensation`, the units of the
  plan condensed once for every subcase (`reduction::PlannedUnits`, `UnitSystem`, `UnitLoadBasis` on the rows that
  load each unit, `StaticCondensation`); per constraint set the interface problem, inertia relief from the units'
  rigid-body mass properties and inertial patterns (a complete static run without inertia relief, without a cache
  and that hands nothing over assembles no mass for its units: `Inputs::skipsUnitMass`), the boundary basis and the
  recovery of the units asked for
  (`StaticOptions::recoveredUnits`, default: those an output request reaches), each case handed to `StaticSolution`'s
  outputs and checks as g-set vectors. At scale: the load vectors of the patterns made from the compact load matrix's
  columns where the family allows it (no pass over the g set per vector), the dense load vectors of the elements
  kept while the units are condensed (each unit read them again), the points the outputs may take listed once,
  a unit no case of a batch loads left out of the case loop, and the seconds of each phase in the record
  (`CondensedRunRecord`, `CondensedSetRecord`). The outputs of a unit not recovered are left out and listed
  ("output-not-recovered"); the checks (OLOAD and SinglePointConstr force resultants, EPSILON, external work) and the grid point
  forces at its boundary points (rows "UNIT", `K*·u_a − f*·α`) need no recovery. Errors as on the full path (a cycle of
  relations, a DOF dependent twice); Parameter InertiaRelief = −2 is refused on the condensed path (`inertia-relief-condensed`).
- The condensation cache: with `StaticOptions::cache`, each unit's key (`reduction::makeUnitKey`: its stamps,
  `StaticOptions::designStamps`, the `MATRIX_PARAMETERS` of the model, the version and kernel, the checksum of its
  patterns and its input stamp, no equation built) is looked up after its local DOFs and patterns are made
  (`reduction::unitLocalModelDofs`); a hit takes `K*`, `f*`, the inertial patterns, the rigid-body mass and the pattern
  work from the cache and factorises nothing (a unit recovered factorises its interior for the recovery, `K*` checked
  to the bit), and a hit the analysis does not recover builds no equation (`UnitSystem` from the `UnitBoundaryData` the
  `StructureCache` keeps, `StaticOptions::structures`, or made from its stiffness alone); a hit whose equations are
  built compares them with its entry's checksum (`StaticOptions::verifiesCacheHits` builds every hit's); the stores are
  made off the critical path by the session's writer and finished before the report; a miss condenses and stores. Each
  unit record says what happened (`isCondensedNow`, `cacheOutcome`, `cacheCause`, `cacheNote`). The results are the
  same bits either way. With an MultiPointConstrUnion and no `source_sid` in multiPointConstrTable, `CondensationPlanner` matches the cards'
  equations to the selected set (`reduction::MpcSetAlias`).
- The memory budget: `CondensedStatics` chooses each unit's load basis before its equations, makes the memory plan
  (`reduction::CondensedMemoryPlan` from the units' and the interface's footprints, `Inputs::resultBytes` from
  `StaticSolution`: the result tables and the SUBCOM vectors) and refuses a budget that cannot hold it before any unit
  is condensed; then condenses the units in the waves of `reduction::UnitScheduler` (several on one thread each, a large
  one or the only one the budget admits on every thread its factorisation's memory allows) and keeps or releases each
  interior factor (`reduction::FactorRetention`); the recoveries run one unit after the other, a released factor
  computed again and released once the unit's basis solutions are made; the case batches are sized on the budget left
  beside the results to come. `StaticSolution` keeps no element stiffness on the condensed path (no Kgg is assembled).
  The report: `CondensedRunRecord::memory`, and per unit and constraint set their waves, threads, factor decisions and
  batches. The memory mode (`StaticOptions::memoryMode`, `CondensedStatics::Inputs::memoryMode`) decides whether the
  recovered units are recovered all at once or in sequence (waves of consecutive units per batch of cases, each unit's
  recovery released after its part of the batch) and which units release their equations after their condensation
  (built again from the snapshot at their recovery); the case vectors of a batch are filled by the interface and by
  each unit on its own DOFs in the order of the sums of a case (no fill of the g set per case). Every mode gives the
  same bits.
- Staged runs for the caller: `StaticOptions::condensedStage` stops a condensed run after the memory plan
  (`CondensedStage::MemoryPlan`, and `Inputs::plansOnly` for the plan of another stage: the condensed path of
  normal modes, of buckling and of a trim stops after it for `api::estimateRun`;
  the estimate of the pre-flight check, nothing condensed, no budget or output limit
  enforced) or after the condensation of the units (`CondensedStage::Condensation`: each unit's `ReducedUnit` and the
  coefficients of the cases on its patterns in `StaticResults::reducedUnits`, the units stored in the cache, nothing
  recovered; its memory plan counts the condensation only; with `condensesWithMass` and `unitModes` their M* and
  Craig-Bampton matrices) or after the interfaces (`CondensedStage::Interface`: `StaticResults::interfaces`);
  `StaticOptions::givenBoundaries` replaces the interface's solves by the caller's values. `common/PathChoice`: the
  automatic choice of the path (`api::CondensedUnits::Automatic`). A static analysis reads the estimated costs of
  both paths (`common/PathCosts`, from the symbolic estimates of the plan of every unit: the full factorisation with
  its matrices against the condensations, the interface problem and the recovery of the units an output request
  reaches): the condensed path when the full path does not fit the budget, the path estimated faster by more than
  `PATH_TIME_MARGIN`, and within it the size rule (`FULL_PATH_MAX_DOFS`, 100 000). Normal modes and the trim take the
  size rule alone, buckling the condensed path only when the full factor does not fit; Parameter InertiaRelief = −2
  keeps the full path. The reason goes to the caller (`CondensationSummary::pathChoice`).

## The condensed SOL 103 and SOL 105

Craig-Bampton (the reduction: src/reduction/README.md):

- `sol101/CondensedStatics` serves the eigenvalue solutions too: with `Inputs::isCraigBampton` the units keep their
  mass (`UnitModel::keepsMass`) and their interior factors after the condensation stage; `reduceModes` gives each unit
  its fixed-interface modes and modal part (`reduction::CraigBampton`, from the cache or computed, the modes computed
  again to the same bits when the cache lost them), then keeps the interior factors within what the later phases
  need with the modes now counted (`keepFactorsWithinLaterPhases`: the reserve they were kept within cannot count
  the modes a cut-off keeps); `chooseModeRequest` the plan's count or the cut-off
  (`CB_CUTOFF_FACTOR` times the highest frequency requested: V2, or the ND-th root of the statically condensed model);
  `solveEigenGroup` the reduced eigenproblem of a constraint set on the interface (modal coordinates, the mass or the
  differential stiffness from the preload as second matrix); `recoverModes` the shapes on the g set (the interface and
  the recovered units' interiors, `u_o = Ψ·u_a + Φ·q`). The record: `CraigBamptonRecord` and per unit its modes and
  where they came from.
- `sol103/ModesSolution` with `ModesOptions::condensation`: one condensed solve per group, the modes normalised on the
  components of the full path's analysis set the condensed path knows (`common/EigenvectorScaling`:
  `scaleEigenvectorsOnSet`), `common/ModeRecovery` without a constrained system (no SinglePointConstr or MultiPointConstr forces); MEFFMASS,
  WeightReferenceNode and the SinglePointConstr and MultiPointConstr forces are not produced there (an information diagnostic).
- `sol105/BucklingSolution` with `BucklingOptions::condensation`: the preload on the condensed path with every unit
  recovered, each unit's differential stiffness from it projected on its Craig-Bampton basis (never cached), the cut-
  off on the 10th vibration frequency of the statically condensed model (`BUCKLING_REFERENCE_MODE_COUNT`), every
  condensed unit listed first in a warning ("local-buckling-not-checked", `BucklingResults::uncheckedUnits`).
- `common/PathChoice`: SOL 103 follows the static rule, the reason saying the modes are approximate with the cut-off;
  SOL 105 stays on the full path while its full factorisation fits half of the budget, whatever its size.
- The run report states the Craig-Bampton request.

## The static aeroelastic trim

`sol144/TrimSolution`: the structure of each constraint set (AnalysisModel, ConstrainedSystem, FsetSolver on the l set,
the mass) coupled with the steady aerodynamics (the doublet lattice below Mach 1, the panels of constant pressure
above: `aero::steadyNormalwashFactors`, on boxes laid out for the regime of the Mach number; a run with Mach numbers on
both sides of 1 keeps one aerodynamic model a regime, `trim::AeroSide`, and what a constraint set has in the space of
its boxes, `trim::GroupSide`, and each subcase reads those of its Mach number) through the splines in the space of the
boxes: one solve per box gives the
slopes E = S·K_ll⁻¹·T, then per subcase the pressures of each trim variable on the rigid, restrained and free
structure (dense LU of D − AEQR·q·E), the derivative table (rigid unsplined and splined, elastic and inertial,
restrained and unrestrained), the trim (aero::TrimSystem on the equilibrium of the supported motions), the hinge
moments and the trimmed displacements (u_r = 0). The rigid-body modes of the supports come from the geometry, not
from the stiffness. A subcase also takes thermal loads and enforced displacements (the value of an SPC card, an
EnforcedMotionConstr of its load set): they deform the structure beside the applied loads, and two subcases share a
constraint set only with the same enforced motions; the design derivatives take them (the rates of the thermal
loads, pressures and line loads with the design, the enforced values fixed). The trim system takes the
schedules of the subcase's control surfaces (aero::ControlSchedules), the limits of a trim with redundant control
surfaces and the user-defined vectors of its variables (aero::UserVectors). A subcase with a DivergenceSelection gives
its divergence dynamic pressures from the same slopes E (aero::DivergenceSystem), with or without a trim. After the
trim, each subcase gives the loads of the monitor points, the displacements of the MonitorDisplacement points (the
boxes read through the splines, `trim::boxMotionOf`) and the strip coefficients of the MonitorChordNormalCoeffs, rigid
and elastic restrained, from the loads at the box centres; the condensed path recovers the units that hold the grid
points of a MonitorDisplacement (`CondensedStatics::Inputs::pointsToRecover`).

## External units on the full path

`StaticOptions::externalUnits` replaces the elements of zones by the matrices of plugins (`reduction/external`).
`sol101/ExternalUnitPath` drives it, with three additive hooks of the common parts:
`AnalysisModelOptions::replacedElements` (the zones resolved on the plain element set, then the element set made again
on `reduction::ReplacedElements`, before the connectivity pass), `ConstrainedSystemOptions::heldDofs`, `extraCouplings`
and `addStiffness` (the interior DOFs held as permanent constraints, the contour nodes of each unit one group of the
node graph, K* added to Kgg before the m set is eliminated). In `StaticSolution::run`: M* added to Mgg (a unit without
M* refused for inertial loads and inertia relief before any factorisation), the loads of each zone's interior DOFs per
basis vector given to the unit's load source and replaced by its f* on the contour (`condenseLoads`,
`applyToBasisVector`; the written-precision tolerance's exact cases too), the outputs of the interior points and of the replaced
elements left out of the plans (ESE dropped, with the warning `external-unit-strain-energy`), per case u_a, f* and
K*·u_a − f* recorded (`StaticResults::externalUnits`) with a GPFORCE row `UNIT` per contour point (−K*·u_a) and the resultant of
K*·u_a in the SinglePointConstr force resultant. With an element formulation the entities only replaced elements act on
are held, and a zone whose contour cuts an edge or a face of the formulation is refused
(`external-unit-formulation-contour`). Where the shells of a zone alone would have other normals at the contour than in
the whole model (`elements::cutShellNormals`), the run says so (`external-unit-boundary-normals`). The condensed path
refuses external units; `checkExternalUnits` runs the resolution and the checks without an analysis.

## Superelements written in the deck

`superelements/` runs SESTATIC (SOL 101) and SEMODES (SOL 103) decks with BEGIN SuperelementProcessing parts and external
superelements of the external matrix file type, one level upstream of the residual structure:

- `PartReduction`: a part reduced on its own model as one condensation unit (`reduction::UnitSystem`, its boundary the
  SuperelementConnection points, its q set left out of the unit nodes): `StaticCondensation` for K* and f* per subcase, and in a
  modal analysis the Guyan mass or the Craig-Bampton modal part (`CraigBampton`, the method of the part's subcases,
  the modes normalised by its LanczosEigenMethod). The relations of the part, the point tie of its glued contact among
  them, are eliminated in it; a boundary point they make dependent is refused. `recoverStatic` and `recoverModes` give its g set from the boundary values and
  generalised coordinates.
- `PlacedSuperelement`: the reduced matrices and loads of a superelement on the residual's DOFs (its boundary points
  are residual points; the same displacement system on both sides), added to Kgg, Mgg and the load vectors.
- `SuperelementSolution`: the residual structure solved as the interface problem through `common/ConstrainedSystem`
  (`extraCouplings`, `addStiffness`, `heldDofs`, and `uncheckedDofs` so that AutoSingularityConstr leaves the q set free), then each
  part recovered and its tables made on its own model in the subcases its SuperelementProcessing selects (`SuperelementOutput`).
  Its static subcases are grouped by constraint set as the static solution groups them (the same MPC set, glued
  contact and constrained DOFs, EnforcedMotionConstr included), its modal subcases by constraints, contact and method.
  Before any model is assembled it gives each one the normals and the ShellNormal cards of the shells of the others at
  the grid points they share (`elements::NeighbourShells`), so that the directors are those of the structure in one
  piece; a model of the mixed formulation takes none (an edge of shells across a cut is refused there).

## The trim on the condensed path

`TrimSolution` reads its structure through a `TrimStructure` (`FullStructure`: the l-set factor; `CondensedStructure`:
`CondensedStatics::prepareLoadGroup`, the interface problem of a constraint set with its supports held, and
`solveLoads`, loads at the interface points plus rigid-body accelerations by the units' condensed inertial patterns).
The plan keeps the spline nodes on the boundaries (`trimRetainedPoints`). A load on a DOF a unit holds in every subcase
goes to its support, as on the full path. The loads beside the air are load cases of `CondensedStatics`, solved by
`solveCases` as the static solution solves a subcase (the units' load patterns condensed with them, so that they act
on the interior points): a subcase's applied loads, thermal loads and enforced displacements (u_0 with its units
recovered, P and P_T on the g set), and for each constraint set the load set of each `AeroForceVector` on the
structure, a subcase of its own appended to the run's (the label, the constraints and the contact of the set's first
subcase, `SpcSet::withoutEnforcedValues`, no output). The trimmed state is the solve of the loads at the interface
points (the lattice's, the pressures kept apart) plus u_0 and the force vectors' displacements at the trimmed values;
`addStructureForces` takes the same factors on the load patterns of the units not recovered
(`CondensedStatics::CaseWeight`). Refused: force vectors with design derivatives (the linearisation solves their g-set
loads) and beside an EnforcedMotionConstr of the subcase's load set (the force vector's case would not hold its DOFs,
which the units then do not hold everywhere). The automatic units of a model with an aerodynamic model are cut by a
planner of the trim (`api::KeptPlanner::analysis`), which a trim run takes as a static run takes its own.

## The element formulation on every path

`MixedHybridFormulation` takes every path (docs/mixed-hybrid-formulation-spec.md sections 5.11 to 5.15). The condensed
constraint sets (statics, eigenvalue groups, load groups) build the formulation's constraints as the full path does
(`CondensedStatics::formulationConstraintsOf`), the planner numbers the entities of the analysis it plans for
(`CondensationPlanner` with the analysis kind: the modal layout for modes), and the planner's snapshot index goes to the
analysis (`StaticOptions`, `ModesOptions`, `BucklingOptions` and `TrimOptions::snapshotIndex`). The SPC sets of every
solution take the derived supports (`assembly::withFormulationSupports`). The static load cases add the reactions of the
determinate supports along the edges to their concentrated loads (`StaticLoadCases::addGivenLoads`; the designs through
`common/ReactionLoads`), on both paths. The dense blocks of the external units and
superelements couple their nodes through the relations of their dependent DOFs (`ConstrainedSystem`) and make the
rotations of the shell grid points they act on observer relations. The residual structure of a superelement run takes
the rotation of a boundary point that a part's shells determine and none of its elements acts on from the part's
recovery, so that its table gives the structure's value there (`copyDeterminedStatics`, `copyDeterminedModes`). The
condensed statics recovered unit by unit keeps, per case, the interior values of the units' elements at the
interface's grid points (`CondensedStatics::listKeptDofs`): the excluded rotations and the grid point stresses of the
solids there are those of the batches. A kept
constraint set carries the formulation's constraints (`FactorisedSet::formulation`,
`CondensedFactorisedSet::formulation`) for the sensitivities.

## Robustness

- `common/ProgressMonitor::setStageListener`: called on the analysis thread when a stage begins, so that an analysis
  can be stopped at a chosen stage without depending on the timing of a poll (every stage of statics, modes and
  buckling, full and condensed, gives the budget back, leaves the cache whole, and the next run gives the same bits).
- `common/RunChecks::reportKeptPivots`: a factor kept with failed pivots (Parameter SingularityBailOut -1) gives a warning
  `max-diagonal-ratio-exceeded` naming the DOFs (the full path's f set and the condensed path's interface).
- `common/EigenMethod`: a method range the Lanczos solver cannot take (a bound not finite, V1 not below V2, V2 not
  above 0 when the roots of a vibration analysis are sought from the lowest; for a buckling analysis, whose load
  factors are of either sign, only V1 not below V2) is an error diagnostic `method-range` naming the card's field.
- `sol101/StaticSolution`: a SingularityError of the condensed path has no zero-energy shapes (they are computed on the
  f set of the full stiffness, never assembled there); its message says to run the full path to have them.
- Damaged tables: a damaged column of any input table (wrong type, nulls, out-of-range values) ends in an error of the
  SolverError hierarchy or in a result, never in a crash.
