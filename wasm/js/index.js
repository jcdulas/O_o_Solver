// oos-solver: the linear finite element solver of O_o (statics, normal modes, buckling), in the browser or in Node.js.
// It reads its model from the O_o_Model module: the reader reads the model file, the solver takes the reader's tables.
//
//   import { loadOoModel } from "oo-model";
//   import { loadOosSolver } from "oos-solver";
//   const oor = await loadOoModel();
//   const solver = await loadOosSolver();
//   oor.writeFile("/work/plate.oos", modelText);
//   const deck = oor.readModel("/work/plate.oos");
//   const model = solver.modelFromReader(oor, deck);
//   const run = solver.run(model, "statics");
//   run.nodalTables[0];          // { kind: "displacements", subcase: 1, ids, values, ... }

import createOosSolverCore from "./oos_solver_core.js";
import { THREADED_BUILD, MAXIMUM_THREADS } from "./build-info.js";
import { OptimizationProblem } from "./optimization.js";
import { OptimizationStudy, restoreStudy, requireKnownKeys } from "./study.js";
import { shapeBasisFromReader } from "./shape-basis.js";
export { OptimizationProblem, OptimizationEvaluation } from "./optimization.js";
export { OptimizationStudy, StudyEvaluation, restoreStudy, STUDY_DOCUMENT } from "./study.js";
export { createOptimizationWorkerPool, OptimizationWorkerPool } from "./study-workers.js";

// True when the JavaScript runtime runs 64-bit WebAssembly (Memory64), which the module needs.
export function supportsMemory64() {
  const module = new Uint8Array([0x00, 0x61, 0x73, 0x6d, 0x01, 0x00, 0x00, 0x00, 0x05, 0x03, 0x01, 0x04, 0x01]);
  try {
    return WebAssembly.validate(module);
  } catch {
    return false;
  }
}

// Memory64 shared memory must be available in the runtime and permitted by the browser's isolation policy.
export function supportsWasmThreads() {
  if (typeof WebAssembly === "undefined" || typeof SharedArrayBuffer === "undefined") return false;
  const browser = typeof window !== "undefined" || typeof WorkerGlobalScope !== "undefined";
  if (browser && globalThis.crossOriginIsolated !== true) return false;
  const module = new Uint8Array([0,97,115,109,1,0,0,0,5,4,1,7,1,1]);
  return WebAssembly.validate(module);
}

// Loads one build variant. A threaded browser module runs inside a dedicated Worker.
export async function loadOosSolver(options = {}) {
  if (!supportsMemory64())
    throw new Error("oos-solver needs a runtime supporting 64-bit WebAssembly (Memory64)");
  if (THREADED_BUILD && !supportsWasmThreads())
    throw new Error("the threaded solver needs shared Memory64 and cross-origin isolation (COOP/COEP)");
  if (THREADED_BUILD && typeof window !== "undefined" && typeof document !== "undefined")
    throw new Error("load the threaded solver inside a dedicated Worker, outside the display thread");
  const suggested = Math.min(4, globalThis.navigator?.hardwareConcurrency ?? 4, MAXIMUM_THREADS);
  const { threads = THREADED_BUILD ? suggested : 1, diagnostics = "console", ...moduleOptions } = options;
  if (!Number.isInteger(threads) || threads < 1 || threads > MAXIMUM_THREADS)
    throw new RangeError(`threads must be an integer from 1 to ${MAXIMUM_THREADS} for this build`);
  if (!DIAGNOSTIC_OUTPUTS.includes(diagnostics))
    throw new RangeError(`diagnostics must be one of ${DIAGNOSTIC_OUTPUTS.join(", ")}`);
  const core = await createOosSolverCore(moduleOptions);
  const solver = new OosSolver(core, threads);
  solver.diagnosticOutput = diagnostics;
  return solver;
}

// Where the warnings and information of a run are shown beside the `diagnostics` of its result: "console"
// (console.warn and console.info, each message once) or "silent".
const DIAGNOSTIC_OUTPUTS = ["console", "silent"];
// The messages remembered so that each is shown once; beyond this count the memory starts again.
const ANNOUNCED_MESSAGES_LIMIT = 1000;

// ---- what the solver reads from the reader (the same tables, under the same names, as the model snapshot)
//
// Every name is the reader's neutral name: card types (ShellQuad4), columns (positionFrameId) and queries
// (singlePointConstrTable). The deck keywords (ShellQuad4, PID) appear only in the deck and in the messages.

// The columns of the grid point table.
const NODE_COLUMNS = ["id", "positionFrameId", "displacementFrameId", "permanentConstraints", "superelementId",
  "xyzGlobal"];
// The computed columns of an element table the solver reads: the rows of its grid points in the node table, and the
// row and card type of its property.
const ROW_INDEX_COLUMNS = ["nodesRows", "propIdRow", "propType"];
// The scalar points among the point cards.
const SCALAR_POINT_CARDS = ["ScalarPoint", "ExtraPoint"];
// The material cards whose own fields the shells and solids read (beyond materialsTable), and the temperature-dependent
// materials with their tables, which the analyses evaluate at the temperature of the subcases.
const MATERIAL_CARDS = [
  "IsoMat", "AnisoMat2D", "OrthoMat2D", "AnisoMat3D", "OrthoMat3D", "IsoMatTemperature", "TableMaterial", "TableMaterialShifted",
  "TableMaterialScaled", "TableMaterialPolynomial",
];
// The eigenvalue method cards and the column of their ID.
const METHOD_CARDS = { LanczosEigenMethod: "id", RealEigenMethod: "id", BucklingEigenMethod: "id" };
// The named queries read as they are.
const QUERY_TABLES = [
  "materialsTable", "singlePointConstrTable", "multiPointConstrTable", "rigidElementsTable", "loadsTable",
  "pressureTable", "lineLoadsTable", "temperatureTable", "subcasesTable", "nonStructMassTable", "coordsTable",
  "laminatePliesTable", "laminateSummary",
];
// The load tables taken with each LOAD combination left unexpanded (its terms in loadCombinationsTable).
const UNEXPANDED_LOAD_TABLES = ["loadsTable", "pressureTable", "lineLoadsTable", "singlePointConstrTable",
  "inertialLoadsTable"];
const LOAD_COMBINATION_COLUMNS = ["load", "scale", "loadSet", "factor", "combinedFactor"];
// The tables the reader gives for the needs of the solver, with the arguments the solver calls them with.
const PREREQUISITE_QUERIES = {
  inertialLoadsTable: ["inertialLoadsTable", {}],
  paramsTable: ["paramsTable", {}],
  outputRequestsTable: ["outputRequestsTable", {}],
  caseSetsTable: ["caseSetsTable", {}],
  sectionsTable: ["sectionsTable", { types: ["BarShapeProp", "BeamShapeProp"] }],
  fastenerPiercings: ["fastenerPiercings", {}],
  dofSetsTable: ["dofSetsTable", { cards: ["FreeBodySupport", "FreeBodySupportSet"] }],
};
// The load cards whose field formats the deck tolerance of the load basis reads.
const LOAD_FORMAT_CARDS = ["PointForceLoad", "PointForceLoadAlongLine", "PointForceLoadNormal", "PointMomentLoad",
  "PointMomentLoadAlongLine", "PointMomentLoadNormal", "ScalarPointLoad", "PointsPressureLoad", "BeamDistributedLoad",
  "ShellPressureLoad", "FacePressureLoad", "AxisymTractionLoad",
  "LoadCombination"];
const LOAD_PRECISION_COLUMNS = ["id", "significantDigits"];
// The aeroelastic model of a static aeroelastic trim, taken when the model has aerodynamic panels.
const AERO_TABLES = ["aeroReferenceTable", "aeroPanelsTable", "aeroBoxesTable", "controlSurfacesTable",
  "aeroTrimCasesTable", "splinesTable", "splineNodes"];
const AERO_CARDS = { AeroBeamSpline: "id", AeroBeamSplineBoxList: "id", AeroSplineEquation: "id", AeroRigidSpline: "id",
  AeroSurfaceSpline: "id", AeroSurfaceSplineBoxList: "id", AeroBodyProp: "id",
  AeroBoxList: "id", TableDynamic: "id",
  AeroRigidTrimVariable: "id", AeroController: "id", AeroTrimLink: "id", AeroDivergence: "id",
  AeroControlSchedule: "id", AeroFactorList: "id", AeroControlVector: "id", AeroDownwash: "controlVectorId",
  AeroPressureVector: "controlVectorId", AeroForceVector: "controlVectorId", ComplexEigenMethod: "id" };
// The direct matrix input of a trim (the downwash and pressure matrices of the model, those the user vectors of a
// trim variable name): the matrices, then their terms.
const DIRECT_MATRIX_CARDS = ["DirectMatrix", "DirectMatrixAeroJ", "DirectMatrixAeroJInterference",
  "DirectMatrixAeroK"];
const MONITOR_POINT_CARDS = ["MonitorIntegratedLoad", "MonitorNodeForceSum", "MonitorDisplacement",
  "MonitorChordNormalCoeffs"];
const AERO_PANEL_CARDS = ["AeroLiftingPanel", "AeroBody", "AeroMachBoxPanel", "AeroStripPanel",
  "AeroPistonPanel"];
// The element deformations: the axial deformation cards, one row per card.
const DEFORMATION_CARD = "AxialDeformationLoad";
const DEFORMATION_COLUMNS = ["id", "element", "deformation"];
// Glued contact, taken when the Bulk Data has a contact table: the node pairs (the grid points of each secondary
// surface near its primary surface, with a face of that surface; the solver projects the points on the faces itself)
// and the pairs of bodies, both with the reader's own contact rule, and the pairs each contact selection selects.
const CONTACT_TABLE_CARDS = ["ContactTable", "ContactPairList", "ContactPair", "ContactSet", "ContactSetUnion",
  "ContactSlideline"];
const CONTACT_PAIR_QUERIES = ["contactNodePairs", "contactPairsTable"];
const CONTACT_RULE = "components";
// The component tables of a condensed analysis (modelFromReader's `condensation` option), with the queries and
// arguments that make them: the components and their elements, their boundaries, the points of each component, every
// connection between them, the spiders (rigid elements with their legs) and the connections at each grid point.
const CONDENSATION_QUERIES = {
  connectedComponents: ["connectedComponents", {}],
  componentElements: ["connectedComponents", { detail: "elements" }],
  componentBoundaries: ["componentBoundaries", {}],
  componentNodes: ["connectedComponents", { detail: "nodes" }],
  connectionList: ["connectionClusters", { detail: "connections" }],
  spiders: ["spiders", {}],
  connectionSharing: ["connectionSharing", {}],
};

// Every key of the options of modelFromReader, of its formulationGeometry, of the settings of run and of
// runSuperelements and of a condensation given as an object: another key is refused (requireKnownKeys).
const MODEL_OPTION_KEYS = ["elementFormulations", "elementFormulation", "formulationGeometry", "condensation"];
// The keys of modelFromReader's condensation given as an object: the units of the model and what makes the automatic
// ones.
const MODEL_CONDENSATION_KEYS = ["units", "maxUnitBytes", "memoryBytes", "threads"];
const MODEL_UNIT_KINDS = ["components", "automatic"];
const GEOMETRY_KEYS = ["smoothEdges", "sharpEdges", "rawEdges", "rawElements", "lineContinuations", "lineEnds",
  "normals"];
const RUN_SETTING_KEYS = ["subcases", "memoryBytes", "threads", "condensation", "eigenSolver", "externalUnits",
  "envelopes", "keepsCaseTables", "cornerResults"];
const EIGEN_SOLVER_KEYS = ["solver", "scratchFolder", "cutoffFactor"];
const CONDENSATION_KEYS = ["units", "fullUnits", "retainedNodes", "modeCount", "memoryMode", "cache",
  "cacheModelTag"];
const SUPERELEMENT_SETTING_KEYS = ["subcases", "memoryBytes", "threads"];
// The settings of a design problem. Its eigenvalue analyses run with the Lanczos solver in memory: another eigenvalue
// solver, which run takes, is refused here and not left out in silence.
const OPTIMIZATION_SETTING_KEYS = ["derivatives", "threads", "memoryBytes", "maximumOutputBytes", "blockItems",
  "deckOutputs", "analyses", "condensation"];
const CACHE_OPTION_KEYS = ["memoryBytes", "folder", "maxBytes", "recoveryMaxBytes", "maxAgeSeconds"];

// modelFromReader's condensation option: undefined or false (no component table), true or "components" (the units
// are the components of the reader), "automatic" or { units: "automatic", maxUnitBytes?, memoryBytes?, threads? } (the
// solver makes the units from the structure of the stiffness matrix). Gives null, or { units, ...the settings }.
function modelUnitOptions(given) {
  if (given === undefined || given === false) return null;
  if (given === true) return { units: "components" };
  const options = typeof given === "string" ? { units: given } : given;
  if (options === null || typeof options !== "object" || Array.isArray(options))
    throw new TypeError("modelFromReader options.condensation is true, \"components\", \"automatic\" or " +
      "{ units, maxUnitBytes?, memoryBytes?, threads? }; give the units to condense to run (settings.condensation)");
  requireKnownKeys(options, MODEL_CONDENSATION_KEYS, "modelFromReader options.condensation");
  if (!MODEL_UNIT_KINDS.includes(options.units))
    throw new TypeError(`modelFromReader options.condensation: units is ${MODEL_UNIT_KINDS.map((kind) =>
      `"${kind}"`).join(" or ")}, not ${JSON.stringify(options.units)}; give the units to condense to run ` +
      "(settings.condensation)");
  return options;
}

export class OosSolver {
  constructor(core, threads = 1) {
    this.core = core;
    this.defaultThreads = threads;
    this.readerCatalogues = new WeakMap();
    this.diagnosticOutput = "console";
    this.announcedMessages = new Set();
  }

  // Shows the warnings and information of a run on the console, each message once for this solver, and gives the
  // result back. They stay in result.diagnostics. Set solver.diagnosticOutput = "silent" (or load the solver with
  // { diagnostics: "silent" }) to show nothing.
  announceDiagnostics(result) {
    if (this.diagnosticOutput !== "console") return result;
    for (const diagnostic of result?.diagnostics ?? []) {
      if (diagnostic.severity !== "warning" && diagnostic.severity !== "information") continue;
      const text = `O_o_Solver ${diagnostic.severity} [${diagnostic.code}] ${diagnostic.message}`;
      if (this.announcedMessages.has(text)) continue;
      if (this.announcedMessages.size >= ANNOUNCED_MESSAGES_LIMIT) this.announcedMessages.clear();
      this.announcedMessages.add(text);
      if (diagnostic.severity === "warning") console.warn(text);
      else console.info(text);
    }
    return result;
  }

  threading() { return { ...this.core.threadingInfo(), defaultThreads: this.defaultThreads }; }

  // The name and version of the solver.
  version() {
    return this.core.version();
  }

  // Every element card type the solver computes with its formulations, the default first: [{ card, formulations }],
  // `card` the neutral card type ("ShellQuad4").
  elementFormulations() {
    return this.core.elementFormulations();
  }

  capabilities(model = null) {
    return model ? this.core.modelCapabilities(model) : this.core.optimizationCatalogue();
  }

  createStudy(reader, deck, definition, settings = {}, hooks = {}) {
    return new OptimizationStudy(this, reader, deck, definition, { threads: this.defaultThreads, ...settings }, hooks);
  }

  restoreStudy(reader, deck, hooks = {}) { return restoreStudy(this, reader, deck, hooks); }
  shapeBasisFromReader(reader, auxiliary, options) { return shapeBasisFromReader(this, reader, auxiliary, options); }

  // Preparation validates declarations and analysis support without solving or evaluating callbacks. Restrictions
  // that require the actual state remain explicit in the catalogue; a successful preparation is not a gradient check.
  checkOptimization(model, declarations = {}, settings = {}) {
    const catalogue = this.capabilities(model);
    const kinds = Object.entries(settings.analyses ?? { statics: [] }).filter(([, cases]) => cases != null).map(([kind]) => kind);
    const analyses = kinds.map(analysis => {
      const support = analysis === "buckling" && kinds.includes("aeroelastic") ? "trimPreloadedBuckling" : analysis;
      return { analysis, ...this.checkSupport(model, support) };
    });
    let problem, metadata = null, error = null;
    try { problem = this.createOptimization(model, declarations, settings); metadata = problem.metadata(); }
    catch (failure) { error = failure.message; }
    finally { problem?.delete(); }
    return { stage: "preparation", canPrepare: !error && analyses.every(analysis => analysis.isComplete), error, metadata,
      analyses, capabilities: catalogue.analyses.filter(entry => kinds.includes(entry.analysis)) };
  }

  // The model read by O_o_Model (`oor` the loaded reader, `deck` its Deck), ready for the analyses.
  // `options.elementFormulations` chooses the formulation of the elements of some card types
  // ({ ShellQuad4: "ClassicFormulation" }), before the model's ShellQuad4Formulation parameter. The keys are the neutral
  // card types that elementFormulations() lists, exactly: an unknown name throws an Error. A
  // formulation the card does not have is refused by checkSupport and run.
  // `options.elementFormulation` chooses the formulation of the whole model ("MixedHybridFormulation"), before the
  // model's ElementFormulation parameter. `options.formulationGeometry` gives the geometry declarations of that
  // formulation, by grid point and element IDs: { smoothEdges, sharpEdges: [[g1, g2] or [g1, g2, element], ...],
  // rawEdges: [[g1, g2], ...], rawElements: [id, ...], lineContinuations: [[g1, g, g2], ...],
  // lineEnds: [[g1, g], ...], normals: [[g, nx, ny, nz] or [g, nx, ny, nz, element], ...] }. An empty object says
  // that the model's ShellNormalAngle decides every edge. `normals` is optional: the normal of the surface of the
  // shells at the grid points where the program knows it (from the geometry the mesh was made on), in the basic
  // coordinate system, of any length and sense; with an element, for the side of that shell at a grid point where the
  // surface folds. A grid point without one keeps the normal read from the mesh.
  // `options.condensation` says what the units of a condensed analysis are, and takes the component tables of the
  // model, which the condensed path reads: true or "components", the components of the reader; "automatic" or
  // { units: "automatic", maxUnitBytes?, memoryBytes?, threads? }, the units the solver makes from the structure of the
  // stiffness matrix (the largest subtrees of the elimination tree of a nested dissection whose recovery fits
  // maxUnitBytes; model.condensationUnits() says what it found). run says which units are condensed
  // (run(model, "statics", { condensation: "recommended" })).
  // The model's ModelParams OffsetDefinition is read (where the mass of an offset element is; another value than
  // those the solver takes is refused by checkSupport and run).
  // Throws an Error naming the table and the column when a table of the reader is not what the solver reads, and a
  // TypeError for an option the function does not have (a misspelt name would otherwise leave the default in force).
  modelFromReader(oor, deck, options = {}) {
    requireKnownKeys(options, MODEL_OPTION_KEYS, "modelFromReader options");
    requireKnownKeys(options.formulationGeometry, GEOMETRY_KEYS, "modelFromReader options.formulationGeometry");
    // What the units of the model are; which of them are condensed is given to run.
    const unitOptions = modelUnitOptions(options.condensation);
    const reader = oor.core;
    const input = new this.core.ModelInput();
    const putTable = (name, bytes, added = null) => input.setTable(name, bytes, added);
    try {
      for (const [card, formulation] of Object.entries(options.elementFormulations ?? {})) {
        input.setElementFormulation(card, formulation);
      }
      if (options.elementFormulation !== undefined) input.setModelFormulation(options.elementFormulation);
      if (options.formulationGeometry !== undefined) {
        const geometry = options.formulationGeometry ?? {};
        // the groups of `size` IDs of a list of a declaration, flat
        const flat = (name, size, form) => (geometry[name] ?? []).flatMap((item) => {
          if (!Array.isArray(item) || item.length !== size)
            throw new Error(`formulationGeometry.${name}: each item is ${form}`);
          return item;
        });
        // an edge with the element of one side, or 0 for the whole edge
        const flatSides = (name) => (geometry[name] ?? []).flatMap((side) => {
          if (!Array.isArray(side) || (side.length !== 2 && side.length !== 3))
            throw new Error(`formulationGeometry.${name}: each item is [g1, g2] or [g1, g2, element]`);
          return [side[0], side[1], side[2] ?? 0];
        });
        // the declared normals: the grid point and the element of one side (0: every shell there), then the vector
        const normals = geometry.normals ?? [];
        for (const normal of normals) {
          if (!Array.isArray(normal) || (normal.length !== 4 && normal.length !== 5))
            throw new Error("formulationGeometry.normals: each item is [g, nx, ny, nz] or [g, nx, ny, nz, element]");
        }
        input.setFormulationGeometry({
          smoothEdges: flatSides("smoothEdges"),
          sharpEdges: flatSides("sharpEdges"),
          rawEdges: flat("rawEdges", 2, "[g1, g2]"),
          rawElements: geometry.rawElements ?? [],
          lineContinuations: flat("lineContinuations", 3, "[g1, g, g2]"),
          lineEnds: flat("lineEnds", 2, "[g1, g]"),
          normalGrids: normals.flatMap((normal) => [normal[0], normal[4] ?? 0]),
          normalDirections: normals.flatMap((normal) => [normal[1], normal[2], normal[3]]),
        });
      }
      const versions = reader.modelVersions(deck);
      input.setVersions(versions.structure, versions.content);
      const counts = deck.cardCounts();
      input.setSourceCards(Object.entries(counts).map(([card, count]) => ({ card, count })));
      let catalogue = this.readerCatalogues.get(reader);
      if (!catalogue) {
        catalogue = reader.queryParameterNames
          ? new Map(Object.entries(reader.queryParameterNames()))
          : new Map(oor.queryCatalogue().map(query => [query.name, query.parameters.map(p => p.name)]));
        this.readerCatalogues.set(reader, catalogue);
      }
      const hasQuery = (name) => catalogue.has(name);
      const takesParameter = (name, parameter) =>
        catalogue.get(name)?.includes(parameter) ?? false;
      const query = (name, args = {}) => oor.runQuery(name, { deck, args });
      const packageOf = (table) => {
        try {
          return table.toPackage();
        } finally {
          table.delete();
        }
      };
      const cardTypes = (category) => reader.cardTypesOf(deck, category);

      // The grid points, their displacement systems, and the scalar points.
      putTable("nodes", packageOf(reader.cardTable(deck, "nodes", NODE_COLUMNS)));
      if (!reader.hasDisplacementFrames || reader.hasDisplacementFrames(deck))
        input.setDisplacementRotations(reader.displacementRotations(deck));
      const points = cardTypes("points");
      const scalarPoints = points.filter((card) => SCALAR_POINT_CARDS.includes(card));
      if (scalarPoints.length > 0) {
        if (scalarPoints.length !== points.length && scalarPoints.length !== 1) {
          throw new Error(`the model has the scalar point cards ${scalarPoints.join(" and ")} beside other point ` +
            "cards: give the scalar points one card type");
        }
        const source = scalarPoints.length === points.length ? "points" : scalarPoints[0];
        putTable("scalarPoints", packageOf(reader.cardTable(deck, source, ["id"])));
      }

      // The normals given at grid points: the classic ShellQuad4 and ShellTria3 take them as their directors there,
      // the mixed hybrid formulation as the declared normals of its surface. The element of a card (the side of a
      // fold it is meant for) is read from a reader whose card has it.
      if (counts.ShellNormal > 0) {
        const columns = ["nodeId", "frameId", "vector"];
        if (reader.cardTableColumns("ShellNormal").stored.includes("elementId")) columns.push("elementId");
        putTable("shellNormals", packageOf(reader.cardTable(deck, "ShellNormal", columns)));
      }

      // The geometry declarations of the deck: where the surface of the shells and the skin of the solids are
      // smooth, where they fold, and which mesh line goes on into which. The formulation that reads its geometry from
      // the mesh adds them to those of `options.formulationGeometry`.
      if (counts.SurfaceEdge > 0) {
        putTable("surfaceEdges", packageOf(reader.cardTable(deck, "SurfaceEdge",
          ["id", "node1Id", "node2Id", "state", "elementId"])));
      }
      if (counts.SurfaceFacet > 0) {
        putTable("surfaceFacets", packageOf(reader.cardTable(deck, "SurfaceFacet", ["elementId"])));
      }
      if (counts.SurfaceLine > 0) {
        putTable("surfaceLines", packageOf(reader.cardTable(deck, "SurfaceLine",
          ["id", "node1Id", "throughNodeId", "node2Id"])));
      }

      // The output stations given to bars, where the Bar2 writes its forces and stresses besides its ends.
      if (counts.Bar2Stations > 0) {
        putTable("barStations", packageOf(reader.cardTable(deck, "Bar2Stations",
          ["id", "stationScale", "listedStations", "stationCount", "station1", "stationSpacing"])));
      }

      // The offset convention the model selects (ModelParams OffsetDefinition; the last one given), and the names of
      // every parameter of these cards, for the run to say which ones it does not read.
      if (counts.ModelParams > 0) {
        const parameters = reader.cardTable(deck, "ModelParams", ["name", "text"]);
        try {
          const names = parameters.column("name").values;
          const texts = parameters.column("text").values;
          names.forEach((name, k) => {
            input.addModelParameterName(name);
            if (name === "OffsetDefinition") input.setOffsetDefinition(texts[k]);
          });
        } finally {
          parameters.delete();
        }
      }

      // The cards the solver reads field by field.
      for (const card of cardTypes("elements")) {
        const columns = reader.cardTableColumns(card);
        const wanted = [...columns.stored, ...ROW_INDEX_COLUMNS.filter((name) => columns.computed.includes(name))];
        input.addElementTable(card, packageOf(reader.cardTable(deck, card, wanted)));
      }
      // Every property card is keyed by its "id" column; the few that have no ID of their own (a list of properties,
      // such as CompPropIntegration) are not property tables to the solver.
      for (const card of cardTypes("properties")) {
        if (!reader.cardTableColumns(card).stored.includes("id")) continue;
        input.addPropertyTable(card, packageOf(reader.cardTable(deck, card, null)));
      }
      const methods = cardTypes("methods");
      for (const [card, idColumn] of Object.entries(METHOD_CARDS)) {
        if (methods.includes(card)) input.addMethodTable(card, idColumn, packageOf(reader.cardTable(deck, card, null)));
      }
      const materials = cardTypes("materials");
      for (const card of MATERIAL_CARDS) {
        // the material tables are not of the category of the materials: their counts say whether the deck has them
        if (materials.includes(card) || counts[card] > 0) {
          input.addMaterialTable(card, packageOf(reader.cardTable(deck, card, null)));
        }
      }

      // The query tables. LOAD combinations are left unexpanded when the reader gives their terms, so that a load set
      // shared by many subcases is read once.
      const unexpanded = hasQuery("loadCombinationsTable");
      for (const name of QUERY_TABLES) {
        const args = unexpanded && UNEXPANDED_LOAD_TABLES.includes(name) ? { expandCombinations: false } : {};
        if (name === "pressureTable" && unexpanded && takesParameter("pressureTable", "detail")) {
          putTable("pressureFields", packageOf(query("pressureTable", { ...args, detail: "fields" })));
          continue;
        }
        putTable(name, packageOf(query(name, args)));
      }
      if (unexpanded) {
        putTable("loadCombinationsTable",
          packageOf(query("loadCombinationsTable", { columns: LOAD_COMBINATION_COLUMNS })));
      }
      for (const [name, [queryName, args]] of Object.entries(PREREQUISITE_QUERIES)) {
        if (!hasQuery(queryName)) continue;
        const queryArgs = unexpanded && UNEXPANDED_LOAD_TABLES.includes(name)
          ? { ...args, expandCombinations: false } : args;
        putTable(name, packageOf(query(queryName, queryArgs)));
      }

      // The field formats of the load cards (the deck tolerance of the load basis).
      const loads = cardTypes("loads");
      for (const card of LOAD_FORMAT_CARDS) {
        if (!loads.includes(card)) continue;
        const columns = card === "LoadCombination" ? [...LOAD_PRECISION_COLUMNS, "termLoad"] : LOAD_PRECISION_COLUMNS;
        const available = reader.cardTableColumns(card);
        const all = [...available.stored, ...available.computed];
        if (columns.every((name) => all.includes(name))) {
          input.addLoadCardTable(card, packageOf(reader.cardTable(deck, card, columns)));
        }
      }
      if (loads.includes(DEFORMATION_CARD)) {
        putTable("deformations", packageOf(reader.cardTable(deck, DEFORMATION_CARD, DEFORMATION_COLUMNS)));
      }

      // The glued contact, when the Bulk Data has a contact table.
      const hasContactTable = CONTACT_TABLE_CARDS.some((card) => (counts[card] ?? 0) > 0);
      if (hasContactTable && CONTACT_PAIR_QUERIES.every(hasQuery)) {
        for (const name of CONTACT_PAIR_QUERIES) {
          const args = takesParameter(name, "rule") ? { rule: CONTACT_RULE } : {};
          putTable(name, packageOf(query(name, args)));
        }
        if (hasQuery("contactTablesTable")) {
          putTable("contactTablesTable", packageOf(query("contactTablesTable")));
        }
        // The whole surfaces of the bodies: read by the glue by an interface layer (GlueMethod) alone.
        if (input.needsContactFaces() && hasQuery("contactFacesTable")) {
          putTable("contactFacesTable", packageOf(query("contactFacesTable")));
        }
      }

      // The component tables of a condensed analysis.
      if (unitOptions) {
        for (const [name, [queryName, args]] of Object.entries(CONDENSATION_QUERIES)) {
          if (!hasQuery(queryName)) throw new Error(`condensation: the reader has no ${queryName} query`);
          putTable(name, packageOf(query(queryName, args)));
        }
      }

      // The aeroelastic model, when the model has aerodynamic panels.
      const hasAeroPanels = AERO_PANEL_CARDS.some((card) => (counts[card] ?? 0) > 0);
      if (hasAeroPanels) {
        for (const name of AERO_TABLES) {
          if (hasQuery(name)) putTable(name, packageOf(query(name)));
        }
        for (const [card, idColumn] of Object.entries(AERO_CARDS)) {
          if ((counts[card] ?? 0) > 0)
            input.addAeroCardTable(card, idColumn, packageOf(reader.cardTable(deck, card, null)));
        }
        // The monitor points the model declares, with what each one sums resolved.
        if (MONITOR_POINT_CARDS.some((card) => (counts[card] ?? 0) > 0) && hasQuery("aeroMonitorPointsTable"))
          putTable("aeroMonitorPointsTable", packageOf(query("aeroMonitorPointsTable")));
        if (DIRECT_MATRIX_CARDS.some((card) => (counts[card] ?? 0) > 0) && hasQuery("directMatricesTable")) {
          putTable("directMatrixShapes", packageOf(query("directMatricesTable", { detail: "matrices" })));
          putTable("directMatricesTable", packageOf(query("directMatricesTable")));
        }
      }
      const model = input.build();
      if (unitOptions?.units !== "automatic") return model;
      // The automatic units: the solver cuts the model along the elimination tree of its stiffness, the reader says
      // what each unit holds beside its elements, its boundary and its revision stamp.
      try {
        if (!hasQuery("groupRevisions") || !takesParameter("componentBoundaries", "groups"))
          throw new Error("condensation: the reader has no groupRevisions query or no groups in componentBoundaries, " +
            "which the automatic units need");
        const automatic = this.core.automaticUnits(model, { threads: this.defaultThreads, ...unitOptions });
        try {
          const groups = Object.fromEntries(
            automatic.groups().map((group) => [String(group.id), { elements: Array.from(group.elements) }]));
          automatic.apply(model,
            packageOf(query("groupRevisions", { groups, detail: "elements" })),
            packageOf(query("groupRevisions", { groups, detail: "nodes" })),
            packageOf(query("componentBoundaries", { groups })),
            packageOf(query("groupRevisions", { groups })));
        } finally {
          automatic.delete();
        }
      } catch (error) {
        model.delete();
        throw error;
      }
      return model;
    } finally {
      input.delete();
    }
  }

  // settings.condensation runs the analyses of every design point on the condensed path, on the units of the model
  // (read with { condensation: true } for its components, or "automatic" for the units the solver cuts): "automatic"
  // (the solver chooses between the full path and the condensed path) and "recommended" keep full the units a design
  // variable drives, so that a design point changes the interface problem only; "all" or a list of unit IDs condense
  // what they say. It takes the object form
  // of the condensation of run too (fullUnits, retainedNodes, modeCount, memoryMode, cache, cacheModelTag): with a
  // cache, the units the design does not drive are condensed at the first point and read from the cache afterwards.
  // problem.info.condensation says what the plan decided (null on the full path).
  createOptimization(model, declarations = {}, settings = {}) {
    requireKnownKeys(settings, OPTIMIZATION_SETTING_KEYS, "optimization settings");
    requireKnownKeys(settings?.condensation, CONDENSATION_KEYS, "optimization settings.condensation");
    const handle = this.core.createOptimization(model, declarations, { threads: this.defaultThreads, ...settings });
    // The wrapper reads the metadata of the problem: the handle is released when that fails, nobody else holds it.
    try {
      const problem = new OptimizationProblem(handle);
      this.announceDiagnostics(problem.info.condensation);
      return problem;
    } catch (error) { handle.delete(); throw error; }
  }

  // `modelOptions`: the options of modelFromReader (elementFormulation, formulationGeometry...). With
  // settings.condensation the model is read with its component tables; modelOptions.condensation: "automatic" makes
  // its units the automatic ones.
  prepareOptimization(oor, deck, declarations = {}, settings = {}, modelOptions = {}) {
    return this.optimizationFromReader(oor, deck, declarations, settings, modelOptions);
  }
  optimizationFromReader(oor, deck, declarations = {}, settings = {}, modelOptions = {}) {
    const design = oor.designVariables(deck);
    if (design.problems.length || design.notApplied.length)
      throw new Error("the reader cannot export this design: " +
        [...design.problems, ...design.notApplied.map(p => `${p.card} ${p.id}: ${p.reason}`)].join("; "));
    const isCondensed = settings?.condensation !== undefined && settings.condensation !== null &&
      settings.condensation !== "none";
    const model = this.modelFromReader(oor, deck,
      isCondensed && modelOptions.condensation === undefined ? { ...modelOptions, condensation: true } : modelOptions);
    try {
      return this.createOptimization(model, {
        ...declarations, tables: { ...oor.optimizationTables(deck), ...declarations.tables },
      }, settings);
    } finally { model.delete(); }
  }

  // The cards and fields of the model the analysis cannot take (refusals) or will not use (ignored), found in one pass.
  // analysis: "statics", "modes" or "buckling".
  checkSupport(model, analysis = "statics") {
    return model.checkSupport(analysis);
  }

  // Runs an analysis ("statics", "modes", "buckling" or "aeroelastic") on a model.
  // settings: { subcases?: number[], memoryBytes?: number, threads?: number, condensation?, eigenSolver?,
  // externalUnits?, envelopes?, keepsCaseTables?: boolean, cornerResults?: boolean }; another key throws a
  // TypeError that lists these. cornerResults: the corner rows of the shells in the stress, strain and force tables
  // whatever the requests of the model write (true: with them; false: the centre rows only); not given, the requests
  // decide, and a model in MixedHybridFormulation writes them unless a request asks for the centre rows only.
  // condensation (a model read with its units, { condensation: true } or "automatic"): "automatic" (the solver
  // chooses between the full path and the condensed path, and says which and why in the result's condensation.path
  // and pathChoice), "all", "recommended" (every unit but those whose
  // condensed stiffness would cost more than their interior), or { units: "all" | "recommended" | unitIds,
  // fullUnits?: unitIds, retainedNodes?: gridIds, modeCount?: number, memoryMode?: "auto" | "speed" | "low_memory",
  // cache?: CondensationCache, cacheModelTag?: string }; the units are those of the model: the components of the
  // reader, or its automatic units (modelFromReader's condensation: "automatic"). Statics and the
  // trim condense their units statically; modes and buckling reduce them by Craig-Bampton (modeCount fixed-interface
  // modes per unit, 0: those below a cut-off).
  // eigenSolver (modes and buckling on the full path): "lanczos" (the default), "substructuring" (approximate roots,
  // far less memory and time on a large model) or "outOfCore" (the Lanczos solver with its factor in scratch files),
  // or { solver, scratchFolder?: string, cutoffFactor?: number }.
  // Gives { nodalTables, elementTables, gridPointForces, eigenvalues, diagnostics, condensation } (condensation: null,
  // or { condensedUnits, fullUnits, interfaceDofs, note } when a condensation was asked). The warnings and information
  // of the run are also shown on the console (announceDiagnostics).
  run(model, analysis = "statics", settings = {}) {
    requireKnownKeys(settings, RUN_SETTING_KEYS, "run settings");
    requireKnownKeys(settings?.condensation, CONDENSATION_KEYS, "run settings.condensation");
    if (typeof settings?.eigenSolver === "object")
      requireKnownKeys(settings.eigenSolver, EIGEN_SOLVER_KEYS, "run settings.eigenSolver");
    return this.announceDiagnostics(
      this.core.runAnalysis(model, analysis, { threads: this.defaultThreads, ...settings }));
  }

  // Whether run(model, analysis, settings) fits the memory it may use, without running it: the model of the analysis
  // is built and its factorisations analysed, nothing is assembled nor factorised (the time of the "setup" stage of
  // a run). settings: those of run (the memory is settings.memoryBytes, or what the module may still grow to).
  // Gives { budgetBytes, dofs, solvedDofs, full, condensed, path, pathChoice, fits, advice, diagnostics, seconds }:
  // full and condensed are { estimated, memoryBytes, fits, terms: [{ name, bytes }], note }, memoryBytes the
  // smallest budget the path is estimated to run in and terms what it holds at its peak; path is the path the run
  // takes ("full" or "condensed") and fits its verdict (null when that path has no estimate: its note says why);
  // advice says what to do in a sentence. The condensed path is estimated for statics, on a model read with its
  // units; docs/memory-estimate.md gives the estimates beside the measurements.
  estimate(model, analysis = "statics", settings = {}) {
    requireKnownKeys(settings, RUN_SETTING_KEYS, "estimate settings");
    requireKnownKeys(settings?.condensation, CONDENSATION_KEYS, "estimate settings.condensation");
    if (typeof settings?.eigenSolver === "object")
      requireKnownKeys(settings.eigenSolver, EIGEN_SOLVER_KEYS, "estimate settings.eigenSolver");
    return this.core.estimateRun(model, analysis, { threads: this.defaultThreads, ...settings });
  }

  // Runs "statics" or "modes" of the residual structure `residual` (a Model) with superelements upstream of it:
  // parts is [{ id, model, boundary: [[partPoint, residualPoint], ...] }], each part a Model read with the residual's
  // Case Control (its subcases select the sets of its own model), its boundary points the points it shares with the
  // residual structure. Gives { superelements: [{ id, nodalTables, elementTables, eigenvalues }], diagnostics }, the
  // residual structure (id 0) first.
  runSuperelements(residual, parts, analysis = "statics", settings = {}) {
    requireKnownKeys(settings, SUPERELEMENT_SETTING_KEYS, "runSuperelements settings");
    return this.announceDiagnostics(
      this.core.runSuperelements(residual, parts, analysis, { threads: this.defaultThreads, ...settings }));
  }

  // A condensation cache shared by the analyses given it (settings.condensation.cache): a unit found in it is not
  // condensed again, with the same results to the bit. options: { memoryBytes?: the size of its entries in memory
  // (default 512 MiB), folder?: a folder of the file system of the module where its entries are files too, maxBytes?,
  // recoveryMaxBytes?, maxAgeSeconds?: the limits of that folder }. The file system of the module lives in memory
  // unless the application mounts another one (solver.core.FS): a folder outlives the cache object, not the module.
  // .statistics() gives { memoryHits, diskHits, misses, stores, refusedStores, evictions, refusedFiles, bytesRead,
  // bytesWritten, missCauses }; .info() what it holds; .clear(filter?) removes entries; .verify() lists the files that
  // do not read back; .folder() its folder or null; .delete() releases it.
  condensationCache(options = {}) {
    requireKnownKeys(options, CACHE_OPTION_KEYS, "condensationCache options");
    return this.core.condensationCache(options ?? {});
  }
}
