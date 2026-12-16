// The design derivatives of a static aeroelastic trim beside a plain lattice: a weighting of the forces, pressures
// given beside the lattice's, the user-defined vectors of a controller, a scheduled control surface and slender bodies
// below and above Mach 1. Each gradient of the native path is checked against central differences of the whole
// analysis: the trim of the design point moved along one variable at a time.
import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";

const CHORD = 1;
const SPAN = 2;
const CHORD_CELLS = 2;
const SPAN_CELLS = 4;
const BOXES_A_STRIP = 4;
const BOX_COUNT = 4 * BOXES_A_STRIP;
const K_SET = 2 * BOX_COUNT; // two rows a box in a weighting matrix: its force, then its moment
const PRESSURE = 10;

const real = (value) => Number.isInteger(value) ? `${value}.` : `${value}`;
const nodeOf = (i, j) => 1 + i + (CHORD_CELLS + 1) * j;
const TIP_NODE = nodeOf(CHORD_CELLS, SPAN_CELLS);
const boxOf = (strip, c) => 100 + BOXES_A_STRIP * strip + c;
const TRAILING = [0, 1, 2, 3].map((strip) => boxOf(strip, BOXES_A_STRIP - 1));

// The variable fields of an AeroTrim card from its label and value pairs, the field after the second pair (the
// equivalent aspect ratio) left blank.
function trimFields(pairs) {
  return [...pairs.slice(0, 4), ...(pairs.length > 4 ? ["", ...pairs.slice(4)] : [])].join(";");
}

// A plate of the planform, its root on a slide along z held by the support of the trim at grid point 1, with a mass
// at its tip: the trim finds the angle of attack that carries the weight at the acceleration of the card. `trim`: the
// pairs after the acceleration (the angle of attack is free unless listed), `extra` the cards a case adds, `root` the
// components the constraint list holds at the root.
function slidingWing({ trim = [], extra = [], caseLines = [], mach = 0.3, root = "12456" } = {}) {
  const bulk = [];
  const nodes = [];
  for (let j = 0; j <= SPAN_CELLS; ++j)
    for (let i = 0; i <= CHORD_CELLS; ++i) {
      nodes.push(nodeOf(i, j));
      bulk.push(`Node;${nodeOf(i, j)};;${real(i * CHORD / CHORD_CELLS)};${real(j * SPAN / SPAN_CELLS)};0.`);
    }
  for (let j = 0; j < SPAN_CELLS; ++j)
    for (let i = 0; i < CHORD_CELLS; ++i)
      bulk.push(`ShellQuad4;${1 + i + CHORD_CELLS * j};1;${nodeOf(i, j)};${nodeOf(i + 1, j)};${nodeOf(i + 1, j + 1)};` +
        `${nodeOf(i, j + 1)}`);
  bulk.push("ShellProp;1;1;0.02;1;;1", "IsoMat;1;1.e6;;0.3;1.",
    `SinglePointConstrList;1;${root};${Array.from({ length: CHORD_CELLS + 1 }, (_, i) => nodeOf(i, 0)).join(";")}`,
    "FreeBodySupport;1;3", `PointMassInertia;900;${TIP_NODE};0;0.5`, "Parameter;AutoSingularityConstr;Yes",
    `AeroStaticParams;;;${real(CHORD)};${real(SPAN)};${real(CHORD * SPAN)}`, "AeroLiftingPanelProp1;10",
    `AeroLiftingPanel1;100;10;;4;${BOXES_A_STRIP};;;1;0.;0.;0.;${real(CHORD)};0.;${real(SPAN)};0.;${real(CHORD)}`,
    `IdListSet1;50;${nodes.join(";")}`, "AeroSurfaceSpline1;60;100;100;115;50",
    "AeroRigidTrimVariable;70;AngleOfAttack", "AeroRigidTrimVariable;71;RigidAccelZ",
    `AeroTrim;5;${real(mach)};${real(PRESSURE)};${trimFields(["RigidAccelZ", 1, ...trim])}`, ...extra);
  return ["[executive]", "SolutionSequence;144", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "TrimSelection;5", ...caseLines, "[model]", ...bulk, ""].join("\n");
}

// A flap on the trailing boxes, its hinge line at three quarters of the chord along the span (the y axis of system 7).
const FLAP = ["RectFrame2;7;;0.75;0.;0.;0.75;0.;1.;1.75;0.;0.", `AeroBoxList;26;${TRAILING.join(";")}`,
  "AeroControlSurface;80;Flap;7;26"];
// A weighting matrix of the k set by position: each force row its own factor, which also puts a moment on its box.
const WEIGHTING = [`DirectMatrix;AeroWeightingMatrix;0;1;1;0;${K_SET};${K_SET}`,
  ...Array.from({ length: K_SET }, (_, k) => `DirectMatrix;AeroWeightingMatrix;${k + 1};${k + 1};` +
    (k % 2 === 0 ? `${real(1 + 0.02 * (k + 1))};0.03` : "1."))];
// A matrix of one column on the boxes of the j set, the same value on each.
const uniformMatrix = (name, value) => [`DirectMatrix;${name};0;2;1;0;${BOX_COUNT};1`,
  `DirectMatrix;${name};1;1;${real(value)};Through;${BOX_COUNT}`];
// A controller of magnitude 2 in its control vector, with a downwash, pressures and a force on the tip of the structure
// (`perPressure`: a force per unit dynamic pressure).
const controller = (perPressure) => ["AeroController;90;Camber", "AeroControlVector;95;Camber;2.",
  ...uniformMatrix("WCAMB", 0.1), "AeroDownwash;0.3;Asymmetric;Asymmetric;95;WCAMB",
  ...uniformMatrix("PCAMB", 0.2), "AeroPressureVector;0.3;Asymmetric;Asymmetric;95;PCAMB",
  `PointForceLoad;9;${TIP_NODE};;0.4;0.;0.;1.`,
  `AeroForceVector;0.3;Asymmetric;Asymmetric;95;Structure;9;;${perPressure ? "PerDynamicPressure" : ""}`];

const THICKNESS = { id: 1, targetKind: "property", targetCard: "ShellProp", targetId: 1, field: "thickness",
  terms: [{ variableId: 1, coefficient: 1 }] };
const DENSITY = { id: 2, targetKind: "material", targetCard: "IsoMat", targetId: 1, field: "density",
  terms: [{ variableId: 2, coefficient: 1 }] };
const WING_VARIABLES = [{ id: 1, initialValue: 0.02, lower: 0.01, upper: 0.04 },
  { id: 2, initialValue: 1, lower: 0.5, upper: 2 }];

// The responses of a free trim of the sliding wing: the angle of attack, the tip deflection, the lift and pitching
// moment slopes of the angle (restrained and free), a box force, a box pressure, and `more`.
const wingResponses = (more = []) => [
  { id: 1, type: "TrimVariable", attributeA: 70 },
  { id: 2, type: "Displacement", attributeA: 3, targets: [TIP_NODE] },
  { id: 3, type: "StabilityDerivative", attributeA: 70, attributeB: 1, targets: [3] },
  { id: 4, type: "StabilityDerivative", attributeA: 70, attributeB: 0, targets: [5] },
  { id: 5, type: "AeroBoxForce", attributeA: boxOf(3, 1) },
  { id: 6, type: "AeroPressure", attributeA: boxOf(2, 3) }, ...more];

// The optimisation problem of the model `text` with `variables`, `relations` and `responses`, given to `body`; the
// static aeroelastic subcases `subcases` analysed.
function withProblem(text, { variables, relations, responses }, body, subcases = [1]) {
  const name = `/work/trim-design-${withProblem.count = (withProblem.count ?? 0) + 1}.oos`;
  oor.writeFile(name, text);
  const deck = oor.readModel(name, { strict: true });
  let model, problem;
  try {
    model = solver.modelFromReader(oor, deck);
    problem = solver.createOptimization(model, { variables, relations, responses },
      { analyses: { aeroelastic: subcases } });
    return body(problem);
  } finally { problem?.delete(); model?.delete(); deck.delete(); }
}

// Checks every gradient of the native path at the initial point against central differences of the analysis with
// the steps `step` times each variable; returns the gradients (one row of the variables a response item).
function checkGradients(text, declarations, { step = 1e-5, tolerance = 1e-6, subcases = [1] } = {}) {
  return withProblem(text, declarations, (problem) => {
    const x = declarations.variables.map((variable) => variable.initialValue);
    const n = x.length;
    const point = problem.evaluate();
    try {
      const gradients = point.gradients();
      assert.equal(gradients.report.analysisPerturbations, 0, "the gradients are those of the native path");
      const values = point.values().responses;
      for (let column = 0; column < n; ++column) {
        const h = step * x[column];
        const plus = problem.evaluate(x.map((value, i) => i === column ? value + h : value));
        const minus = problem.evaluate(x.map((value, i) => i === column ? value - h : value));
        try {
          const a = plus.values().responses, b = minus.values().responses;
          gradients.responses.forEach((response, r) => {
            for (let item = 0; item < response.itemCount; ++item) {
              const expected = (a[r].values[item] - b[r].values[item]) / (2 * h);
              const actual = response.values[item * n + column];
              const scale = Math.abs(expected) + Math.abs(values[r].values[item]) / Math.abs(x[column]);
              assert.ok(Math.abs(actual - expected) <= tolerance * scale,
                `response ${response.id} item ${item} variable ${column + 1}: ${actual} for ${expected}`);
            }
          });
        } finally { plus.delete(); minus.delete(); }
      }
      return gradients;
    } finally { point.delete(); }
  }, subcases);
}

// The step of the products that difference the native gradients (HESSIAN_GRADIENT_STEP_RELATIVE in
// src/api/OptimizationDerivatives.cpp): 1e-4 times the variable, and at least 1e-4.
const GRADIENT_DIFFERENCE_STEP = 1e-4;

// Checks the Hessian of the weighted sum of the response items (`weights`: per response ID, one weight an item) at the
// initial point, by its products with the unit directions, against central differences of the native gradients. The
// products come from the trim tangents when `tangents`, else from differences of the native gradients: the first are
// checked against differences of steps 1e-4 times each variable, the second against differences of their own steps,
// which they must equal (their truncation error is that of their step).
function checkHessian(text, declarations, weights, { tangents, subcases = [1] }) {
  withProblem(text, declarations, (problem) => {
    const x = declarations.variables.map((variable) => variable.initialValue);
    const n = x.length;
    const point = problem.evaluate();
    try {
      const identity = Array.from({ length: n * n }, (_, i) => +(Math.floor(i / n) === i % n));
      const product = point.hessianVector({ responses: weights }, identity, n);
      assert.equal(product.report.usesTrimTangents, tangents, product.report.hessianBlocksReason);
      const hessian = product.values;
      assert.ok(hessian.some((value) => Math.abs(value) > 1e-12), "the fixture must have a curvature");
      const largest = Math.max(...Array.from(hessian, Math.abs));
      const tolerance = tangents ? 1e-5 : 1e-7;
      for (let column = 0; column < n; ++column) {
        const h = tangents ? 1e-4 * x[column] : GRADIENT_DIFFERENCE_STEP * Math.max(1, Math.abs(x[column]));
        const plus = problem.evaluate(x.map((value, i) => i === column ? value + h : value));
        const minus = problem.evaluate(x.map((value, i) => i === column ? value - h : value));
        try {
          const a = plus.gradients().responses, b = minus.gradients().responses;
          for (let row = 0; row < n; ++row) {
            let expected = 0;
            a.forEach((response, r) => (weights[response.id] ?? []).forEach((weight, item) => {
              expected += weight * (response.values[item * n + row] - b[r].values[item * n + row]) / (2 * h);
            }));
            const actual = hessian[row * n + column];
            assert.ok(Math.abs(actual - expected) <= tolerance * (Math.abs(expected) + largest),
              `row ${row + 1} column ${column + 1}: ${actual} for ${expected}`);
          }
        } finally { plus.delete(); minus.delete(); }
      }
    } finally { point.delete(); }
  }, subcases);
}

// Whether a gradient row moves: the fixture must give the derivatives something to check.
function assertMoves(gradients, id) {
  const response = gradients.responses.find((candidate) => candidate.id === id);
  assert.ok(Array.from(response.values).some((value) => Math.abs(value) > 1e-9), `response ${id} moves`);
}

const WING = { variables: WING_VARIABLES, relations: [THICKNESS, DENSITY] };

test("the design derivatives of a trim hold with a weighting of the forces and pressures given beside them", () => {
  const text = slidingWing({ trim: ["Flap", 0.05],
    extra: [...FLAP, ...WEIGHTING, ...uniformMatrix("AeroPressureMatrix", 0.05)] });
  const gradients = checkGradients(text, { ...WING,
    responses: wingResponses([{ id: 7, type: "HingeMoment", attributeA: 80 }]) });
  [1, 2, 3, 4, 5, 6, 7].forEach((id) => assertMoves(gradients, id));
});

for (const weighted of [false, true])
  test(`the design derivatives of a trim hold with the user-defined vectors of a controller, weighted=${weighted}`,
    () => {
      for (const perPressure of [false, true]) {
        const text = slidingWing({ trim: ["Camber", 0.5],
          extra: [...controller(perPressure), ...(weighted ? WEIGHTING : [])] });
        // The coefficients of the controller deform the structure with its force on the tip.
        const gradients = checkGradients(text, { ...WING, responses: wingResponses([
          { id: 7, type: "StabilityDerivative", attributeA: 90, attributeB: 1, targets: [3] },
          { id: 8, type: "StabilityDerivative", attributeA: 90, attributeB: 0, targets: [5] }]) });
        [1, 2, 3, 5, 7, 8].forEach((id) => assertMoves(gradients, id));
      }
    });

test("the design derivatives of a trim along its dynamic pressure take the force vectors per unit of it", () => {
  const text = slidingWing({ trim: ["Camber", 0.5], extra: [...controller(true), ...WEIGHTING] });
  checkGradients(text, {
    variables: [WING_VARIABLES[0], { id: 2, initialValue: PRESSURE, lower: 5, upper: 20 }],
    relations: [THICKNESS, { id: 2, targetKind: "trim", targetCard: "AeroTrim", targetId: 5,
      field: "dynamicPressure", terms: [{ variableId: 2, coefficient: 1 }] }],
    responses: wingResponses([{ id: 7, type: "StabilityDerivative", attributeA: 90, attributeB: 1, targets: [3] }]),
  });
});

// A controller of magnitude 2 whose force is given on the aerodynamic mesh: on every box a force and a moment per unit
// dynamic pressure (a column of the k set by box ID, a force growing along the boxes).
const MESH_TERMS = Array.from({ length: BOX_COUNT },
  (_, k) => `${100 + k};3;${real(0.02 + 0.001 * k)};;${100 + k};5;0.001`);
const MESH_CONTROLLER = ["AeroController;90;Camber", "AeroControlVector;95;Camber;2.",
  "DirectMatrixAeroK;FCAMB;0;9;1;0;;1", `DirectMatrixAeroK;FCAMB;1;1;${MESH_TERMS.join(";;")}`,
  "AeroForceVector;0.3;Asymmetric;Asymmetric;95;AeroMesh;;FCAMB"];

test("the design derivatives of a trim hold with a force vector on the aerodynamic mesh, along q too", () => {
  const meshWing = (extra) => slidingWing({ trim: ["Flap", 0.05, "Camber", 0.5],
    extra: [...FLAP, ...MESH_CONTROLLER, ...extra] });
  const responses = wingResponses([{ id: 7, type: "StabilityDerivative", attributeA: 90, attributeB: 1, targets: [3] },
    { id: 8, type: "HingeMoment", attributeA: 80 }]);
  for (const extra of [[], WEIGHTING]) {
    const gradients = checkGradients(meshWing(extra), { ...WING, responses });
    [1, 2, 3, 5, 7, 8].forEach((id) => assertMoves(gradients, id));
  }
  checkGradients(meshWing([]), {
    variables: [WING_VARIABLES[0], { id: 2, initialValue: PRESSURE, lower: 5, upper: 20 }],
    relations: [THICKNESS, { id: 2, targetKind: "trim", targetCard: "AeroTrim", targetId: 5,
      field: "dynamicPressure", terms: [{ variableId: 2, coefficient: 1 }] }],
    responses,
  });
});

test("the design derivatives of a trim move a scheduled control surface along the slope of its schedule", () => {
  // The flap goes from 0.1 radian at an angle of -0.1 to 0 at 0, then to 0.3 at 0.1: the trim sits on the second
  // line, of slope 3.
  const text = slidingWing({ caseLines: ["ControlScheduleSelection;40"], extra: [...FLAP,
    "AeroFactorList;31;-0.1;0.;0.1", "AeroFactorList;32;0.1;0.;0.3", "AeroControlSchedule;40;80;31;;32"] });
  const gradients = checkGradients(text, { ...WING, responses: wingResponses([
    { id: 7, type: "TrimVariable", attributeA: 80 }, { id: 8, type: "HingeMoment", attributeA: 80 }]) });
  const angle = gradients.responses.find((response) => response.id === 1).values;
  const flap = gradients.responses.find((response) => response.id === 7).values;
  angle.forEach((value, i) => assert.ok(Math.abs(flap[i] - 3 * value) <= 1e-12 * Math.abs(value)));
  [1, 2, 3, 7, 8].forEach((id) => assertMoves(gradients, id));
});

// The trailing edge grid points as the structure of the flap (with the mass at the tip among them): its hinge moment
// is that of the air on its boxes less that of their inertia, whose mass moves with the thickness and the density.
const FLAP_NODES = Array.from({ length: SPAN_CELLS + 1 }, (_, j) => nodeOf(CHORD_CELLS, j));
const FLAP_STRUCTURE = [`IdListSet1;61;${FLAP_NODES.join(";")}`, "AeroControlSurfaceNodes;5;Flap;61"];
// The sliding wing with its flap structure, the acceleration given (the angle of attack free) or free (the angle
// given): the second moves the acceleration, and the inertia of the flap with it, along the design.
const flapWing = (freeAcceleration) => {
  const text = slidingWing({ trim: ["Flap", 0.05], extra: [...FLAP, ...FLAP_STRUCTURE] });
  return freeAcceleration ? text.replace("RigidAccelZ;1;Flap;0.05", "AngleOfAttack;0.05;Flap;0.05") : text;
};
const HINGE_RESPONSES = [{ id: 7, type: "HingeMoment", attributeA: 80 },
  { id: 8, type: "Displacement", attributeA: 3, targets: [TIP_NODE] }];

test("the design derivatives of a hinge moment take away the inertia of the structure of its control surface", () => {
  for (const freeAcceleration of [false, true]) {
    const gradients = checkGradients(flapWing(freeAcceleration), { ...WING, responses: HINGE_RESPONSES });
    [7, 8].forEach((id) => assertMoves(gradients, id));
  }
  // Along the dynamic pressure the air's part is a product of q, the inertia's is not.
  checkGradients(flapWing(true), {
    variables: [WING_VARIABLES[0], { id: 2, initialValue: PRESSURE, lower: 5, upper: 20 }],
    relations: [THICKNESS, { id: 2, targetKind: "trim", targetCard: "AeroTrim", targetId: 5,
      field: "dynamicPressure", terms: [{ variableId: 2, coefficient: 1 }] }],
    responses: HINGE_RESPONSES,
  });
});

// A king post under the trailing edge: two rods from the root and from the tip to a grid point below the middle of the
// span, and the post from there up to the wing, of a material that expands. The three make the truss statically
// indeterminate (two rods alone would let their joint move freely): heated, they bend the wing, by forces E·A·α·ΔT
// that move with their area.
const POST_NODE = 900;
const POST = [`Node;${POST_NODE};;${real(CHORD)};${real(SPAN / 2)};-0.5`,
  `Rod2;501;5;${nodeOf(CHORD_CELLS, 0)};${POST_NODE}`, `Rod2;502;5;${POST_NODE};${TIP_NODE}`,
  `Rod2;503;5;${nodeOf(CHORD_CELLS, SPAN_CELLS / 2)};${POST_NODE}`, "RodProp;5;2;0.01",
  "IsoMat;2;1.e6;;0.3;0.;1.e-5;0."];
const ROD_AREA = { id: 2, targetKind: "property", targetCard: "RodProp", targetId: 5, field: "area",
  terms: [{ variableId: 2, coefficient: 1 }] };

test("the design derivatives of a trim hold with thermal loads that move with the design", () => {
  const RISE = 10;
  const text = slidingWing({ caseLines: ["TemperatureSelection;7;TemperatureLoadPart"], extra: [...POST,
    "DefaultTemperatureLoad;7;0.", `NodeTemperatureLoad;7;${nodeOf(CHORD_CELLS, 0)};${real(RISE)};` +
      `${POST_NODE};${real(RISE)};${TIP_NODE};${real(RISE)}`] });
  // The stress and force of a heated rod read its temperature: E·(ε − α·ΔT).
  const gradients = checkGradients(text, {
    variables: [WING_VARIABLES[0], { id: 2, initialValue: 0.01, lower: 0.005, upper: 0.02 }],
    relations: [THICKNESS, ROD_AREA],
    responses: wingResponses([{ id: 7, type: "Stress", propertyType: "Elements", attributeA: 2, targets: [502] },
      { id: 8, type: "Force", propertyType: "Elements", attributeA: 2, targets: [501] }]),
  });
  [1, 2, 3, 5, 7, 8].forEach((id) => assertMoves(gradients, id));
});

test("the design derivatives of a trim hold with a rigid strut that expands", () => {
  // The rod under the tip stops at a rigid bar that goes on to the tip and grows under the temperature.
  const HEAD = 901, expanding = POST.map((card) => card.replace(`502;5;${POST_NODE};${TIP_NODE}`, `502;5;${POST_NODE};${HEAD}`));
  const text = slidingWing({ caseLines: ["TemperatureSelection;7;TemperatureLoadPart"], extra: [...expanding,
    `Node;${HEAD};;${real(CHORD)};${real(0.75 * SPAN)};-0.25`,
    `RigidBar;950;${TIP_NODE};${HEAD};123456;;;123456;2.e-4;0.`, "DefaultTemperatureLoad;7;10."] });
  const gradients = checkGradients(text, {
    variables: [WING_VARIABLES[0], { id: 2, initialValue: 0.01, lower: 0.005, upper: 0.02 }],
    relations: [THICKNESS, ROD_AREA],
    responses: wingResponses([{ id: 7, type: "Stress", propertyType: "Elements", attributeA: 2, targets: [502] }]),
  });
  [1, 2, 3, 5, 7].forEach((id) => assertMoves(gradients, id));
});

test("the design derivatives of a trim hold with enforced displacements, by the load set and the constraints", () => {
  // The root pitched by an enforced rotation about the y axis: the wing's incidence changes from its root outwards.
  const rootNodes = Array.from({ length: CHORD_CELLS + 1 }, (_, i) => nodeOf(i, 0));
  const byLoadSet = slidingWing({ caseLines: ["StaticLoadSelection;9"],
    extra: rootNodes.map((node) => `EnforcedMotionConstr;9;${node};5;0.01`) });
  const byConstraint = slidingWing({ root: "1246",
    extra: rootNodes.map((node) => `SinglePointConstr;1;${node};5;0.01`) });
  for (const text of [byLoadSet, byConstraint]) {
    const gradients = checkGradients(text, { ...WING, responses: wingResponses() });
    [1, 2, 3, 5, 6].forEach((id) => assertMoves(gradients, id));
  }
});

// An elastic wing of 2 x 4 boxes from the surface of a body of radius 0.5 outwards, and the body on a beam clamped at
// its middle: slender elements carried by the beam, an interference tube cut finely beside the wing. Both deform: the
// thickness of the wing and the bending inertia of the beam are the design variables. `extra`: more cards.
function wingBody(mach, extra = []) {
  const radius = 0.5;
  const nodes = [];
  const bulk = [];
  for (let j = 0; j <= SPAN_CELLS; ++j)
    for (let i = 0; i <= CHORD_CELLS; ++i) {
      nodes.push(nodeOf(i, j));
      bulk.push(`Node;${nodeOf(i, j)};;${real(i * CHORD / CHORD_CELLS)};${real(radius + j * SPAN / SPAN_CELLS)};0.`);
    }
  for (let j = 0; j < SPAN_CELLS; ++j)
    for (let i = 0; i < CHORD_CELLS; ++i)
      bulk.push(`ShellQuad4;${1 + i + CHORD_CELLS * j};1;${nodeOf(i, j)};${nodeOf(i + 1, j)};${nodeOf(i + 1, j + 1)};` +
        `${nodeOf(i, j + 1)}`);
  const beam = [-3, -1.25, 0.5, 2.25, 4];
  beam.forEach((x, k) => bulk.push(`Node;${21 + k};;${real(x)};0.;0.`));
  for (let k = 0; k + 1 < beam.length; ++k) bulk.push(`Bar2;${41 + k};2;${21 + k};${22 + k};;0.;1.;0.`);
  const tube = [-3, -1, -0.5, 0, 0.25, 0.5, 0.75, 1, 1.5, 2.5, 4];
  bulk.push("ShellProp;1;1;0.02;1;;1", "IsoMat;1;1.e6;;0.3;1.", "BarProp;2;1;0.05;0.002;0.002;0.004",
    `SinglePointConstrList;1;123456;${Array.from({ length: CHORD_CELLS + 1 }, (_, i) => nodeOf(i, 0)).join(";")};23`,
    "Parameter;AutoSingularityConstr;Yes", `AeroStaticParams;;;${real(CHORD)};${real(SPAN)};${real(CHORD * SPAN)}`,
    "AeroLiftingPanelProp1;10",
    `AeroLiftingPanel1;100;10;;4;${BOXES_A_STRIP};;;1;0.;${real(radius)};0.;${real(CHORD)};0.;` +
      `${real(radius + SPAN)};0.;${real(CHORD)}`,
    `IdListSet1;50;${nodes.join(";")}`, "AeroSurfaceSpline1;60;100;100;115;50",
    `AeroBodyProp2;300;ZDirection;${real(radius)};1.;302;;303;;1;${tube.length - 1}`,
    "AeroFactorList;302;0.;0.3;0.45;0.5;0.5;0.5;0.5;0.5", "AeroFactorList;303;45.;135.;225.;315.",
    "AeroBody2;3001;300;;7;;;304;1;-3.;0.;0.;7.",
    `AeroFactorList;304;${tube.map((x) => real((x + 3) / 7)).join(";")}`, "IdListSet1;51;21;22;23;24;25",
    "AeroBeamSpline2;61;3001;3001;3007;51;0.;1.;;-1.;-1.", "AeroRigidTrimVariable;70;AngleOfAttack",
    `AeroTrim;5;${real(mach)};${real(PRESSURE)};AngleOfAttack;0.05`, ...extra);
  return ["[executive]", "SolutionSequence;144", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "TrimSelection;5", "[model]", ...bulk, ""].join("\n");
}

// A weighting of the forces of the boxes and of the slender elements of `wingBody` (16 boxes and 7 elements), by
// position: a weight a little different on each row.
const BODY_K_SET = 2 * (16 + 7);
const BODY_WEIGHTING = [`DirectMatrix;AeroWeightingMatrix;0;1;1;0;${BODY_K_SET};${BODY_K_SET}`,
  ...Array.from({ length: BODY_K_SET }, (_, k) => `DirectMatrix;AeroWeightingMatrix;${k + 1};${k + 1};` +
    `${real(1 + 0.02 * ((k % 5) - 2))}`)];

for (const [mach, weighted] of [[0.3, false], [1.4, false], [0.3, true]])
  test(`the design derivatives of a trim hold with a slender body and its interference at Mach ${mach}` +
    `${weighted ? ", with a weighting of the forces" : ""}`, () => {
    const inertia = (field, id) => ({ id, targetKind: "property", targetCard: "BarProp", targetId: 2, field,
      terms: [{ variableId: 2, coefficient: 1 }] });
    const gradients = checkGradients(wingBody(mach, weighted ? BODY_WEIGHTING : []), {
      variables: [WING_VARIABLES[0], { id: 2, initialValue: 0.002, lower: 0.001, upper: 0.004 }],
      relations: [THICKNESS, inertia("bendingInertia1", 2), inertia("bendingInertia2", 3)],
      responses: [
        { id: 1, type: "Displacement", attributeA: 3, targets: [TIP_NODE] },
        { id: 2, type: "Displacement", attributeA: 3, targets: [25] },
        { id: 3, type: "StabilityDerivative", attributeA: 70, attributeB: 1, targets: [3] },
        { id: 4, type: "StabilityDerivative", attributeA: 70, attributeB: 1, targets: [5] },
        { id: 5, type: "AeroBoxForce", attributeA: 3007 },
        { id: 6, type: "AeroBoxForce", attributeA: boxOf(3, 1) },
      ],
    });
    [1, 2, 3, 4, 5, 6].forEach((id) => assertMoves(gradients, id));
  });

// --- Divergence pressures -------------------------------------------------------------------------------------------

// A rigid wing that pivots at mid-chord on a pitch spring (the case of divergence.mjs): one degree of freedom, whose
// divergence pressure is the spring over the pitching moment of a unit angle of attack about the pivot, q_D = k / m,
// so that dq_D/dk = q_D / k exactly. Subcase 1 has a trim and the divergence analysis, subcase 2 the divergence alone,
// at a Mach number below 1 and one above.
const SPRING = 1000;
function pivotedWing() {
  return ["[executive]", "SolutionSequence;144", "[case]", "SinglePointConstrSelection;1", "SubcaseStart;1",
    "TrimSelection;5", "DivergenceSelection;7", "SubcaseStart;2", "DivergenceSelection;7", "[model]",
    "Node;1;;0.;0.;0.", `Node;2;;${real(CHORD)};0.;0.`, `Node;3;;${real(CHORD)};${real(SPAN)};0.`,
    `Node;4;;0.;${real(SPAN)};0.`, `Node;10;;${real(CHORD / 2)};${real(SPAN / 2)};0.`,
    "RigidBodyStar;90;10;123456;1;2;3;4", "SinglePointConstrList;1;12346;10", `SpringDofInline;20;${real(SPRING)};10;5`,
    `AeroStaticParams;;;${real(CHORD)};${real(SPAN)};${real(CHORD * SPAN)}`, "AeroLiftingPanelProp1;10",
    `AeroLiftingPanel1;100;10;;4;4;;;1;0.;0.;0.;${real(CHORD)};0.;${real(SPAN)};0.;${real(CHORD)}`,
    "IdListSet1;50;1;2;3;4", "AeroSurfaceSpline1;60;100;100;115;50", "AeroRigidTrimVariable;70;AngleOfAttack",
    "AeroTrim;5;0.3;100.;AngleOfAttack;0.05", "AeroDivergence;7;1;0.3;1.5", ""].join("\n");
}
const SPRING_STIFFNESS = { id: 1, targetKind: "element", targetCard: "SpringDofInline", targetId: 20,
  field: "stiffness", terms: [{ variableId: 1, coefficient: 1 }] };

const PIVOTED = {
  variables: [{ id: 1, initialValue: SPRING, lower: 500, upper: 2000 }], relations: [SPRING_STIFFNESS],
  responses: [{ id: 1, type: "Divergence", attributeA: 1 },
    { id: 2, type: "Divergence", attributeA: 1, attributeB: 1.5 },
    // The pitching moment: the lift goes into the held plunge of the pivot, no load of the structure.
    { id: 3, type: "StabilityDerivative", attributeA: 70, attributeB: 1, targets: [5] }],
};

test("the derivative of a divergence pressure along a pitch spring is the pressure over the spring", () => {
  withProblem(pivotedWing(), PIVOTED, (problem) => {
    const point = problem.evaluate();
    try {
      const values = point.values().responses;
      const gradients = point.gradients();
      assert.equal(gradients.report.analysisPerturbations, 0);
      // Blank attributeB: an item per subcase and Mach number, the trim's subcase then the divergence alone.
      const all = values.find((response) => response.id === 1);
      assert.deepEqual(Array.from(all.items, (item) => [item.subcase, item.entity, item.component]),
        [[1, 1, 1], [1, 1, 2], [2, 1, 1], [2, 1, 2]]);
      assert.deepEqual(Array.from(values.find((response) => response.id === 2).values),
        [all.values[1], all.values[3]]);
      const rates = gradients.responses.find((response) => response.id === 1).values;
      all.values.forEach((pressure, i) => assert.ok(Math.abs(rates[i] - pressure / SPRING) <= 1e-9 * pressure / SPRING,
        `item ${i}: ${rates[i]} for ${pressure / SPRING}`));
    } finally { point.delete(); }
  }, [1, 2]);
  // And against the differences of the analysis, with the coefficient of the trim beside them.
  [1, 2, 3].forEach((id) => assertMoves(checkGradients(pivotedWing(), PIVOTED, { subcases: [1, 2] }), id));
});

test("a divergence root the analysis did not find is refused, naming the root and the subcase", () => {
  withProblem(pivotedWing(), { ...PIVOTED, responses: [{ id: 1, type: "Divergence", attributeA: 2 }] },
    (problem) => assert.throws(() => problem.evaluate().delete(), /root 2 of subcase 1 at Mach 0\.3\d* is not among/),
    [1, 2]);
});

// A plate wing clamped at its root: its divergence pressures move with its thickness, not with its density.
function clampedWing() {
  const bulk = [];
  const nodes = [];
  for (let j = 0; j <= SPAN_CELLS; ++j)
    for (let i = 0; i <= CHORD_CELLS; ++i) {
      nodes.push(nodeOf(i, j));
      bulk.push(`Node;${nodeOf(i, j)};;${real(i * CHORD / CHORD_CELLS)};${real(j * SPAN / SPAN_CELLS)};0.`);
    }
  for (let j = 0; j < SPAN_CELLS; ++j)
    for (let i = 0; i < CHORD_CELLS; ++i)
      bulk.push(`ShellQuad4;${1 + i + CHORD_CELLS * j};1;${nodeOf(i, j)};${nodeOf(i + 1, j)};${nodeOf(i + 1, j + 1)};` +
        `${nodeOf(i, j + 1)}`);
  bulk.push("ShellProp;1;1;0.02;1;;1", "IsoMat;1;1.e6;;0.3;1.",
    `SinglePointConstrList;1;123456;${Array.from({ length: CHORD_CELLS + 1 }, (_, i) => nodeOf(i, 0)).join(";")}`,
    "Parameter;AutoSingularityConstr;Yes", `AeroStaticParams;;;${real(CHORD)};${real(SPAN)};${real(CHORD * SPAN)}`,
    "AeroLiftingPanelProp1;10",
    `AeroLiftingPanel1;100;10;;4;${BOXES_A_STRIP};;;1;0.;0.;0.;${real(CHORD)};0.;${real(SPAN)};0.;${real(CHORD)}`,
    `IdListSet1;50;${nodes.join(";")}`, "AeroSurfaceSpline1;60;100;100;115;50",
    "AeroRigidTrimVariable;70;AngleOfAttack", "AeroTrim;5;0.3;0.1;AngleOfAttack;0.05", "AeroDivergence;7;2;0.3;0.6");
  return ["[executive]", "SolutionSequence;144", "[case]", "SinglePointConstrSelection;1", "SubcaseStart;1",
    "TrimSelection;5", "SubcaseStart;2", "DivergenceSelection;7", "[model]", ...bulk, ""].join("\n");
}

test("the derivatives of the divergence pressures of a plate wing hold against the differences of the analysis", () => {
  const gradients = checkGradients(clampedWing(), { ...WING, responses: [
    { id: 1, type: "Divergence", attributeA: 1, attributeB: 0.3 },
    { id: 2, type: "Divergence", attributeA: 2, attributeB: 0.6 },
    { id: 3, type: "StabilityDerivative", attributeA: 70, attributeB: 1, targets: [5] }] }, { subcases: [1, 2] });
  // The thickness moves the roots (they grow with its cube), the density does not.
  for (const id of [1, 2]) {
    const [byThickness, byDensity] = gradients.responses.find((response) => response.id === id).values;
    assert.ok(byThickness > 0);
    assert.equal(byDensity, 0);
  }
});

// --- Second derivatives ---------------------------------------------------------------------------------------------

// The Hessian-vector products of the cases above, a weighted sum of their trim value, tip deflection, coefficient and
// pressure (or of their divergence pressures), against the differences of their gradients. The thickness alone moves
// the wing: a density moves the mass of the free trim, whose products difference the native gradients whatever the
// case (TrimHessian takes the stiffness only).
const WING_THICKNESS = { variables: [WING_VARIABLES[0]], relations: [THICKNESS] };
const WING_WEIGHTS = { 1: [1], 2: [10], 3: [0.1], 6: [0.01] };
const BODY_RESPONSES = [{ id: 1, type: "Displacement", attributeA: 3, targets: [TIP_NODE] },
  { id: 2, type: "Displacement", attributeA: 3, targets: [25] },
  { id: 3, type: "StabilityDerivative", attributeA: 70, attributeB: 1, targets: [3] }];
// [name, model, declarations, weights, whether the products come from the trim tangents]
const SECOND_DERIVATIVE_CASES = [
  ["a weighting of the forces and given pressures", () => slidingWing({ trim: ["Flap", 0.05],
    extra: [...FLAP, ...WEIGHTING, ...uniformMatrix("AeroPressureMatrix", 0.05)] }),
    { ...WING_THICKNESS, responses: wingResponses() }, WING_WEIGHTS, true],
  ["the vectors of a controller", () => slidingWing({ trim: ["Camber", 0.5],
    extra: [...controller(true), ...WEIGHTING] }), { ...WING_THICKNESS, responses: wingResponses() }, WING_WEIGHTS,
  true],
  ["a scheduled control surface", () => slidingWing({ caseLines: ["ControlScheduleSelection;40"], extra: [...FLAP,
    "AeroFactorList;31;-0.1;0.;0.1", "AeroFactorList;32;0.1;0.;0.3", "AeroControlSchedule;40;80;31;;32"] }),
  { ...WING_THICKNESS, responses: wingResponses() }, WING_WEIGHTS, true],
  // Thermal loads: their rate with the design is not in the trim tangents (TrimHessian), the products difference the
  // native gradients.
  ["thermal loads", () => slidingWing({ caseLines: ["TemperatureSelection;7;TemperatureLoadPart"], extra: [...POST,
    "DefaultTemperatureLoad;7;0.", `NodeTemperatureLoad;7;${nodeOf(CHORD_CELLS, 0)};10.;${POST_NODE};10.;` +
      `${TIP_NODE};10.`] }),
  { variables: [WING_VARIABLES[0], { id: 2, initialValue: 0.01, lower: 0.005, upper: 0.02 }],
    relations: [THICKNESS, ROD_AREA], responses: wingResponses() }, WING_WEIGHTS, false],
  // The inertia of the structure of a control surface in its hinge moment: not in the trim tangents either.
  ["the structure of a control surface", () => flapWing(true), { ...WING_THICKNESS, responses: HINGE_RESPONSES },
    { 7: [1], 8: [10] }, false],
  ["enforced displacements", () => slidingWing({ caseLines: ["StaticLoadSelection;9"],
    extra: [0, 1, 2].map((i) => `EnforcedMotionConstr;9;${nodeOf(i, 0)};5;0.01`) }),
  { ...WING_THICKNESS, responses: wingResponses() }, WING_WEIGHTS, true],
  ...[0.3, 1.4].map((mach) => [`a slender body at Mach ${mach}`, () => wingBody(mach),
    { variables: [WING_VARIABLES[0], { id: 2, initialValue: 0.002, lower: 0.001, upper: 0.004 }],
      relations: [THICKNESS, ...["bendingInertia1", "bendingInertia2"].map((field, k) => ({ id: 2 + k,
        targetKind: "property", targetCard: "BarProp", targetId: 2, field,
        terms: [{ variableId: 2, coefficient: 1 }] }))], responses: BODY_RESPONSES },
    { 1: [10], 2: [10], 3: [0.1] }, true]),
];

for (const [name, text, declarations, weights, tangents] of SECOND_DERIVATIVE_CASES)
  test(`the Hessian-vector products of a trim hold with ${name}`, () => {
    checkHessian(text(), declarations, weights, { tangents });
  });

// The divergence pressures are not in the trim tangents either.
test("the Hessian-vector products of the divergence pressures of a plate wing hold", () => {
  checkHessian(clampedWing(), { ...WING, responses: [
    { id: 1, type: "Divergence", attributeA: 1, attributeB: 0.3 },
    { id: 2, type: "Divergence", attributeA: 2, attributeB: 0.6 }] }, { 1: [1], 2: [0.5] },
  { tangents: false, subcases: [1, 2] });
});
