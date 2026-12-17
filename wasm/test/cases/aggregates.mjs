// The built-in functions of an equation response (DesignRespCombined.function): envelope functions that turn the many
// items of a response into one constraint, with the gradient of one adjoint solve.
//
// Four independent rods of length L, each clamped at one end and pulled at the other: u_i = P_i L / (E A_i). The
// areas and the modulus are the design variables, so every value and derivative below is a closed form.
import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";

const LENGTH = 3;
const MODULUS = 1000;
const AREAS = [2, 2.5, 1.6, 2.2];
const LOADS = [10, 14, 18, 12];
const ROD_COUNT = AREAS.length;

function rodsModel() {
  const lines = ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2", "[model]", `IsoMat;1;${MODULUS}.;;0.3;1.`];
  for (let rod = 1; rod <= ROD_COUNT; ++rod) {
    const [fixed, free] = [2 * rod - 1, 2 * rod];
    lines.push(`Node;${fixed};;0.;${rod}.;0.`, `Node;${free};;${LENGTH}.;${rod}.;0.`,
      `Rod2;${rod};${rod};${fixed};${free}`, `RodProp;${rod};1;${AREAS[rod - 1]}`,
      `SinglePointConstrList;1;123456;${fixed}`, `SinglePointConstrList;1;23456;${free}`,
      `PointForceLoad;2;${free};;${LOADS[rod - 1]}.;1.;0.;0.`,
      `DesignVar;${rod};A${rod};${AREAS[rod - 1]};0.5;5.`,
      `DesignPropRelationLinear;${rod};RodProp;${rod};area;;;;${rod};1.`);
  }
  lines.push(`DesignVar;9;E;${MODULUS}.;500.;2000.`, "DesignMatRelationLinear;9;IsoMat;1;youngsModulus;;;;9;1.", "");
  return lines.join("\n");
}

// The tip displacements and their derivatives with respect to (A_1 .. A_4, E): row i, column j.
const TIPS = LOADS.map((load, i) => load * LENGTH / (MODULUS * AREAS[i]));
const VARIABLE_COUNT = ROD_COUNT + 1;
const TIP_RATES = TIPS.map((tip, i) =>
  Array.from({ length: VARIABLE_COUNT }, (_, j) => j === i ? -tip / AREAS[i] : j === ROD_COUNT ? -tip / MODULUS : 0));

// One response of four items: the axial displacement of the four free ends.
const TIP_RESPONSE = { id: 10, label: "tips", type: "Displacement", attributeA: 1, targets: [2, 4, 6, 8] };
const TIP_ARGUMENT = [{ kind: "DesignRespStructural", id: 10 }];

function near(actual, expected, relative = 1e-9) {
  assert.ok(Math.abs(actual - expected) <= relative * Math.max(Math.abs(expected), 1e-12),
    `${actual} differs from ${expected}`);
}
function vectorNear(actual, expected, relative = 1e-9) {
  assert.equal(actual.length, expected.length);
  actual.forEach((value, i) => near(value, expected[i], relative));
}
// The gradient of f(u(x)) from the partial derivatives of f: sum_i df/du_i du_i/dx_j.
function chained(partials) {
  return Array.from({ length: VARIABLE_COUNT }, (_, j) =>
    partials.reduce((sum, partial, i) => sum + partial * TIP_RATES[i][j], 0));
}
function ks(values, rho, scale, sign = 1) {
  const extreme = sign > 0 ? Math.max(...values) : Math.min(...values);
  const terms = values.map(value => Math.exp(sign * rho * (value - extreme) / scale));
  const sum = terms.reduce((a, b) => a + b, 0);
  return { value: extreme + sign * scale * Math.log(sum) / rho, weights: terms.map(term => term / sum) };
}
function withProblem(equationResponses, body, extra = {}) {
  oor.writeFile("/work/aggregates.oos", rodsModel());
  const deck = oor.readModel("/work/aggregates.oos", { strict: true });
  let problem = null;
  let point = null;
  try {
    problem = solver.optimizationFromReader(oor, deck, { responses: [TIP_RESPONSE], equationResponses, ...extra });
    point = problem.evaluate();
    body(point);
  } finally {
    point?.delete();
    problem?.delete();
    deck.delete();
  }
}
const valueOf = (point, id) => point.values().responses.find(r => r.id === id).values[0];
const gradientOf = (point, id) => Array.from(point.gradients({ responseIds: [id] }).responses[0].values);

const RHO = 5;
const SCALE = 0.03;

test("a KreisselmeierSteinhauser response has the value and the gradient of its definition", () => {
  withProblem([{ id: 20, function: "KreisselmeierSteinhauser", parameter: RHO, scale: SCALE, arguments: TIP_ARGUMENT }],
    (point) => {
      const reference = ks(TIPS, RHO, SCALE);
      near(valueOf(point, 20), reference.value);
      vectorNear(gradientOf(point, 20), chained(reference.weights));
      // Never below the largest item, and within scale ln(N) / rho of it.
      const largest = Math.max(...TIPS);
      assert.ok(reference.value >= largest && reference.value <= largest + SCALE * Math.log(ROD_COUNT) / RHO);
    });
});

test("its method Minimum is a smooth minimum, never above the smallest item", () => {
  withProblem([{ id: 20, function: "KreisselmeierSteinhauser", method: "Minimum", parameter: RHO, scale: SCALE,
    arguments: TIP_ARGUMENT }], (point) => {
    const reference = ks(TIPS, RHO, SCALE, -1);
    near(valueOf(point, 20), reference.value);
    vectorNear(gradientOf(point, 20), chained(reference.weights));
    assert.ok(reference.value <= Math.min(...TIPS));
  });
});

test("a KreisselmeierSteinhauser response without settings takes the parameter 50 and the scale 1", () => {
  withProblem([{ id: 20, function: "KreisselmeierSteinhauser", arguments: TIP_ARGUMENT }], (point) => {
    const reference = ks(TIPS, 50, 1);
    near(valueOf(point, 20), reference.value);
    vectorNear(gradientOf(point, 20), chained(reference.weights));
  });
});

test("a PNorm response has the value and the gradient of its definition", () => {
  for (const exponent of [undefined, 2, 12]) {
    const p = exponent ?? 6;
    withProblem([{ id: 20, function: "PNorm", ...(exponent ? { parameter: exponent } : {}), arguments: TIP_ARGUMENT }],
      (point) => {
        const norm = Math.pow(TIPS.reduce((sum, tip) => sum + Math.pow(Math.abs(tip), p), 0), 1 / p);
        near(valueOf(point, 20), norm);
        vectorNear(gradientOf(point, 20), chained(TIPS.map(tip => Math.pow(tip / norm, p - 1))));
        assert.ok(norm >= Math.max(...TIPS) && norm <= Math.pow(ROD_COUNT, 1 / p) * Math.max(...TIPS));
      });
  }
});

test("the functions of the format combine every item of their arguments", () => {
  const sum = TIPS.reduce((a, b) => a + b, 0);
  const squares = TIPS.reduce((a, b) => a + b * b, 0);
  const largest = TIPS.indexOf(Math.max(...TIPS));
  const smallest = TIPS.indexOf(Math.min(...TIPS));
  const unit = (index) => TIPS.map((_, i) => i === index ? 1 : 0);
  const expected = {
    Sum: [sum, TIPS.map(() => 1)],
    Average: [sum / ROD_COUNT, TIPS.map(() => 1 / ROD_COUNT)],
    SumOfSquares: [squares, TIPS.map(tip => 2 * tip)],
    RootSumSquare: [Math.sqrt(squares), TIPS.map(tip => tip / Math.sqrt(squares))],
    Maximum: [TIPS[largest], unit(largest)],
    Minimum: [TIPS[smallest], unit(smallest)],
  };
  const names = Object.keys(expected);
  withProblem(names.map((name, k) => ({ id: 20 + k, function: name, arguments: TIP_ARGUMENT })), (point) => {
    names.forEach((name, k) => {
      near(valueOf(point, 20 + k), expected[name][0]);
      vectorNear(gradientOf(point, 20 + k), chained(expected[name][1]));
    });
  });
});

test("the gradient of an aggregate takes one solve, where its items take one each", () => {
  withProblem([{ id: 20, function: "KreisselmeierSteinhauser", parameter: RHO, scale: SCALE, arguments: TIP_ARGUMENT }],
    (point) => {
      assert.equal(point.gradients({ responseIds: [20] }).report.solves, 1);
      assert.equal(point.gradients({ responseIds: [10] }).report.solves, ROD_COUNT);
    });
});

test("an aggregate is a constraint and an argument of another equation", () => {
  const bound = 0.03;
  withProblem([
    { id: 20, function: "KreisselmeierSteinhauser", parameter: RHO, scale: SCALE, arguments: TIP_ARGUMENT },
    { id: 21, function: "Sum", arguments: [{ kind: "DesignRespCombined", id: 20 }, { kind: "DesignVar", id: 9 }] },
  ], (point) => {
    const reference = ks(TIPS, RHO, SCALE);
    // One normalised constraint for the four tips: g = (KS - bound) / bound.
    const constraints = point.optimizerValues().constraints;
    assert.equal(constraints.length, 1);
    near(constraints[0], (reference.value - bound) / bound);
    near(valueOf(point, 21), reference.value + MODULUS);
    const expected = chained(reference.weights);
    expected[ROD_COUNT] += 1;
    vectorNear(gradientOf(point, 21), expected);
  }, { constraints: [{ responseId: 20, upper: bound }] });
});

test("a KreisselmeierSteinhauser response has the second derivatives of its definition", () => {
  withProblem([{ id: 20, function: "KreisselmeierSteinhauser", parameter: RHO, scale: SCALE, arguments: TIP_ARGUMENT }],
    (point) => {
      // H = J^T H_KS J + sum_i w_i d2u_i, with H_KS = (rho / s) (diag(w) - w w^T) and the closed second derivatives
      // of u_i = P_i L / (E A_i).
      const { weights } = ks(TIPS, RHO, SCALE);
      const expected = Array.from({ length: VARIABLE_COUNT * VARIABLE_COUNT }, () => 0);
      for (let j = 0; j < VARIABLE_COUNT; ++j)
        for (let k = 0; k < VARIABLE_COUNT; ++k) {
          let term = 0;
          for (let a = 0; a < ROD_COUNT; ++a)
            for (let b = 0; b < ROD_COUNT; ++b)
              term += RHO / SCALE * ((a === b ? weights[a] : 0) - weights[a] * weights[b]) *
                TIP_RATES[a][j] * TIP_RATES[b][k];
          for (let i = 0; i < ROD_COUNT; ++i) {
            const inArea = (index) => index === i;
            const inModulus = (index) => index === ROD_COUNT;
            let second = 0;
            if (inArea(j) && inArea(k)) second = 2 * TIPS[i] / (AREAS[i] * AREAS[i]);
            else if (inModulus(j) && inModulus(k)) second = 2 * TIPS[i] / (MODULUS * MODULUS);
            else if ((inArea(j) && inModulus(k)) || (inModulus(j) && inArea(k)))
              second = TIPS[i] / (AREAS[i] * MODULUS);
            term += weights[i] * second;
          }
          expected[j * VARIABLE_COUNT + k] = term;
        }
      const hessian = Array.from(point.hessian({ responses: { 20: [1] } }));
      const largest = Math.max(...expected.map(Math.abs));
      hessian.forEach((value, i) => assert.ok(Math.abs(value - expected[i]) <= 1e-3 * largest,
        `entry ${i}: ${value} differs from ${expected[i]}`));
    });
});

test("an equation response refuses settings outside the domain of its function", () => {
  const refused = (response, pattern) => assert.throws(
    () => withProblem([{ id: 20, arguments: TIP_ARGUMENT, ...response }], () => {}), pattern);
  refused({ function: "KreisselmeierSteinhauser", parameter: 0 }, /parameter above 0/);
  refused({ function: "KreisselmeierSteinhauser", scale: -1 }, /scale above 0/);
  refused({ function: "PNorm", parameter: 1 }, /exponent of at least 2/);
  refused({ function: "Sum", method: "Minimum" }, /method Minimum/);
  refused({ function: "Median" }, /function/);
  refused({ function: "Sum", equationId: 3 }, /one of function/);
});

test("the scale of a KreisselmeierSteinhauser response measures stresses in their allowable", () => {
  // The axial stresses P_i / A_i of the four rods, far from order 1 once in their unit: the scale brings them back.
  const allowable = 12;
  const stresses = LOADS.map((load, i) => load / AREAS[i]);
  const response = { id: 11, type: "Stress", propertyType: "Elements", attributeA: 2, targets: [1, 2, 3, 4] };
  withProblem([{ id: 20, function: "KreisselmeierSteinhauser", parameter: 8, scale: allowable,
    arguments: [{ kind: "DesignRespStructural", id: 11 }] }], (point) => {
    const reference = ks(stresses, 8, allowable);
    near(valueOf(point, 20), reference.value);
    // d(sigma_i)/dA_i = -sigma_i / A_i, nothing with the modulus.
    const expected = Array.from({ length: VARIABLE_COUNT }, (_, j) =>
      j < ROD_COUNT ? -reference.weights[j] * stresses[j] / AREAS[j] : 0);
    const gradient = gradientOf(point, 20);
    gradient.forEach((value, j) => assert.ok(Math.abs(value - expected[j]) <= 1e-8 * Math.max(...expected.map(Math.abs)),
      `variable ${j}: ${value} differs from ${expected[j]}`));
    // One constraint KS <= allowable holds the four stresses below it.
    const constraints = point.optimizerValues().constraints;
    assert.equal(constraints.length, 1);
    near(constraints[0], (reference.value - allowable) / allowable);
  }, { responses: [TIP_RESPONSE, response], constraints: [{ responseId: 20, upper: allowable }] });
});

test("a function by label gives one aggregate for each entity of its arguments", () => {
  // The same four tips read twice: by label, each grid point has its own aggregate of its two items.
  const again = { ...TIP_RESPONSE, id: 12 };
  withProblem([{ id: 20, function: "KreisselmeierSteinhauser", parameter: RHO, scale: SCALE, byLabel: true,
    arguments: [{ kind: "DesignRespStructural", id: 10, name: "first" }, { kind: "DesignRespStructural", id: 12, name: "second" }] }],
  (point) => {
    const values = Array.from(point.values().responses.find(r => r.id === 20).values);
    vectorNear(values, TIPS.map(tip => tip + SCALE * Math.log(2) / RHO));
  }, { responses: [TIP_RESPONSE, again] });
});

test("a DesignRespCombined card of a deck names the function, its side, its parameter and its scale", () => {
  const cards = ["DesignRespStructural;10;TIPS;Displacement;;;1;;2;4;6;8",
    `DesignRespCombined;20;KSMAX;;KreisselmeierSteinhauser;;;${RHO}.;${SCALE};;DesignRespStructural;1;10`,
    `DesignRespCombined;21;KSMIN;;KreisselmeierSteinhauser;;Minimum;${RHO}.;${SCALE};;DesignRespStructural;1;10`,
    "DesignRespCombined;22;NORM;;PNorm;;;;;;DesignRespStructural;1;10",
    "DesignRespCombined;23;TOTAL;;Sum;;;;;;DesignRespStructural;1;10", ""].join("\n");
  oor.writeFile("/work/aggregate-cards.oos", rodsModel() + cards);
  const deck = oor.readModel("/work/aggregate-cards.oos", { strict: true });
  let problem = null;
  let point = null;
  try {
    problem = solver.optimizationFromReader(oor, deck);
    point = problem.evaluate();
    const largest = ks(TIPS, RHO, SCALE);
    const smallest = ks(TIPS, RHO, SCALE, -1);
    near(valueOf(point, 20), largest.value);
    vectorNear(gradientOf(point, 20), chained(largest.weights));
    near(valueOf(point, 21), smallest.value);
    vectorNear(gradientOf(point, 21), chained(smallest.weights));
    // A blank exponent is 6.
    near(valueOf(point, 22), Math.pow(TIPS.reduce((sum, tip) => sum + Math.pow(tip, 6), 0), 1 / 6));
    near(valueOf(point, 23), TIPS.reduce((a, b) => a + b, 0));
  } finally {
    point?.delete();
    problem?.delete();
    deck.delete();
  }
});

// A rod of length 2 under a unit compression, held sideways by two springs at its free end and in line by a spring
// that shares the load: N = P (EA/L) / (EA/L + k), and the two buckling factors are k_y L / N and k_z L / N.
function strutProblem(lateral) {
  const text = ["[executive]", "SolutionSequence;105", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2", "SubcaseStart;2", "SinglePointConstrSelection;1", "EigenMethodSelection;3",
    "StaticSubcaseSelection;1", "[model]", "Node;1;;0.;0.;0.", "Node;2;;2.;0.;0.",
    "SinglePointConstrList;1;123456;1", "SinglePointConstrList;1;456;2", "Rod2;1;1;1;2", "RodProp;1;1;2.",
    "IsoMat;1;1000.;400.;0.25;1.", "SpringDofInline;2;500.;1;1;2;1", `SpringDofInline;3;${lateral[0]}.;1;2;2;2`,
    `SpringDofInline;4;${lateral[1]}.;1;3;2;3`, "PointForceLoad;2;2;;1.;-1.;0.;0.", "LanczosEigenMethod;3;;;2", ""]
    .join("\n");
  oor.writeFile("/work/aggregate-strut.oos", text);
  const deck = oor.readModel("/work/aggregate-strut.oos", { strict: true });
  const model = solver.modelFromReader(oor, deck);
  const problem = solver.createOptimization(model, {
    variables: lateral.map((stiffness, i) => ({ id: i + 1, initialValue: stiffness, lower: 1, upper: 100 })),
    relations: [3, 4].map((spring, i) => ({ id: i + 1, targetKind: "element", targetCard: "SpringDofInline",
      targetId: spring, field: "stiffness", terms: [{ variableId: i + 1, coefficient: 1 }] })),
    responses: [1, 2].map(mode => ({ id: 9 + mode, type: "BucklingFactor", attributeA: mode, subcases: [2] })),
    equationResponses: [{ id: 20, function: "KreisselmeierSteinhauser", method: "Minimum", parameter: STRUT_RHO,
      scale: STRUT_SCALE, subcases: [2],
      arguments: [{ kind: "DesignRespStructural", id: 10 }, { kind: "DesignRespStructural", id: 11 }] }],
    constraints: [{ responseId: 20, lower: 1 }],
  }, { analyses: { buckling: [2] } });
  return { problem, dispose() { problem.delete(); model.delete(); deck.delete(); } };
}
const STRUT_RHO = 4;
const STRUT_SCALE = 30;
// The axial force of the rod for a unit load, and the rate of a factor with the stiffness of its spring.
const STRUT_AXIAL = 1000 / (1000 + 500);
const STRUT_RATE = 2 / STRUT_AXIAL;

test("the smooth minimum of the buckling factors of two modes is a lower bound of the first", () => {
  const built = strutProblem([10, 14]);
  const point = built.problem.evaluate();
  try {
    const factors = [10 * STRUT_RATE, 14 * STRUT_RATE];
    const reference = ks(factors, STRUT_RHO, STRUT_SCALE, -1);
    near(valueOf(point, 20), reference.value, 1e-7);
    assert.ok(reference.value <= factors[0]);
    // Each mode follows its own spring.
    const gradient = gradientOf(point, 20);
    near(gradient[0], reference.weights[0] * STRUT_RATE, 1e-6);
    near(gradient[1], reference.weights[1] * STRUT_RATE, 1e-6);
    // One constraint, a lower bound, for the two modes.
    assert.equal(point.optimizerValues().constraints.length, 1);
  } finally { point.delete(); built.dispose(); }
});

test("the smooth minimum of the buckling factors stays differentiable where two modes cross", () => {
  // Equal springs: one repeated factor. No single mode has a derivative there (whichever spring grows, the first
  // mode is the other one), their smooth minimum has: half the rate of each spring.
  const built = strutProblem([10, 10]);
  const point = built.problem.evaluate();
  try {
    const factor = 10 * STRUT_RATE;
    near(valueOf(point, 20), factor - STRUT_SCALE * Math.log(2) / STRUT_RHO, 1e-7);
    const gradient = gradientOf(point, 20);
    near(gradient[0], 0.5 * STRUT_RATE, 1e-6);
    near(gradient[1], 0.5 * STRUT_RATE, 1e-6);
  } finally { point.delete(); built.dispose(); }
});
