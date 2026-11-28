// Cases of the first derivatives of the roots of normal modes and of the buckling load factors, each against a value
// stated by hand and against the differences of complete analyses:
// - a repeated root has no derivative in a design variable, but one along each side of it: the gradient gives those
//   along the increasing variable, the split roots taking the eigenvalues of the cluster's derivative matrix in the
//   order of the roots (EigenItems.hpp; Haftka and Gürdal, Elements of Structural Optimization, section 7.3.2);
// - a repeated buckling factor does the same, with the derivative of its preload;
// - the roots and load factors of a laminated plate follow its ply thicknesses under both conventions of the
//   transverse shear stiffness (Parameter LaminateTransverseShear), by every method;
// - a design problem solves its eigenvalue problems on the full path with the Lanczos solver: the settings of a run
//   that choose a condensation or another eigenvalue solver are refused, not left out.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";

// A real as a model file writes it: with a decimal point or an exponent.
function real(value) {
  const text = String(value);
  return /[.eE]/.test(text) ? text : `${text}.`;
}

// |actual − expected| within `tolerance` of the larger of |expected| and `scale`.
function near(actual, expected, tolerance, scale, what) {
  assert.ok(Number.isFinite(actual) && Math.abs(actual - expected) <= tolerance * Math.max(scale, Math.abs(expected)),
    `${what}: ${actual} differs from ${expected}`);
}

function deckText(solution, caseRecords, modelRecords) {
  return ["[executive]", `SolutionSequence;${solution}`, "[case]", ...caseRecords, "[model]", ...modelRecords, ""]
    .join("\n");
}

const MODES_CASE = ["SubcaseStart;1", "SinglePointConstrSelection;1", "EigenMethodSelection;3"];
// Subcase 2 is the buckling of the preload of subcase 1.
const BUCKLING_CASE = ["SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2", "SubcaseStart;2",
  "SinglePointConstrSelection;1", "EigenMethodSelection;3", "StaticSubcaseSelection;1"];

// Runs `action(problem)` on the design problem of the design cards of `text` and of `declarations`.
function withDeckDesign(text, name, declarations, settings, action) {
  const file = `/work/eigen-derivatives-${name}.oos`;
  oor.writeFile(file, text);
  const deck = oor.readModel(file);
  try {
    const problem = solver.optimizationFromReader(oor, deck, declarations, settings);
    try { return action(problem); } finally { problem.delete(); }
  } finally { deck.delete(); }
}

// The values of the responses `ids` at the design point x, each the first item of its response.
function valuesAt(problem, x, ids) {
  const point = problem.evaluate(x);
  try {
    const responses = point.values().responses;
    return ids.map((id) => responses.find((response) => response.id === id).values[0]);
  } finally { point.delete(); }
}

// The gradients of the responses `ids` at x by `method` (undefined: the default): one row of x.length per response.
function gradientsAt(problem, x, ids, method) {
  const point = problem.evaluate(x);
  try {
    const responses = point.gradients(method ? { method } : undefined).responses;
    return ids.map((id) => Array.from(responses.find((response) => response.id === id).values));
  } finally { point.delete(); }
}

// The difference quotient of the responses `ids` along variable v from x to x + step (step < 0: along the decreasing
// variable): one value per response.
function sidedDifferences(problem, x, ids, v, step) {
  const base = valuesAt(problem, x, ids);
  const moved = valuesAt(problem, x.map((value, k) => (k === v ? value + step : value)), ids);
  return moved.map((value, r) => (value - base[r]) / step);
}

const METHODS = [undefined, "direct", "adjoint", "chained"];
const nameOf = (method) => method ?? "default";

// ---------------------------------------------------------------------------------------------------------------------
// 1. A repeated root of normal modes.
//
// A grid point held by two rods at right angles, at 45 degrees on each side of the Y axis, both of length L, area A,
// modulus E and density ρ, their other ends fixed; the point moves in the XY plane. With a lumped mass the point
// carries half of each rod, m = ρ L (A1 + A2) / 2, and the stiffness is (E / L) (A1 d1 d1ᵀ + A2 d2 d2ᵀ), d1 and d2
// the directions of the rods. With A1 = A2 = A the stiffness is (E A / L) I: one root twice, λ = E / (ρ L²).
//
// Along A1 the pair splits. The motion along d1 has λ1 = 2 E A1 / (ρ L² (A1 + A2)) and the motion along d2 has
// λ2 = 2 E A2 / (ρ L² (A1 + A2)): at A1 = A2 their rates in A1 are +λ / (2 A) and −λ / (2 A). As A1 grows the lower
// root is the motion along d2: the first root has the rate −λ / (2 A), the second +λ / (2 A). As A1 decreases the
// lower root is the motion along d1, whose rate is the other one: the root has no derivative there, and the gradient
// is the one along the increasing variable. The modulus moves both roots together: λ / E.
const PAIR = { length: 1, area: 2, young: 1000, density: 1 };

function rodPairDeck() {
  const c = PAIR.length * Math.SQRT1_2;
  return deckText(103, MODES_CASE, ["Parameter;CoupledMass;-1", `Node;1;;${real(-c)};${real(-c)};0.`, "Node;2;;0.;0.;0.",
    `Node;3;;${real(c)};${real(-c)};0.`, "Rod2;1;1;1;2", "Rod2;2;2;3;2", `RodProp;1;1;${real(PAIR.area)}`,
    `RodProp;2;1;${real(PAIR.area)}`, `IsoMat;1;${real(PAIR.young)};;0.3;${real(PAIR.density)}`,
    "SinglePointConstrList;1;123456;1;3", "SinglePointConstrList;1;3456;2", "LanczosEigenMethod;3;;;2",
    `DesignVar;1;AREA1;${real(PAIR.area)};1.;4.`, `DesignVar;2;AREA2;${real(PAIR.area)};1.;4.`,
    `DesignVar;3;MODULUS;${real(PAIR.young)};500.;2000.`, "DesignPropRelation1;1;RodProp;1;area;;;;1;1.",
    "DesignPropRelation1;2;RodProp;2;area;;;;2;1.", "DesignMatRelation1;3;IsoMat;1;youngsModulus;;;;3;1."]);
}

// Responses 31 and 32: the first and the second root; 41 and 42: their frequencies.
const PAIR_RESPONSES = [{ id: 31, type: "Eigenvalue", attributeA: 1 }, { id: 32, type: "Eigenvalue", attributeA: 2 },
  { id: 41, type: "Frequency", attributeA: 1 }, { id: 42, type: "Frequency", attributeA: 2 }];

test("the gradient of a repeated root of normal modes is that of its split roots along the increasing variable", () => {
  withDeckDesign(rodPairDeck(), "rod-pair", { responses: PAIR_RESPONSES }, { analyses: { modes: [1] } }, (problem) => {
    const x = [PAIR.area, PAIR.area, PAIR.young];
    const root = PAIR.young / (PAIR.density * PAIR.length ** 2);
    const [first, second] = valuesAt(problem, x, [31, 32]);
    near(first, root, 1e-9, 0, "the first root");
    near(second, root, 1e-9, 0, "the second root");

    const split = root / (2 * PAIR.area);
    const expected = { 31: [-split, -split, root / PAIR.young], 32: [split, split, root / PAIR.young] };
    const [rate1, rate2, frequencyRate1, frequencyRate2] = gradientsAt(problem, x, [31, 32, 41, 42]);
    for (let v = 0; v < x.length; ++v) {
      near(rate1[v], expected[31][v], 1e-8, split, `the first root along variable ${v + 1}`);
      near(rate2[v], expected[32][v], 1e-8, split, `the second root along variable ${v + 1}`);
      // f = √λ / 2π: df = dλ / (4π √λ).
      const perRoot = 1 / (4 * Math.PI * Math.sqrt(root));
      near(frequencyRate1[v], expected[31][v] * perRoot, 1e-8, split * perRoot, `the first frequency, variable ${v + 1}`);
      near(frequencyRate2[v], expected[32][v] * perRoot, 1e-8, split * perRoot, `the second frequency, variable ${v + 1}`);
    }

    // The analysis itself: the sorted roots of a point moved along +x have these rates, to the first order in the
    // step; along −x the rates of the two areas change sides.
    const step = 1e-5;
    for (let v = 0; v < x.length; ++v) {
      const forward = sidedDifferences(problem, x, [31, 32], v, step * x[v]);
      near(forward[0], rate1[v], 1e-4, split, `forward difference of the first root, variable ${v + 1}`);
      near(forward[1], rate2[v], 1e-4, split, `forward difference of the second root, variable ${v + 1}`);
    }
    for (const v of [0, 1]) {
      const backward = sidedDifferences(problem, x, [31, 32], v, -step * x[v]);
      near(backward[0], split, 1e-4, split, `the first root along the decreasing area ${v + 1}`);
      near(backward[1], -split, 1e-4, split, `the second root along the decreasing area ${v + 1}`);
    }
  });
});

// Away from the repeated root the two roots are simple and have their own derivatives: the same model with areas that
// differ, against central differences.
test("the roots of the same model are differentiable once its two areas differ", () => {
  withDeckDesign(rodPairDeck(), "rod-pair-apart", { responses: PAIR_RESPONSES }, { analyses: { modes: [1] } },
    (problem) => {
      const x = [1.5, 2.5, PAIR.young];
      const ids = [31, 32];
      const native = gradientsAt(problem, x, ids);
      // λ1 = 2 E A1 / (ρ L² (A1 + A2)) (the smaller area), λ2 the same with A2: their rates in closed form.
      const scale = (2 * PAIR.young) / (PAIR.density * PAIR.length ** 2);
      const sum = x[0] + x[1];
      const closed = [[(scale * x[1]) / sum ** 2, (-scale * x[0]) / sum ** 2, (scale * x[0]) / sum / PAIR.young],
        [(-scale * x[1]) / sum ** 2, (scale * x[0]) / sum ** 2, (scale * x[1]) / sum / PAIR.young]];
      for (let v = 0; v < x.length; ++v) {
        const h = 1e-4 * x[v];
        const central = sidedDifferences(problem, x.map((value, k) => (k === v ? value - h : value)), ids, v, 2 * h);
        ids.forEach((id, r) => {
          near(native[r][v], closed[r][v], 1e-8, Math.abs(closed[r][0]), `root ${r + 1}, variable ${v + 1}, closed form`);
          near(native[r][v], central[r], 1e-6, Math.abs(closed[r][0]), `root ${r + 1}, variable ${v + 1}, differences`);
        });
      }
    });
});

// ---------------------------------------------------------------------------------------------------------------------
// 2. A repeated buckling load factor, with its preload.
//
// The rod of review-design.mjs, which shares its axial load with a spring: under the load P its compression is
// N = P (E A / L) / (E A / L + k). Its free end is held sideways by a spring along Y and one along Z, of stiffnesses
// k2 and k3: the rod turns about its fixed end as a strut, with the load factors k2 L / N and k3 L / N. With
// k2 = k3 = 10, A = 2, k = 500, L = 2, E = 1000 and P = 1: N = 2/3 and the factor 30, twice.
// - The area and the shared spring change the preload alone, and move both factors together: dλ/dA = −5 and
//   dλ/dk = 0.02 (review-design.mjs, case 1).
// - The side spring k2 moves the factor of its own direction alone, by L / N = 3: as k2 grows the first factor is
//   the other direction's (rate 0) and the second its own (rate 3).
const STRUT = { area: 2, shared: 500, side: 10 };

function strutDeck() {
  return deckText(105, BUCKLING_CASE, ["Node;1;;0.;0.;0.", "Node;2;;2.;0.;0.", "SinglePointConstrList;1;123456;1",
    "SinglePointConstrList;1;456;2", "Rod2;1;1;1;2", `RodProp;1;1;${real(STRUT.area)}`, "IsoMat;1;1000.;400.;0.25;1.",
    `SpringDofInline;2;${real(STRUT.shared)};1;1;2;1`, `SpringDofInline;3;${real(STRUT.side)};1;2;2;2`,
    `SpringDofInline;4;${real(STRUT.side)};1;3;2;3`, "PointForceLoad;2;2;;1.;-1.;0.;0.", "LanczosEigenMethod;3;;;2"]);
}

function strutDesign(action) {
  const x = [STRUT.area, STRUT.shared, STRUT.side];
  const relation = (variableId, targetKind, targetCard, targetId, field) => ({ id: variableId, targetKind, targetCard,
    targetId, field, terms: [{ variableId, coefficient: 1 }] });
  return withDeckDesign(strutDeck(), "strut", {
    variables: x.map((value, i) => ({ id: i + 1, initialValue: value, lower: value / 2, upper: value * 2 })),
    relations: [relation(1, "property", "RodProp", 1, "area"), relation(2, "element", "SpringDofInline", 2, "stiffness"),
      relation(3, "element", "SpringDofInline", 3, "stiffness")],
    responses: [{ id: 10, type: "BucklingFactor", attributeA: 1, subcases: [2] },
      { id: 11, type: "BucklingFactor", attributeA: 2, subcases: [2] }],
  }, { analyses: { buckling: [2] } }, (problem) => action(problem, x));
}

for (const method of METHODS)
  test(`the gradient of a repeated buckling factor includes its preload and splits along a side spring, ${nameOf(method)} method`,
    () => {
      strutDesign((problem, x) => {
        const [first, second] = valuesAt(problem, x, [10, 11]);
        near(first, 30, 1e-8, 0, "the first factor");
        near(second, 30, 1e-8, 0, "the second factor");
        const [rate1, rate2] = gradientsAt(problem, x, [10, 11], method);
        const expected = [[-5, 0.02, 0], [-5, 0.02, 3]];
        for (let v = 0; v < x.length; ++v) {
          near(rate1[v], expected[0][v], 1e-6, 1e-2, `the first factor along variable ${v + 1}`);
          near(rate2[v], expected[1][v], 1e-6, 1e-2, `the second factor along variable ${v + 1}`);
        }
      });
    });

test("the sorted buckling factors of the analysis have the rates of the gradient along the increasing variable", () => {
  strutDesign((problem, x) => {
    const [rate1, rate2] = gradientsAt(problem, x, [10, 11]);
    for (let v = 0; v < x.length; ++v) {
      const forward = sidedDifferences(problem, x, [10, 11], v, 1e-5 * x[v]);
      near(forward[0], rate1[v], 1e-4, 1e-2, `forward difference of the first factor, variable ${v + 1}`);
      near(forward[1], rate2[v], 1e-4, 1e-2, `forward difference of the second factor, variable ${v + 1}`);
    }
    // Along the decreasing side spring its own direction is the lower factor: the rates change sides.
    const backward = sidedDifferences(problem, x, [10, 11], 2, -1e-5 * x[2]);
    near(backward[0], 3, 1e-4, 1e-2, "the first factor along the decreasing side spring");
    near(backward[1], 0, 1e-4, 1, "the second factor along the decreasing side spring");
  });
});

// ---------------------------------------------------------------------------------------------------------------------
// 3. The roots and load factors of a laminated plate along its ply thicknesses.
//
// A thick cantilever strip of 2 × 1 ShellQuad4 (units: N, mm, MPa, t), a cross-ply [0/90/90/0] of plies of 5 for a
// length of 100: its transverse shear is a visible part of its bending, so the rate of the shear stiffness along a
// ply thickness enters the gradients. Two variables: the thickness of the two outer plies and that of the two inner
// ones. The stack stays centred (a blank bottomOffset). Under LaminateTransverseShear = FiveSixths the shear
// stiffness is 5/6 Σ G t and its rate 5/6 G of the ply, another stiffness and another rate than the default's.
const LAMINATE = { length: 100, width: 50, ply: 5 };
const LAMINA = "OrthoMat2D;10;140000.;10000.;0.3;5000.;5000.;3500.;1.6e-9";
const FIVE_SIXTHS = "Parameter;LaminateTransverseShear;FiveSixths";

function laminateRecords(parameters) {
  const { length, width, ply } = LAMINATE;
  const plies = [0, 90, 90, 0].map((angle) => `10;${real(ply)};${real(angle)};Yes`).join(";");
  return [...parameters, "Node;1;;0.;0.;0.", `Node;2;;${real(length / 2)};0.;0.`, `Node;3;;${real(length)};0.;0.`,
    `Node;4;;0.;${real(width)};0.`, `Node;5;;${real(length / 2)};${real(width)};0.`,
    `Node;6;;${real(length)};${real(width)};0.`, "ShellQuad4;1;1;1;2;5;4", "ShellQuad4;2;1;2;3;6;5",
    `CompProp;1;;;;;;;;${plies}`, LAMINA, "SinglePointConstrList;1;123456;1;4", "LanczosEigenMethod;3;;;1",
    `DesignVar;1;OUTER;${real(ply)};2.;8.`, `DesignVar;2;INNER;${real(ply)};2.;8.`,
    "DesignPropRelation1;1;CompProp;1;plyThickness(1);;;;1;1.", "DesignPropRelation1;2;CompProp;1;plyThickness(4);;;;1;1.",
    "DesignPropRelation1;3;CompProp;1;plyThickness(2);;;;2;1.", "DesignPropRelation1;4;CompProp;1;plyThickness(3);;;;2;1."];
}

// The counters of the gradients at x: how many element derivatives were closed forms, how many were differenced.
function gradientReport(problem, x) {
  const point = problem.evaluate(x);
  try { return point.gradients().report; } finally { point.delete(); }
}

// The native gradients of the responses `ids` by each method against the central differences of the analysis,
// relative to the largest entry of each response's gradient. Gives the gradients of the default method.
// `isClosedForm`: the element derivatives along a ply thickness are closed forms (the classic formulation), so that
// the rate of the laminate itself is what the comparison checks, not a difference of the element.
function assertLaminateGradients(problem, ids, tolerance, { isClosedForm = true, methods = METHODS } = {}) {
  const x = [LAMINATE.ply, LAMINATE.ply];
  if (isClosedForm) {
    const report = gradientReport(problem, x);
    assert.ok(report.analyticDerivatives > 0, "the element derivatives are closed forms");
    assert.equal(report.fieldPerturbations, 0, "no element is differenced");
    assert.equal(report.analysisPerturbations, 0, "no analysis is differenced");
  }
  const natives = methods.map((method) => gradientsAt(problem, x, ids, method));
  for (let v = 0; v < x.length; ++v) {
    const h = 1e-4 * x[v];
    const central = sidedDifferences(problem, x.map((value, k) => (k === v ? value - h : value)), ids, v, 2 * h);
    natives.forEach((native, m) => ids.forEach((id, r) => {
      const scale = Math.max(...native[r].map(Math.abs));
      assert.ok(scale > 0, `response ${id} has a gradient`);
      near(native[r][v], central[r], tolerance, scale,
        `${nameOf(methods[m])} method, response ${id}, variable ${v + 1}`);
    }));
  }
  return natives[0];
}

// The two conventions are two models: their gradients differ by more than the tolerance of the comparison above, so
// that a rate of the wrong convention would be seen.
function assertConventionsDiffer(equilibrium, fiveSixths, what) {
  const gap = Math.max(...equilibrium.flatMap((row, r) => row.map((value, v) =>
    Math.abs(fiveSixths[r][v] / value - 1))));
  assert.ok(gap > 1e-3, `${what}: the gradients of the two conventions differ by ${gap}`);
}

test("the root of a laminated plate follows its ply thicknesses under both conventions of the transverse shear", () => {
  const responses = [{ id: 30, type: "Frequency", attributeA: 1 }, { id: 31, type: "Eigenvalue", attributeA: 1 }];
  const gradientsOf = (parameters, name) => withDeckDesign(deckText(103, MODES_CASE, laminateRecords(parameters)), name,
    { responses }, { analyses: { modes: [1] } }, (problem) => assertLaminateGradients(problem, [30, 31], 1e-6));
  assertConventionsDiffer(gradientsOf([], "laminate-modes"), gradientsOf([FIVE_SIXTHS], "laminate-modes-56"),
    "normal modes");
});

test("the buckling factor of a laminated plate follows its ply thicknesses under both conventions of the transverse shear",
  () => {
    // The free end compressed along the strip by forces at its two grid points.
    const loads = [`PointForceLoad;2;3;;1.;-1.;0.;0.`, `PointForceLoad;2;6;;1.;-1.;0.;0.`];
    const responses = [{ id: 10, type: "BucklingFactor", attributeA: 1, subcases: [2] }];
    const gradientsOf = (parameters, name) =>
      withDeckDesign(deckText(105, BUCKLING_CASE, [...laminateRecords(parameters), ...loads]), name, { responses },
        { analyses: { buckling: [2] } }, (problem) => assertLaminateGradients(problem, [10], 1e-6));
    assertConventionsDiffer(gradientsOf([], "laminate-buckling"), gradientsOf([FIVE_SIXTHS], "laminate-buckling-56"),
      "buckling");
  });

// The same plate in the mixed hybrid formulation, whose element derivatives along a ply thickness are differences of
// the element computations: the gradient of its first root is the analysis' under each convention (one case each: an
// element of this formulation costs far more than a classic one).
const MIXED = ["Parameter;ElementFormulation;MixedHybridFormulation", "Parameter;GeometryDeclarations;Given"];

for (const [convention, parameters] of [["Equilibrium", []], ["FiveSixths", [FIVE_SIXTHS]]])
  test(`the root of a laminated plate in MixedHybridFormulation follows its ply thicknesses under ${convention}`, () => {
    const responses = [{ id: 31, type: "Eigenvalue", attributeA: 1 }];
    withDeckDesign(deckText(103, MODES_CASE, laminateRecords([...MIXED, ...parameters])), `laminate-mixed-${convention}`,
      { responses }, { analyses: { modes: [1] } },
      (problem) => assertLaminateGradients(problem, [31], 1e-5, { isClosedForm: false, methods: [undefined] }));
  });

// ---------------------------------------------------------------------------------------------------------------------
// 4. The eigenvalue solver and the path of a design problem.
//
// run takes a condensation and the solvers of large models (substructuring, a factor in scratch files); a design
// problem has neither: its roots are those of the Lanczos solver on the whole model, which its derivatives are exact
// for. A setting that asks for another one names the settings a design problem has.
test("a design problem refuses the eigenvalue solver and the condensation that a run takes", () => {
  const file = "/work/eigen-derivatives-settings.oos";
  oor.writeFile(file, rodPairDeck());
  const deck = oor.readModel(file);
  try {
    for (const setting of [{ eigenSolver: "substructuring" }, { condensation: "all" }, { streamed: true }])
      assert.throws(() => solver.optimizationFromReader(oor, deck, { responses: PAIR_RESPONSES },
        { analyses: { modes: [1] }, ...setting }), (error) => {
        assert.ok(error instanceof TypeError, String(error));
        assert.match(error.message, new RegExp(Object.keys(setting)[0]));
        assert.match(error.message, /analyses/, "the settings a design problem has are listed");
        return true;
      });
  } finally { deck.delete(); }
});
