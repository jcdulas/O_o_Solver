// The divergence analysis of a static aeroelastic run (Case Control DivergenceSelection, AeroDivergence card): the
// lowest dynamic pressures at which the structure held at its supports diverges, at each Mach number of the card.
//
// 1. A rigid wing on a pitch spring has one degree of freedom, so its divergence is a closed form of what a trim of the
//    same model gives: the pitching moment of the angle of attack about the pivot, per unit dynamic pressure, m, and
//    the spring k: q_D = k / m; and its elastic derivatives are the rigid ones over 1 − q / q_D.
// 2. A cantilever plate wing has many: its divergence pressures are proportional to its modulus, fall when the Mach
//    number rises, and the pressures of a trim grow as 1 / (1 − q / q_D) when q nears the first of them.
import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";

const CHORD = 1;
const SPAN = 2;
const AREA = CHORD * SPAN;
const MACH = 0.3;

function near(actual, expected, tolerance, what) {
  assert.ok(Number.isFinite(actual) && Math.abs(actual - expected) <= tolerance * Math.abs(expected),
    `${what}: ${actual} differs from ${expected}`);
}

function withModel(text, body) {
  const name = `/work/divergence-${withModel.count = (withModel.count ?? 0) + 1}.oos`;
  oor.writeFile(name, text);
  const deck = oor.readModel(name);
  const model = solver.modelFromReader(oor, deck);
  try { return body(model); } finally { model.delete(); deck.delete(); }
}

function deckOf(caseLines, bulk) {
  return ["[executive]", "SolutionSequence;144", "[case]", ...caseLines, "[model]", ...bulk, ""].join("\n");
}

// The aerodynamic model of both wings: one panel of the planform, 4 boxes along the span and 4 along the chord, the
// angle of attack as its trim variable (fixed: the structure is held by its constraints).
function aerodynamics(splineNodes, dynamicPressure, mach = MACH) {
  return [`AeroStaticParams;;;${CHORD}.;${SPAN}.;${AREA}.`, "AeroLiftingPanelProp1;10",
    `AeroLiftingPanel1;100;10;;4;4;;;1;0.;0.;0.;${CHORD}.;0.;${SPAN}.;0.;${CHORD}.`,
    `IdListSet1;50;${splineNodes.join(";")}`, "AeroSurfaceSpline1;60;100;100;115;50",
    "AeroRigidTrimVariable;70;AngleOfAttack", `AeroTrim;5;${mach};${dynamicPressure};AngleOfAttack;0.05`];
}

// --- 1. One degree of freedom ----------------------------------------------------------------------------------------

const PIVOT = 0.5 * CHORD; // behind the aerodynamic centre: the lift of a pitch rotation raises the rotation
const SPRING = 1000;
const TRIM_PRESSURE = 100;

// The four corners of the wing follow the grid point 10 at the pivot, which turns about the span on its spring.
function pivotedWing(caseLines, divergence = `AeroDivergence;7;2;${MACH}`, mach = MACH) {
  return deckOf(caseLines, [
    "Node;1;;0.;0.;0.", `Node;2;;${CHORD}.;0.;0.`, `Node;3;;${CHORD}.;${SPAN}.;0.`, `Node;4;;0.;${SPAN}.;0.`,
    `Node;10;;${PIVOT};${0.5 * SPAN};0.`, "RigidBodyStar;90;10;123456;1;2;3;4", "SinglePointConstrList;1;12346;10",
    `SpringDofInline;20;${SPRING}.;10;5`, ...aerodynamics([1, 2, 3, 4], `${TRIM_PRESSURE}.`, mach), divergence]);
}

const PIVOTED_CASES = ["SinglePointConstrSelection;1", "SubcaseStart;1", "TrimSelection;5", "DivergenceSelection;7",
  "SubcaseStart;2", "DivergenceSelection;7"];

test("the divergence pressure of a rigid wing on a pitch spring is the spring over its pitching moment slope", () => {
  withModel(pivotedWing(PIVOTED_CASES), (model) => {
    const run = solver.run(model, "aeroelastic");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    const { subcases, divergence } = run.aeroelastic;
    // The trim of subcase 1 alone, the divergence of both.
    assert.deepEqual(subcases.map((s) => s.subcase), [1]);
    assert.deepEqual(divergence.map((d) => [d.subcase, d.divergenceSet, d.rootCount]), [[1, 7, 2], [2, 7, 2]]);
    const [first] = divergence;
    assert.equal(first.machs.length, 1);
    assert.equal(first.machs[0].mach, MACH);
    assert.equal(first.machs[0].isComplete, true);
    // One degree of freedom: one root, though the card asks for two (which an information says).
    assert.equal(first.machs[0].dynamicPressures.length, 1);
    const pressure = first.machs[0].dynamicPressures[0];
    assert.ok(run.diagnostics.some((d) => d.code === "divergence-fewer-roots" && d.severity === "information"),
      JSON.stringify(run.diagnostics));
    assert.equal(divergence[1].machs[0].dynamicPressures[0], pressure);

    // The moment about the pivot of the loads of a unit angle of attack, per unit dynamic pressure: the coefficients
    // are about the origin, CZ along z and CMY about y, so that M_pivot = S·(c·CMY + x_pivot·CZ).
    const alpha = subcases[0].derivatives.find((row) => row.label === "AngleOfAttack");
    const [, , cz, , cmy] = alpha.rigidSplined;
    const momentSlope = AREA * (CHORD * cmy + PIVOT * cz);
    near(pressure, SPRING / momentSlope, 1e-9, "q_D = k / m");
    // The elastic derivative of the same trim: the rigid one over 1 − q / q_D. The lift goes into the held plunge of
    // the pivot (no load of the structure, CZ = 0); the pitching moment, on the spring, shows it.
    assert.ok(Math.abs(cz) < 1e-12 * Math.abs(cmy), `${cz}: the lift of a held DOF is no load of the structure`);
    near(alpha.elasticRestrained[4] / cmy, 1 / (1 - TRIM_PRESSURE / pressure), 1e-9, "the elastic moment slope");
    // The run reports its divergence stage.
    assert.ok(run.report.stages.divergence >= 0);
  });
});

test("a wing whose pivot is ahead of its aerodynamic centre does not diverge, which an information says", () => {
  const text = pivotedWing(["SinglePointConstrSelection;1", "SubcaseStart;1", "DivergenceSelection;7"])
    .replace(`Node;10;;${PIVOT};`, "Node;10;;0.05;");
  withModel(text, (model) => {
    const run = solver.run(model, "aeroelastic");
    assert.deepEqual(Array.from(run.aeroelastic.divergence[0].machs[0].dynamicPressures), []);
    assert.equal(run.aeroelastic.divergence[0].machs[0].isComplete, true);
    assert.ok(run.diagnostics.some((d) => d.code === "divergence-none"), JSON.stringify(run.diagnostics));
    assert.equal(run.aeroelastic.subcases.length, 0);
  });
});

test("above Mach 1 the divergence pressure of the pivoted wing is still the spring over its moment slope", () => {
  // The panels of constant pressure in place of the doublet lattice: the same closed form of the same run. The
  // centre of pressure of the wing is ahead of its mid chord (its tips lose lift at the rear), where the pivot is.
  const SUPERSONIC = 1.5;
  withModel(pivotedWing(PIVOTED_CASES, `AeroDivergence;7;2;${SUPERSONIC}`, SUPERSONIC), (model) => {
    const run = solver.run(model, "aeroelastic");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    const { subcases, divergence } = run.aeroelastic;
    assert.equal(divergence[0].machs[0].mach, SUPERSONIC);
    assert.equal(divergence[0].machs[0].dynamicPressures.length, 1);
    const pressure = divergence[0].machs[0].dynamicPressures[0];
    const alpha = subcases[0].derivatives.find((row) => row.label === "AngleOfAttack");
    const [, , cz, , cmy] = alpha.rigidSplined;
    near(pressure, SPRING / (AREA * (CHORD * cmy + PIVOT * cz)), 1e-9, "q_D = k / m");
    near(alpha.elasticRestrained[4] / cmy, 1 / (1 - TRIM_PRESSURE / pressure), 1e-9, "the elastic moment slope");
  });
});

test("one run takes the Mach numbers below and above 1 of its trims and of its divergence card", () => {
  // The pivoted wing trimmed at Mach 0.3 and at Mach 1.5, its divergence asked at both: each is what its own run of
  // one flow regime gives (the two tests above).
  const SUPERSONIC = 1.5;
  const cases = ["SinglePointConstrSelection;1", "SubcaseStart;1", "TrimSelection;5", "DivergenceSelection;7",
    "SubcaseStart;2", "TrimSelection;6"];
  const text = pivotedWing(cases, `AeroDivergence;7;2;${MACH};${SUPERSONIC}`) +
    `AeroTrim;6;${SUPERSONIC};${TRIM_PRESSURE}.;AngleOfAttack;0.05\n`;
  const alone = (mach) => withModel(pivotedWing(PIVOTED_CASES, `AeroDivergence;7;2;${mach}`, mach), (model) => {
    const run = solver.run(model, "aeroelastic");
    return { pressure: run.aeroelastic.divergence[0].machs[0].dynamicPressures[0],
      alpha: Array.from(run.aeroelastic.subcases[0].derivatives[0].elasticRestrained) };
  });
  withModel(text, (model) => {
    const run = solver.run(model, "aeroelastic");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    const { subcases, divergence } = run.aeroelastic;
    assert.deepEqual(subcases.map((s) => s.mach), [MACH, SUPERSONIC]);
    assert.deepEqual(divergence[0].machs.map((m) => m.mach), [MACH, SUPERSONIC]);
    [MACH, SUPERSONIC].forEach((mach, k) => {
      const expected = alone(mach);
      near(divergence[0].machs[k].dynamicPressures[0], expected.pressure, 1e-12, `q_D at Mach ${mach}`);
      // The elastic derivatives carry the feedback of the spring through the aerodynamic model of the subcase.
      Array.from(subcases[k].derivatives[0].elasticRestrained).forEach((value, i) =>
        assert.ok(Math.abs(value - expected.alpha[i]) <= 1e-12 * Math.max(1, Math.abs(expected.alpha[i])),
          `elastic derivative ${i} at Mach ${mach}: ${value} differs from ${expected.alpha[i]}`));
    });
    assert.notEqual(divergence[0].machs[0].dynamicPressures[0], divergence[0].machs[1].dynamicPressures[0]);
  });
});

test("a divergence selection without its card, or a Mach number of 1, is refused by name", () => {
  const cases = ["SinglePointConstrSelection;1", "SubcaseStart;1", "DivergenceSelection;7"];
  withModel(pivotedWing(cases, "AeroDivergence;8;1;0.3"), (model) => {
    assert.throws(() => solver.run(model, "aeroelastic"), /divergence-set-missing[^\n]*AeroDivergence 7/);
  });
  withModel(pivotedWing(cases, "AeroDivergence;7;1;0.3;1."), (model) => {
    assert.throws(() => solver.run(model, "aeroelastic"), /divergence-mach[^\n]*other than 1/);
  });
  // A subcase with neither a trim nor a divergence analysis is no static aeroelastic subcase.
  withModel(pivotedWing(["SinglePointConstrSelection;1", "SubcaseStart;1"]), (model) => {
    assert.throws(() => solver.run(model, "aeroelastic"), /trim-missing[^\n]*TrimSelection or a DivergenceSelection/);
  });
});

// --- 2. A cantilever plate -------------------------------------------------------------------------------------------

const CHORD_CELLS = 2;
const SPAN_CELLS = 4;
const MODULUS = 1.0e6;
const nodeOf = (i, j) => 1 + i + (CHORD_CELLS + 1) * j;

// A plate of the planform clamped at its root (y = 0), every grid point a point of the spline; `machs` the Mach
// numbers of its AeroDivergence, three roots at each.
function cantilever({ modulus = MODULUS, machs = [MACH], dynamicPressure = 1, trim = false } = {}) {
  const bulk = [];
  const nodes = [];
  for (let j = 0; j <= SPAN_CELLS; ++j)
    for (let i = 0; i <= CHORD_CELLS; ++i) {
      nodes.push(nodeOf(i, j));
      bulk.push(`Node;${nodeOf(i, j)};;${i * CHORD / CHORD_CELLS};${j * SPAN / SPAN_CELLS};0.`);
    }
  for (let j = 0; j < SPAN_CELLS; ++j)
    for (let i = 0; i < CHORD_CELLS; ++i)
      bulk.push(`ShellQuad4;${1 + i + CHORD_CELLS * j};1;${nodeOf(i, j)};${nodeOf(i + 1, j)};` +
        `${nodeOf(i + 1, j + 1)};${nodeOf(i, j + 1)}`);
  bulk.push("ShellProp;1;1;0.02;1;;1", `IsoMat;1;${modulus};;0.3;1.`,
    `SinglePointConstrList;1;123456;${Array.from({ length: CHORD_CELLS + 1 }, (_, i) => nodeOf(i, 0)).join(";")}`,
    "Parameter;AutoSingularityConstr;Yes", ...aerodynamics(nodes, dynamicPressure),
    `AeroDivergence;7;3;${machs.join(";")}`);
  return deckOf(["SinglePointConstrSelection;1", "SubcaseStart;1", "DivergenceSelection;7",
    ...(trim ? ["TrimSelection;5"] : [])], bulk);
}

function rootsOf(text, options) {
  return withModel(text, (model) => {
    const run = solver.run(model, "aeroelastic", options);
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    return run.aeroelastic.divergence[0].machs.map((atMach) => Array.from(atMach.dynamicPressures));
  });
}

test("the divergence pressures of a plate wing are proportional to its modulus and fall with the Mach number", () => {
  const [low, high] = rootsOf(cantilever({ machs: [0, 0.6] }));
  assert.equal(low.length, 3);
  assert.ok(low[0] > 0 && low[0] < low[1] && low[1] < low[2], JSON.stringify(low));
  // The lift slope rises with the Mach number (the Prandtl-Glauert factor): the wing diverges sooner.
  assert.ok(high[0] < low[0], `${high[0]} against ${low[0]}`);
  const [stiffer] = rootsOf(cantilever({ modulus: 2 * MODULUS, machs: [0] }));
  for (let root = 0; root < 3; ++root) near(stiffer[root], 2 * low[root], 1e-8, `root ${root + 1}`);
});

test("the method of complex eigenvalues of the subcase asks for more roots, the divergence keeps its own", () => {
  // The AeroDivergence asks for three roots, the ComplexEigenMethod its subcase selects for five: the analysis gives
  // the five roots of smallest modulus, real or complex, beside the three divergence pressures of a run without it.
  const withMethod = (card) => cantilever().replace("DivergenceSelection;7", "DivergenceSelection;7\n" +
    "ComplexEigenMethodSelection;101") + `${card}\n`;
  const [plain] = rootsOf(cantilever());
  const rootsWith = (card) => withModel(withMethod(card), (model) => {
    const run = solver.run(model, "aeroelastic");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    assert.ok(!run.diagnostics.some((d) => d.code === "ignored-card" && d.card === "ComplexEigenMethod"));
    return run.aeroelastic.divergence[0];
  });
  const divergence = rootsWith("ComplexEigenMethod;101;HessenbergMethod;;;;;5");
  assert.equal(divergence.extractedCount, 5);
  assert.equal(divergence.methodId, 101);
  assert.equal(divergence.methodName, "HessenbergMethod");
  const [atMach] = divergence.machs;
  for (let root = 0; root < 3; ++root) near(atMach.dynamicPressures[root], plain[root], 1e-9, `root ${root + 1}`);
  // Five complex dynamic pressures (real and imaginary parts), of increasing modulus; every divergence pressure below
  // the largest of them is among them, as a real root.
  assert.equal(atMach.roots.length, 10);
  const moduli = [0, 1, 2, 3, 4].map((k) => Math.hypot(atMach.roots[2 * k], atMach.roots[2 * k + 1]));
  for (let k = 1; k < 5; ++k) assert.ok(moduli[k] >= moduli[k - 1] * (1 - 1e-9), JSON.stringify(moduli));
  const real = [0, 1, 2, 3, 4].filter((k) => Math.abs(atMach.roots[2 * k + 1]) <= 1e-6 * moduli[k] &&
    atMach.roots[2 * k] > 0).map((k) => atMach.roots[2 * k]);
  for (const pressure of atMach.dynamicPressures)
    if (pressure <= moduli[4]) assert.ok(real.some((value) => Math.abs(value - pressure) <= 1e-8 * pressure),
      `${pressure} among ${JSON.stringify(real)}`);
  // The block Lanczos method gives its number of roots on its search region (NDj), not in ND0.
  const lanczos = rootsWith("ComplexEigenMethod;101;ComplexLanczos;;;;;;0.;0.;;;;;4");
  assert.equal(lanczos.extractedCount, 4);
  assert.equal(lanczos.methodName, "ComplexLanczos");
  assert.equal(lanczos.machs[0].roots.length, 8);
  assert.deepEqual(Array.from(lanczos.machs[0].roots), Array.from(atMach.roots).slice(0, 8));
  // A method that asks for fewer roots changes nothing; one the model does not have is refused by name.
  assert.deepEqual(rootsOf(withMethod("ComplexEigenMethod;101;HessenbergMethod;;;;;1")), [plain]);
  withModel(withMethod("ComplexEigenMethod;102;HessenbergMethod;;;;;5"), (model) => {
    assert.throws(() => solver.run(model, "aeroelastic"), /divergence-method-missing[^\n]*ComplexEigenMethod 101/);
  });
});

test("the pressures of a trim grow as 1 / (1 - q / q_D) when q nears the first divergence pressure", () => {
  const [[first]] = rootsOf(cantilever());
  // The lift of the angle of attack at q = (1 − ε)·q_D is its part along the divergence mode over ε, plus what the
  // other modes carry, which does not grow: between ε = 1e-3 and 1e-4 it is multiplied by ten, to that remainder.
  const liftAt = (margin) => withModel(cantilever({ dynamicPressure: first * (1 - margin), trim: true }), (model) => {
    const run = solver.run(model, "aeroelastic");
    return run.aeroelastic.subcases[0].derivatives[0].elasticRestrained[2];
  });
  near(liftAt(1e-4) / liftAt(1e-3), 10, 2e-2, "the growth of the lift between two margins");
});
