// The torsion of a Beam2 with warping points (src/elements/bars_beams/BeamWarping) against closed forms: V. Z. Vlasov,
// "Thin-Walled Elastic Beams", 2nd edition, 1961; S. P. Timoshenko and J. M. Gere, "Theory of Elastic Stability", 2nd
// edition, McGraw-Hill, 1961, articles 5.3 (twist of a cantilever), 5.4 (torsional buckling) and 6.3 (lateral buckling).
// An I section of thin walls: flanges 100 × 10, web 190 × 6.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";
import { displacement, real, withModel } from "../helpers/static-models.mjs";

const E = 210000, NU = 0.3, G = E / (2 * (1 + NU)), LENGTH = 3000, TORQUE = 1e6;
const DEPTH = 190, WIDTH = 100, FLANGE = 10, WEB = 6;
const AREA = 2 * WIDTH * FLANGE + DEPTH * WEB;
const STRONG = 2 * WIDTH * FLANGE * (DEPTH / 2) ** 2 + (WEB * DEPTH ** 3) / 12, WEAK = (2 * FLANGE * WIDTH ** 3) / 12;
const TORSION = (2 * WIDTH * FLANGE ** 3 + DEPTH * WEB ** 3) / 3, WARPING = (WEAK * DEPTH ** 2) / 4;
const RATE = Math.sqrt((G * TORSION) / (E * WARPING)); // k = √(G·J/(E·CW))
const POINT = 1000; // the scalar point of grid point i is POINT + i

// A BeamProp whose J and CW are multiplied by `first` at end A and `last` at end B.
function property(id, first = 1, last = 1, warping = WARPING) {
  const section = (factor) => `${real(AREA)};${STRONG};${WEAK};;${TORSION * factor}`;
  const station = first === last ? "" : `;Yes;1.;${section(last)};;;;;;;;;`;
  return `BeamProp;${id};1;${section(first)};;;;;;;;;${station};;0.;0.;;;;;${warping * first};${warping * last}`;
}
// A beam of `count` elements along X, its axis Z the strong direction; `taper` the ratio of J and CW of its ends.
function beam(count, { taper = 1, warping = WARPING, points = true, records = [], control = [], solution = 101 } = {}) {
  const factor = (i) => 1 + ((taper - 1) * i) / count;
  const bulk = [`IsoMat;1;${real(E)};${G};${NU};7.85e-9`];
  for (let i = 1; i <= count + 1; ++i) {
    bulk.push(`Node;${i};;${real((LENGTH * (i - 1)) / count)};0.;0.`);
    if (points) bulk.push(`ScalarPoint;${POINT + i}`);
  }
  for (let i = 1; i <= count; ++i) {
    const own = taper === 1 ? 1 : i;
    bulk.push(`Beam2;${i};${own};${i};${i + 1};0.;;0.;1.${points ? `;;;;;;;;;;${POINT + i};${POINT + i + 1}` : ""}`);
    if (taper !== 1 || i === 1) bulk.push(property(own, factor(i - 1), factor(taper === 1 ? i - 1 : i), warping));
  }
  return ["[executive]", `SolutionSequence;${solution}`, "[case]", "SinglePointConstrSelection;1", ...control, "[model]",
    ...bulk, ...records, ""].join("\n");
}
const STATIC = ["SubcaseStart;1", "DisplacementOutput;All", "ElemForceOutput;All", "StaticLoadSelection;2"];
const cantilever = (count, options = {}) => beam(count, { control: STATIC, ...options, records: [
  "SinglePointConstrList;1;123456;1", ...(options.points === false ? [] : [`SinglePointConstrList;1;0;${POINT + 1}`]),
  `PointMomentLoad;2;${count + 1};;${real(TORQUE)};1.;0.;0.`, ...(options.records ?? [])] });
function forcesOf(run) {
  const table = run.elementTables.find((t) => t.kind === "forces"), n = table.components.length;
  return Array.from(table.ids, (id, row) => ({ id, node: table.nodeIds[row],
    ...Object.fromEntries(table.components.map((name, c) => [name, table.values[row * n + c]])) }));
}
const close = (actual, expected, tolerance, message) =>
  assert.ok(Math.abs(actual - expected) <= tolerance * Math.abs(expected), `${message}: ${actual}, expected ${expected}`);

test("a Beam2 with restrained warping has the twist and the warping torque of the closed form, whatever the mesh", () => {
  const a = RATE * LENGTH;
  for (const count of [1, 3])
    for (const isTipRestrained of [false, true]) {
      const records = isTipRestrained ? [`SinglePointConstrList;1;0;${POINT + count + 1}`] : [];
      withModel(cantilever(count, { records }), (model) => {
        const run = solver.run(model, "statics");
        const exact = (TORQUE / (G * TORSION)) *
          (isTipRestrained ? LENGTH - (2 * Math.tanh(a / 2)) / RATE : LENGTH - Math.tanh(a) / RATE);
        close(displacement(run, count + 1, 3), exact, 1e-11, `${count} elements, twist`);
        const rows = forcesOf(run), tip = rows.at(-1);
        for (const row of rows) close(row.totalTorque, TORQUE, 1e-10, "total torque");
        close(rows[0].warpingTorque, TORQUE, 1e-10, "warping torque at the root");
        close(tip.warpingTorque, isTipRestrained ? TORQUE : TORQUE / Math.cosh(a), 1e-9, "warping torque at the tip");
        // B = −E·CW·θ'': −T·tanh(αL)/α at the root, zero at a free tip; ∓T·tanh(αL/2)/α between two restrained ends.
        const root = -(TORQUE / RATE) * (isTipRestrained ? Math.tanh(a / 2) : Math.tanh(a));
        close(rows[0].bimoment, root, 1e-9, "bimoment at the root");
        assert.ok(Math.abs(tip.bimoment - (isTipRestrained ? -root : 0)) < 1e-8 * Math.abs(root), "bimoment at the tip");
      });
    }
});

test("a small or a large warping stiffness gives the torsion of Saint-Venant or that of two flanges", () => {
  withModel(cantilever(1, { warping: 1e-6 * WARPING }), (model) => close(displacement(solver.run(model, "statics"), 2, 3),
    (TORQUE / (G * TORSION)) * (LENGTH - 1e-3 / RATE), 1e-9, "a small coefficient"));
  // θ = T·L³/(3·E·CW), the flanges as two cantilevers; G·J is 1e-9 of the warping stiffness.
  withModel(cantilever(1, { warping: 1e9 * WARPING }), (model) => close(displacement(solver.run(model, "statics"), 2, 3),
    (TORQUE * LENGTH ** 3) / (3 * E * 1e9 * WARPING), 1e-6, "a large coefficient"));
});

test("without warping points the warping coefficient is not used, and a run says so", () => {
  withModel(cantilever(2, { points: false }), (model) => {
    const run = solver.run(model, "statics");
    close(displacement(run, 3, 3), (TORQUE * LENGTH) / (G * TORSION), 1e-11, "twist");
    assert.ok(run.diagnostics.some((d) => d.code === "ignored-field" && /warping/.test(d.message)));
  });
  withModel(cantilever(2), (model) =>
    assert.ok(!solver.run(model, "statics").diagnostics.some((d) => d.code === "ignored-field")));
});

test("a tapered Beam2 converges to one value", () => {
  const twist = (count) => withModel(cantilever(count, { taper: 3 }), (model) =>
    displacement(solver.run(model, "statics"), count + 1, 3));
  const [one, two, four, reference] = [1, 2, 4, 16].map(twist);
  assert.ok(Math.abs(one / reference - 1) < 4e-3 && Math.abs(two / reference - 1) < 1e-3, `${one}, ${two}, ${reference}`);
  const order = Math.log2((two - reference) / (four - reference));
  assert.ok(order > 1.7 && order < 2.4, `order ${order}`);
});

// The lowest load factor of a beam held against the twist at its two ends, free to warp there.
function lowestFactor(count, records) {
  const control = ["SubcaseStart;1", "StaticLoadSelection;2", "SubcaseStart;2", "EigenMethodSelection;5",
    "StaticSubcaseSelection;1"];
  return withModel(beam(count, { solution: 105, control, records: ["SinglePointConstrList;1;1234;1",
    `SinglePointConstrList;1;234;${count + 1}`, "LanczosEigenMethod;5;;;4", ...records] }), (model) =>
    Math.min(...solver.run(model, "buckling").eigenvalues.at(-1).rows.map((row) => Math.abs(row.eigenvalue))));
}
for (const [name, exact, recordsOf] of [
  ["lateral buckling under a uniform moment",
    (Math.PI / LENGTH) * Math.sqrt(E * WEAK * (G * TORSION + (E * WARPING * Math.PI ** 2) / LENGTH ** 2)),
    (count) => ["PointMomentLoad;2;1;;1.;0.;1.;0.", `PointMomentLoad;2;${count + 1};;-1.;0.;1.;0.`]],
  ["torsional buckling of a column",
    (AREA / (STRONG + WEAK)) * (G * TORSION + (E * WARPING * Math.PI ** 2) / LENGTH ** 2),
    (count) => [`PointForceLoad;2;${count + 1};;1.;-1.;0.;0.`, `SinglePointConstrList;1;23;1;Through;${count + 1}`]],
])
  test(`${name} with the warping of the section`, () => {
    const errors = [8, 16].map((count) => lowestFactor(count, recordsOf(count)) / exact - 1);
    assert.ok(errors[1] > 0 && errors[1] < 5e-3, `error ${errors[1]}`);
    const order = Math.log2(errors[0] / errors[1]);
    assert.ok(order > 1.8 && order < 2.2, `order ${order}`);
  });

test("the condensed path gives the results of the full path, the warping points shared by its units", () => {
  const count = 200;
  oor.writeFile("/work/beam-warping.oos", cantilever(count, { records: [`SinglePointConstrList;1;123456;${count + 1}`,
    `PointMomentLoad;2;${count / 2};;${real(TORQUE)};1.;0.;0.`, `PointForceLoad;2;${count / 4};;5.;0.;1.;0.5`] }));
  const deck = oor.readModel("/work/beam-warping.oos", { strict: true });
  const model = solver.modelFromReader(oor, deck, { condensation: { units: "automatic", maxUnitBytes: 200000 } });
  try {
    const full = solver.run(model, "statics"), condensed = solver.run(model, "statics", { condensation: { units: "all" } });
    assert.ok(condensed.condensation.condensedUnits.length > 1, "several units");
    const tablesOf = (run) => [run.nodalTables.find((t) => t.kind === "displacements"),
      run.elementTables.find((t) => t.kind === "forces")];
    tablesOf(full).forEach((table, k) => {
      const other = tablesOf(condensed)[k], scale = Math.max(...table.values.map(Math.abs));
      assert.deepEqual(Array.from(other.ids), Array.from(table.ids));
      table.values.forEach((value, i) => assert.ok(Math.abs(other.values[i] - value) < 1e-7 * scale, `${table.kind} ${i}`));
    });
  } finally { model.delete(); deck.delete(); }
});

test("the derivatives of the twist with respect to J and to the warping coefficients", () => {
  const count = 2;
  oor.writeFile("/work/beam-warping.oos", cantilever(count));
  const deck = oor.readModel("/work/beam-warping.oos", { strict: true });
  const model = solver.modelFromReader(oor, deck);
  try {
    const fields = [["stationSection", 4, TORSION], ["warpingCoefficient", 0, WARPING], ["warpingCoefficient", 1, WARPING]];
    const problem = solver.createOptimization(model, {
      variables: fields.map((_, i) => ({ id: i + 1, initialValue: 1, lower: 0.5, upper: 2 })),
      relations: fields.map(([field, fieldItem, value], i) => ({ id: i + 1, targetKind: "property", targetCard: "BeamProp",
        targetId: 1, field, fieldItem, terms: [{ variableId: i + 1, coefficient: value }] })),
      responses: [{ id: 10, type: "Displacement", attributeA: 4, targets: [count + 1] }],
    });
    const point = problem.evaluate();
    const gradient = Array.from(point.gradients().responses[0].values);
    // J·∂θ/∂J and CW·∂θ/∂CW of the closed form θ = T/(G·J)·(L − tanh(k·L)/k), CW the same at the two ends.
    const twist = (j, cw) => {
      const k = Math.sqrt((G * j) / (E * cw));
      return (TORQUE / (G * j)) * (LENGTH - Math.tanh(k * LENGTH) / k);
    };
    const h = 1e-4;
    const byTorsion = (twist(TORSION * (1 + h), WARPING) - twist(TORSION * (1 - h), WARPING)) / (2 * h);
    const byWarping = (twist(TORSION, WARPING * (1 + h)) - twist(TORSION, WARPING * (1 - h))) / (2 * h);
    close(gradient[0], byTorsion, 1e-5, "by J");
    close(gradient[1] + gradient[2], byWarping, 1e-3, "by CW");
    point.delete();
    problem.delete();
  } finally { model.delete(); deck.delete(); }
});

test("a Beam2 refuses half a warping, a warping without coefficient and what its torsion does not take", () => {
  const refused = (text, expected) => withModel(text, (model) => assert.throws(() => solver.run(model, "statics"), expected));
  const text = cantilever(1);
  refused(text.replace(`;${POINT + 1};${POINT + 2}`, `;${POINT + 1}`), /warping points of both ends/);
  refused(text.replace(`;${POINT + 1};${POINT + 2}`, `;${POINT + 1};2`), /scalar point/);
  refused(cantilever(1, { warping: 0 }), /positive warping coefficients/);
  refused(cantilever(1, { records: ["BeamDistributedLoad;2;1;MomentXAlongLength;ActualLength;0.;1.;3000.;1."] }),
    /distributed torque/);
  refused(`${text}Parameter;ElementFormulation;MixedHybridFormulation\nParameter;GeometryDeclarations;Given\n`,
    /not supported by MixedHybridFormulation/);
});
