// The discontinuity of the stresses of the solids, the plane elements and the shells (ElemStressDiscontinuityOutput) and
// the relative value of the model (src/output/arrays/ContinuumStressDiscontinuities, docs/grid-point-stresses.md):
// - on a quarter of a thick cylinder under an internal pressure (Lamé; S. P. Timoshenko and J. N. Goodier, "Theory of
//   Elasticity", 3rd edition, McGraw-Hill, 1970, article 28), with its exact displacements on its outline, the estimate
//   is close to the error of the stresses and is halved with the size of the linear elements;
// - a uniform stress has no discontinuity, and two properties are not averaged together.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { solver } from "../helpers/runtime.mjs";
import { real, withModel } from "../helpers/static-models.mjs";

const E = 200000, NU = 0.3, A = 100, B = 200, PRESSURE = 50, THICKNESS = 10;
const C1 = (PRESSURE * A * A) / (B * B - A * A), C2 = C1 * B * B; // σr = C1 − C2/r², σθ = C1 + C2/r²

// The tables of a run by element type, for one kind, each as a list of rows by component.
function rowsOf(run, elementType, kind) {
  const table = run.elementTables.find((t) => t.elementType === elementType && t.kind === kind);
  if (!table) return undefined;
  const n = table.components.length;
  return Array.from(table.ids, (id, row) => ({ id, node: table.nodeIds[row],
    ...Object.fromEntries(table.components.map((name, c) => [name, table.values[row * n + c]])) }));
}
const modelRow = (run) => rowsOf(run, "Model", "stressDiscontinuity")?.[0];

// The quarter of the cylinder in n × 2n elements, held along its axis (plane strain).
function cylinder(card, n, request = "All", extra = []) {
  const isSolid = card === "SolidHexa", layers = isSolid ? 2 : 1;
  const node = (i, j, k = 0) => 1 + i + (n + 1) * (j + (2 * n + 1) * k);
  const bulk = [`IsoMat;1;${real(E)};;${NU}`, isSolid ? "SolidProp;1;1" : `PlaneProp;1;1;${real(THICKNESS)}`], points = {};
  for (let k = 0; k < layers; ++k)
    for (let j = 0; j <= 2 * n; ++j)
      for (let i = 0; i <= n; ++i) {
        const r = A + ((B - A) * i) / n, angle = (Math.PI * j) / (4 * n), id = node(i, j, k);
        const x = [r * Math.cos(angle), r * Math.sin(angle)];
        points[id] = x;
        bulk.push(`Node;${id};;${real(x[0])};${real(x[1])};${real(k * THICKNESS)}`, `SinglePointConstrList;1;3;${id}`);
        if (i > 0 && i < n && j > 0 && j < 2 * n) continue;
        const u = ((1 + NU) / E) * (C1 * (1 - 2 * NU) * r + C2 / r);
        bulk.push(`SinglePointConstrList;1;12;${id}`);
        for (const c of [0, 1]) bulk.push(`EnforcedMotionConstr;2;${id};${c + 1};${real((u * x[c]) / r)}`);
      }
  let element = 0;
  for (let j = 0; j < 2 * n; ++j)
    for (let i = 0; i < n; ++i) {
      const face = (k) => [node(i, j, k), node(i + 1, j, k), node(i + 1, j + 1, k), node(i, j + 1, k)];
      bulk.push(`${card};${++element};1;${(isSolid ? [...face(0), ...face(1)] : face(0)).join(";")}`);
    }
  const text = ["[executive]", "SolutionSequence;101", "[case]", ...extra, "SinglePointConstrSelection;1", "SubcaseStart;1",
    "StressOutput;All;CornerResults", `ElemStressDiscontinuityOutput;${request}`, "StaticLoadSelection;2", "[model]",
    ...bulk, ""].join("\n");
  return { text, points };
}

// The von Mises value of a difference of stresses of the plane (xx, yy, zz, xy).
const vonMises = ([x, y, z, s]) => Math.sqrt(0.5 * ((x - y) ** 2 + (y - z) ** 2 + (z - x) ** 2) + 3 * s * s);
// The root mean square error of the stresses at the corners of the elements, over that of the exact stresses.
function exactError(run, card, points) {
  let error = 0, stress = 0;
  for (const row of rowsOf(run, card, "stress")) {
    if (row.node === 0) continue;
    const [x, y] = points[row.node], r2 = x * x + y * y;
    const radial = C1 - C2 / r2, hoop = C1 + C2 / r2;
    const exact = [(radial * x * x + hoop * y * y) / r2, (radial * y * y + hoop * x * x) / r2, NU * (radial + hoop),
      ((radial - hoop) * x * y) / r2];
    const found = [row.oxx, row.oyy, row.ozz, row.shear ?? row.txy];
    error += vonMises(found.map((value, k) => value - exact[k])) ** 2;
    stress += vonMises(exact) ** 2;
  }
  return Math.sqrt(error / stress);
}

test("the estimate of the mesh error follows the error of the stresses of a thick cylinder", () => {
  const found = {};
  for (const card of ["PlaneStrainQuad4", "SolidHexa"])
    for (const n of [4, 8]) {
      const { text, points } = cylinder(card, n);
      withModel(text, (model) => {
        const run = solver.run(model, "statics"), row = modelRow(run), exact = exactError(run, card, points);
        assert.ok(row.relative > 0.8 * exact && row.relative < 1.1 * exact, `${card} ${n}: ${row.relative}, error ${exact}`);
        assert.ok(Math.abs(row.relative - row.vonMises / Math.hypot(row.vonMises, row.stress)) < 1e-12);
        // The polygon of the mesh: 2n triangles of each radius.
        const volume = THICKNESS * n * (B * B - A * A) * Math.sin(Math.PI / (4 * n));
        assert.ok(Math.abs(row.volume / volume - 1) < 1e-12, `volume ${row.volume}, expected ${volume}`);
        assert.equal(rowsOf(run, card, "stressDiscontinuity").length, 2 * n * n);
        assert.ok(run.diagnostics.some((d) => d.code === "mesh-error" && d.severity === "information"));
        found[`${card}${n}`] = row.relative;
      });
    }
  const order = Math.log2(found.PlaneStrainQuad44 / found.PlaneStrainQuad48);
  assert.ok(order > 0.85 && order < 1.15, `order ${order}`);
  for (const n of [4, 8]) assert.ok(Math.abs(found[`SolidHexa${n}`] / found[`PlaneStrainQuad4${n}`] - 1) < 1e-4);
});

test("the discontinuities are written for the elements asked for, from all their neighbours", () => {
  const rows = (request, extra) => withModel(cylinder("PlaneStrainQuad4", 4, request, extra).text, (model) => {
    const run = solver.run(model, "statics");
    return { elements: rowsOf(run, "PlaneStrainQuad4", "stressDiscontinuity"), model: modelRow(run) };
  });
  const all = rows("All"), some = rows("7", ["SetDefinition;7;5;6"]);
  assert.deepEqual(some.elements, all.elements.filter((row) => row.id === 5 || row.id === 6));
  assert.ok(some.model.volume < all.model.volume);
});

test("a uniform stress has no discontinuity, across two properties neither", () => {
  // Two plane elements side by side, held everywhere under a temperature rise: each property has its own uniform stress.
  const text = ["[executive]", "SolutionSequence;101", "[case]", "SinglePointConstrSelection;1", "SubcaseStart;1",
    "ElemStressDiscontinuityOutput;All", "TemperatureSelection;3;TemperatureLoadPart", "[model]",
    "IsoMat;1;200000.;;0.3;;1.2e-5", "IsoMat;2;70000.;;0.3;;2.4e-5", "PlaneProp;1;1;1.", "PlaneProp;2;2;1.",
    ...[[0, 0], [1, 0], [2, 0], [0, 1], [1.2, 1], [2, 1]].map(([x, y], i) => `Node;${i + 1};;${real(x)};${real(y)};0.`),
    "SinglePointConstrList;1;123456;1;Through;6", "DefaultTemperatureLoad;3;100.",
    "PlaneStressQuad4;1;1;1;2;5;4", "PlaneStressQuad4;2;2;2;3;6;5", ""].join("\n");
  withModel(text, (model) => {
    const run = solver.run(model, "statics");
    for (const row of rowsOf(run, "PlaneStressQuad4", "stressDiscontinuity"))
      assert.ok(row.relative < 1e-12, `element ${row.id}: ${row.relative}`);
    assert.ok(modelRow(run).relative < 1e-12 && modelRow(run).stress > 0);
  });
});

test("the shells count in the value of the model with their two fibres", () => {
  // A cantilever plate of one row of elements under an end force: the bending stress is linear along it.
  const count = 6, bulk = ["IsoMat;1;200000.;;0.", "ShellProp;1;1;2.;1;;1"];
  for (let i = 0; i <= count; ++i)
    for (const j of [0, 1]) bulk.push(`Node;${1 + i + (count + 1) * j};;${real(10 * i)};${real(10 * j)};0.`);
  for (let i = 0; i < count; ++i)
    bulk.push(`ShellQuad4;${i + 1};1;${[1 + i, 2 + i, 2 + i + count + 1, 1 + i + count + 1].join(";")}`);
  bulk.push(`SinglePointConstrList;1;123456;1;${count + 2}`, `PointForceLoad;2;${count + 1};;1.;0.;0.;5.`,
    `PointForceLoad;2;${2 * count + 2};;1.;0.;0.;5.`);
  const text = ["[executive]", "SolutionSequence;101", "[case]", "SinglePointConstrSelection;1", "SubcaseStart;1",
    "ElemStressDiscontinuityOutput;All", "StaticLoadSelection;2", "[model]", ...bulk, ""].join("\n");
  withModel(text, (model) => {
    const run = solver.run(model, "statics"), row = modelRow(run);
    assert.ok(Math.abs(row.volume - 60 * 10 * 2) < 1e-9, `volume ${row.volume}`);
    // The sums of the rows of the elements, of one volume each.
    const squares = rowsOf(run, "ShellQuad4", "stressDiscontinuity").map((r) => r.vonMises ** 2);
    assert.equal(squares.length, 2 * count);
    const mean = Math.sqrt(squares.reduce((sum, value) => sum + value, 0) / squares.length);
    assert.ok(Math.abs(row.vonMises / mean - 1) < 1e-12 && row.relative > 0.01, `${row.vonMises}, rows ${mean}`);
  });
});
