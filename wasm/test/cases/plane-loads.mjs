// The thermal loads of the plane and axisymmetric elements and the tractions on their sides, against closed forms (S. P. Timoshenko and J. N. Goodier, "Theory of Elasticity", 3rd edition, McGraw-Hill, 1970, articles 28 and
// 150):
// - a plane element of any shape that expands freely has no stress; held in its plane it has −E·α·ΔT/(1 − ν) in plane
//   stress and −E·α·ΔT/(1 − 2ν) in plane strain; free in its plane and held across it, −E·α·ΔT across;
// - a thick cylinder held along its axis under an internal pressure (Lamé), and under a temperature linear in the
//   radius.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { solver } from "../helpers/runtime.mjs";
import { real, withModel } from "../helpers/static-models.mjs";

const E = 200000, NU = 0.3, ALPHA = 1.2e-5, RISE = 100;
const MATERIAL = `IsoMat;1;${real(E)};;${NU};1.e-9;${ALPHA};20.`;
const deck = (control, bulk) => ["[executive]", "SolutionSequence;101", "[case]", "SinglePointConstrSelection;1",
  "SubcaseStart;1", "DisplacementOutput;All", "StressOutput;All", ...control, "[model]", MATERIAL, ...bulk, ""].join("\n");
const THERMAL = ["TemperatureSelection;3;TemperatureLoadPart"];

// The stress rows of a run, each by its components, and the displacement of a grid point.
function stressesOf(run) {
  const table = run.elementTables.find((t) => t.kind === "stress");
  const n = table.components.length;
  return Array.from({ length: table.values.length / n }, (_, row) =>
    Object.fromEntries(table.components.map((name, c) => [name, table.values[row * n + c]])));
}
function displacementOf(run, id, component) {
  const table = run.nodalTables.find((t) => t.kind === "displacements");
  return table.values[Array.from(table.ids).indexOf(id) * 6 + component];
}

// One element on a distorted quadrilateral, or its triangle, in the X-Z plane, the mid-side points on the middle.
const CORNERS = [[0, 0], [2, 0.2], [2.4, 1.6], [-0.2, 1.2]];
function patch(card) {
  const count = card.includes("Tria") ? 3 : 4, isQuadratic = /[68]$/.test(card);
  const points = CORNERS.slice(0, count);
  if (isQuadratic)
    for (let i = 0; i < count; ++i)
      points.push([0, 1].map((c) => (CORNERS[i][c] + CORNERS[(i + 1) % count][c]) / 2));
  return { points, bulk: [`${card};1;1;${points.map((_, i) => i + 1).join(";")}`, "PlaneProp;1;1;0.5",
    ...points.map(([x, z], i) => `Node;${i + 1};;${real(x)};0.;${real(z)}`),
    `DefaultTemperatureLoad;3;${real(20 + RISE)}`] };
}
for (const state of ["Stress", "Strain"])
  for (const shape of ["Tria3", "Quad4", "Tria6", "Quad8"]) {
    const card = `Plane${state}${shape}`;
    test(`${card} under a uniform temperature, free and held`, () => {
      const { points, bulk } = patch(card);
      const scale = E * ALPHA * RISE;
      // Free in its plane: X and Z held at the first point, Z at the second by a spring of no force.
      withModel(deck(THERMAL, [...bulk, "SinglePointConstrList;1;123456;1", "SpringDofInline;9;1.;2;3"]), (model) => {
        const run = solver.run(model, "statics");
        // In plane strain the held normal strain adds ν: the in-plane expansion is (1 + ν)·α·ΔT.
        const growth = (state === "Strain" ? 1 + NU : 1) * ALPHA * RISE;
        for (const row of stressesOf(run)) {
          for (const name of ["oxx", "ozz", "shear"]) assert.ok(Math.abs(row[name]) < 1e-5 * scale, `${name} ${row[name]}`);
          assert.ok(Math.abs(row.oyy - (state === "Strain" ? -scale : 0)) < 1e-5 * scale, `across ${row.oyy}`);
        }
        const length = Math.hypot(...points[2]);
        const moved = Math.hypot(points[2][0] + displacementOf(run, 3, 0), points[2][1] + displacementOf(run, 3, 2));
        assert.ok(Math.abs(moved / length - 1 - growth) < 1e-4 * growth, `growth ${moved / length - 1}`);
      });
      withModel(deck(THERMAL, [...bulk, `SinglePointConstrList;1;123456;1;Through;${points.length}`]), (model) => {
        const held = -scale / (state === "Strain" ? 1 - 2 * NU : 1 - NU);
        for (const row of stressesOf(solver.run(model, "statics")))
          for (const name of ["oxx", "ozz"]) assert.ok(Math.abs(row[name] - held) < 1e-9 * scale, `${name} ${row[name]}`);
      });
    });
  }

// A thick cylinder of radii A and B, held along its axis, in `count` elements through its thickness.
const A = 100, B = 200, HEIGHT = 40, PRESSURE = 50;
const lame = (r) => ((1 + NU) * PRESSURE * A * A) / (E * (B * B - A * A)) * ((1 - 2 * NU) * r + (B * B) / r);
const heat = (r) => (RISE / (B - A)) * ((r ** 3 - A ** 3) / 3 - (A * (r * r - A * A)) / 2); // ∫ ΔT r dr
const hot = (r) => (ALPHA * (1 + NU)) / (1 - NU) *
  (heat(r) / r + (((1 - 2 * NU) * r * r + A * A) / (r * (B * B - A * A))) * heat(B));
function cylinder(card, count, isPressure, angle = 0) {
  const isQuadratic = card !== "AxisymQuad4", columns = isQuadratic ? 2 * count : count, rows = isQuadratic ? 2 : 1;
  const node = (i, j) => 1 + i + (columns + 1) * j;
  const bulk = ["SolidProp;1;1"], used = new Set();
  let element = 0;
  const add = (nodes) => {
    nodes.forEach((id) => used.add(id));
    bulk.push(`${card};${++element};1;${nodes.join(";")}`);
  };
  for (let e = 0; e < count; ++e) {
    const i = isQuadratic ? 2 * e : e, d = isQuadratic ? 2 : 1;
    if (card === "AxisymQuad4") add([node(i, 0), node(i + 1, 0), node(i + 1, 1), node(i, 1)]);
    else if (card === "AxisymQuad8") add([node(i, 0), node(i + d, 0), node(i + d, d), node(i, d), node(i + 1, 0),
      node(i + d, 1), node(i + 1, d), node(i, 1)]);
    else {
      // The triangle lists its points around it, a corner then a middle.
      add([node(i, 0), node(i + 1, 0), node(i + 2, 0), node(i + 1, 1), node(i, 2), node(i, 1)]);
      add([node(i + 2, 0), node(i + 2, 1), node(i + 2, 2), node(i + 1, 2), node(i, 2), node(i + 1, 1)]);
    }
  }
  for (const id of used) {
    const i = (id - 1) % (columns + 1), j = (id - 1 - i) / (columns + 1), r = A + ((B - A) * i) / columns;
    bulk.push(`Node;${id};;${real(r)};0.;${real((HEIGHT * j) / rows)}`, `SinglePointConstrList;1;3;${id}`,
      `NodeTemperatureLoad;3;${id};${real(20 + (RISE * (r - A)) / (B - A))}`);
  }
  if (isPressure)
    bulk.push(`AxisymTractionLoad;2;1;${real(PRESSURE)};;${node(0, 0)};${node(0, rows)};${real(angle)}`);
  return { text: deck(isPressure ? ["StaticLoadSelection;2"] : THERMAL, bulk), inner: node(0, 0), outer: node(columns, 0) };
}
for (const [card, count, tolerance] of [["AxisymQuad4", 24, 2e-3], ["AxisymQuad8", 4, 1e-4], ["AxisymTria6InlineMat", 8, 3e-4]])
  test(`a thick cylinder of ${card} under a pressure and under a temperature`, () => {
    for (const [isPressure, exact] of [[true, lame], [false, hot]]) {
      const { text, inner, outer } = cylinder(card, count, isPressure);
      withModel(text, (model) => {
        const run = solver.run(model, "statics");
        for (const [id, r] of [[inner, A], [outer, B]]) {
          const u = displacementOf(run, id, 0);
          assert.ok(Math.abs(u - exact(r)) < tolerance * exact(r), `${isPressure ? "pressure" : "heat"} at ${r}: ${u}`);
        }
      });
    }
  });

test("a traction on a side turns from the radius to the axis, and needs a side", () => {
  // At 90 degrees the traction on the inner wall acts along the axis: the resultant 2π·A·HEIGHT·p goes to the supports.
  const { text } = cylinder("AxisymQuad8", 2, true, 90);
  withModel(text.replace("DisplacementOutput;All", "DisplacementOutput;All\nSinglePointConstrForceOutput;All"), (model) => {
    const run = solver.run(model, "statics");
    const table = run.nodalTables.find((t) => /spc|singlePoint/i.test(t.kind));
    let axial = 0;
    for (let i = 2; i < table.values.length; i += 6) axial += table.values[i];
    const resultant = 2 * Math.PI * A * HEIGHT * PRESSURE;
    assert.ok(Math.abs(axial + resultant) < 1e-9 * resultant, `${axial}, expected ${-resultant}`);
  });
  // The opposite corner in place of the other end of the side.
  withModel(text.replace(/(AxisymTractionLoad;2;1;50\.;;\d+;)\d+/, (_, record) => `${record}13`), (model) =>
    assert.throws(() => solver.run(model, "statics"), /two neighbouring corners/));
});

// A pressure p on every side of one element of any shape: σ = −p in every direction of its plane, whatever the
// order of the two points of a side.
for (const state of ["Stress", "Strain"])
  for (const shape of ["Tria3", "Quad4", "Tria6", "Quad8"])
    test(`Plane${state}${shape} under a pressure around it`, () => {
      const card = `Plane${state}${shape}`, { points, bulk } = patch(card), corners = shape.includes("Tria") ? 3 : 4;
      const sides = Array.from({ length: corners }, (_, c) => [c + 1, ((c + 1) % corners) + 1])
        .map(([a, b], c) => `AxisymTractionLoad;2;1;${real(PRESSURE)};;${c % 2 ? `${b};${a}` : `${a};${b}`}`);
      withModel(deck(["StaticLoadSelection;2"], [...bulk, ...sides, "SinglePointConstrList;1;123456;1",
        "SpringDofInline;9;1.;2;3"]), (model) => {
        for (const row of stressesOf(solver.run(model, "statics"))) {
          for (const name of ["oxx", "ozz"]) assert.ok(Math.abs(row[name] + PRESSURE) < 1e-6 * PRESSURE, `${name} ${row[name]}`);
          assert.ok(Math.abs(row.shear) < 1e-6 * PRESSURE, `shear ${row.shear}`);
        }
      });
    });

test("the forces of a traction that varies along the edge of a plane element", () => {
  // On the side from (0, 0) to (2, 0.2) of length L, from 10 to 40, at 90 degrees from the inward normal: along the side.
  const { bulk } = patch("PlaneStressQuad8"), length = Math.hypot(2, 0.2), thickness = 0.5;
  const text = deck(["StaticLoadSelection;2", "SinglePointConstrForceOutput;All"], [...bulk,
    "AxisymTractionLoad;2;1;10.;40.;1;2;90.", "SinglePointConstrList;1;123456;1;Through;8"]);
  withModel(text, (model) => {
    const table = solver.run(model, "statics").nodalTables.find((t) => /singlePoint/i.test(t.kind));
    const at = (id) => [0, 2].map((c) => -table.values[Array.from(table.ids).indexOf(id) * 6 + c]);
    const along = ([x, z]) => Math.abs((2 * x + 0.2 * z) / length), across = ([x, z]) => Math.abs((0.2 * x - 2 * z) / length);
    // ∫ N_i t ds of a quadratic side: L/6·t_A, L/6·t_B at its ends and L/3·(t_A + t_B) in its middle.
    for (const [id, force] of [[1, 10 / 6], [2, 40 / 6], [5, 50 / 3]]) {
      assert.ok(Math.abs(along(at(id)) - force * length * thickness) < 1e-9, `point ${id}: ${along(at(id))}`);
      assert.ok(across(at(id)) < 1e-9, `point ${id} across`);
    }
  });
});
