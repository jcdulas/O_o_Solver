// The stresses of the shells at their grid points (NodeStressOutput), their discontinuities
// (NodeStressDiscontinuityOutput, ElemStressDiscontinuityOutput) and the corner rows of the shells
// (src/output/arrays/ShellGridPointStresses, docs/grid-point-stresses.md).

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";
import { platePair } from "./condensation.mjs";

const MIXED = { elementFormulation: "MixedHybridFormulation", formulationGeometry: {} };
const GRID_REQUESTS = ["NodeStressOutput;All", "NodeStressDiscontinuityOutput;All", "ElemStressDiscontinuityOutput;All"];

// A real as a model file writes it: with a decimal point or an exponent.
function real(value) {
  const text = String(value);
  return /[.eE]/.test(text) ? text : `${text}.`;
}

function withModel(text, name, options, action) {
  oor.writeFile(`/work/grid-point-stresses-${name}.oos`, text);
  const deck = oor.readModel(`/work/grid-point-stresses-${name}.oos`, { strict: true });
  let model;
  try {
    model = solver.modelFromReader(oor, deck, options);
    return action(model);
  } finally {
    model?.delete();
    deck.delete();
  }
}

function runStatics(text, name, options, settings = {}) {
  return withModel(text, name, options, (model) => {
    const run = solver.run(model, "statics", settings);
    assert.deepEqual(run.diagnostics.filter((d) => d.severity === "error"), []);
    return run;
  });
}

const deckOf = (control, bulk, solution = 101) =>
  ["[executive]", `SolutionSequence;${solution}`, "[case]", ...control, "[model]", ...bulk, ""].join("\n");

const tableOf = (run, elementType, kind) =>
  run.elementTables.find((t) => t.elementType === elementType && t.kind === kind && t.subcase === 1);

// The rows of a table as objects: its ID, its grid point, its layer and its columns by name.
function rowsOf(run, elementType, kind) {
  const table = tableOf(run, elementType, kind);
  assert.ok(table, `a ${elementType} ${kind} table`);
  const width = table.components.length;
  return Array.from(table.ids, (id, r) => {
    const row = { id, nodeId: table.nodeIds[r], layer: table.layers[r] };
    table.components.forEach((name, c) => { row[name] = table.values[r * width + c]; });
    return row;
  });
}

const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const scaled = (a, s) => a.map((v) => v * s);
const added = (...vectors) => [0, 1, 2].map((c) => vectors.reduce((sum, v) => sum + v[c], 0));
const unit = (a) => scaled(a, 1 / Math.sqrt(dot(a, a)));

// --- 1. A uniform stress on a tilted, distorted patch ------------------------------------------------------------

// A plate in a plane that no basic axis lies in: e1 and e2 its in-plane axes, e3 its normal.
const E1 = unit([2, 1, 0.5]);
const E2 = unit(added([-1, 2, 0.3], scaled(E1, -dot([-1, 2, 0.3], E1))));
const PATCH = { nx: 3, ny: 2, cell: 0.1, thickness: 0.004, young: 7.0e10, poisson: 0.3, strain: 1.0e-4 };

// A patch of nx × ny cells of one shell card, stretched along e1 by the displacements of its outline:
// u = ε s e1 − ν ε t e2 at the point s e1 + t e2, without rotation. The interior corner points are moved off the lattice and each
// element starts from another corner, so that the axes of the rows differ from one element to the next. The
// mid-side points of the quadratic cards are in the middle of their straight edges.
function patch(card) {
  const { nx, ny, cell, thickness, young, poisson, strain } = PATCH;
  const scatter = (a, b, c) => {
    const s = Math.sin(a * 12.9898 + b * 78.233 + c * 37.719) * 43758.5453;
    return 2 * (s - Math.floor(s)) - 1;
  };
  // The points on the half-step lattice (a, b): the corners at even a and b, the mid-side points between them.
  const corner = (a, b) => {
    const isInside = a > 0 && a < 2 * nx && b > 0 && b < 2 * ny;
    return [(a / 2 + (isInside ? 0.15 * scatter(a, b, 0) : 0)) * cell, (b / 2 + (isInside ? 0.15 * scatter(a, b, 1) : 0)) * cell];
  };
  const middle = (p, q) => [(p[0] + q[0]) / 2, (p[1] + q[1]) / 2];
  const planeOf = (a, b) => {
    if (a % 2 === 0 && b % 2 === 0) return corner(a, b);
    if (b % 2 === 0) return middle(corner(a - 1, b), corner(a + 1, b));
    if (a % 2 === 0) return middle(corner(a, b - 1), corner(a, b + 1));
    return middle(corner(a - 1, b - 1), corner(a + 1, b + 1)); // on the diagonal of its cell
  };
  const isQuadratic = card === "ShellQuad8" || card === "ShellTria6";
  const isTriangle = card.startsWith("ShellTria");
  const ids = new Map();
  const bulk = [];
  const cornerIds = new Set();
  const at = (a, b) => {
    const key = `${a},${b}`;
    if (!ids.has(key)) {
      ids.set(key, ids.size + 1);
      const [s, t] = planeOf(a, b);
      bulk.push(`Node;${ids.size};;${added(scaled(E1, s), scaled(E2, t)).map(real).join(";")}`);
      const isOutline = a === 0 || a === 2 * nx || b === 0 || b === 2 * ny;
      if (isOutline) {
        const u = added(scaled(E1, strain * s), scaled(E2, -poisson * strain * t));
        u.forEach((value, c) => bulk.push(`SinglePointConstr;1;${ids.size};${c + 1};${real(value)}`));
        // The field turns nothing: the rotations of the outline are held at zero (the membrane of the drilling
        // cards reads the rotation about the normal).
        bulk.push(`SinglePointConstrList;1;456;${ids.size}`);
      }
    }
    if (a % 2 === 0 && b % 2 === 0) cornerIds.add(ids.get(key));
    return ids.get(key);
  };
  const turned = (list, by) => list.map((_, k) => list[(k + by) % list.length]);
  let element = 0;
  for (let j = 0; j < ny; ++j)
    for (let i = 0; i < nx; ++i) {
      const a = 2 * i, b = 2 * j;
      const shapes = isTriangle
        ? [[[a, b], [a + 2, b], [a + 2, b + 2]], [[a, b], [a + 2, b + 2], [a, b + 2]]]
        : [[[a, b], [a + 2, b], [a + 2, b + 2], [a, b + 2]]];
      for (const shape of shapes) {
        const corners = turned(shape, (i + j) % shape.length);
        const grids = corners.map(([p, q]) => at(p, q));
        if (isQuadratic)
          corners.forEach(([p, q], k) => {
            const [r, s] = corners[(k + 1) % corners.length];
            grids.push(at((p + r) / 2, (q + s) / 2));
          });
        bulk.push(`${card};${++element};1;${grids.join(";")}`);
      }
    }
  bulk.push(`ShellProp;1;1;${real(thickness)};1;;1`, `IsoMat;1;${real(young)};;${real(poisson)};2700.`);
  const text = deckOf(["SubcaseStart;1", "SinglePointConstrSelection;1", "DisplacementOutput;All", "StressOutput;All",
    ...GRID_REQUESTS], bulk);
  return { text, cornerIds: [...cornerIds].sort((p, q) => p - q), elementCount: element };
}

const SHELL_CARDS = ["ShellQuad4", "ShellTria3", "ShellQuad4Drilling", "ShellTria3Drilling", "ShellQuad8", "ShellTria6"];

for (const formulation of ["ClassicFormulation", "MixedHybridFormulation"])
  for (const card of SHELL_CARDS)
    test(`the grid point stresses of ${card} in ${formulation} are the uniform stress of a tilted patch in the basic system`, () => {
      const model = patch(card);
      const run = runStatics(model.text, `patch-${card}`, formulation === "MixedHybridFormulation" ? MIXED : {});
      const stress = PATCH.young * PATCH.strain;
      // σ e1 ⊗ e1: oxx, oyy, ozz, txy, tyz, txz
      const expected = [E1[0] * E1[0], E1[1] * E1[1], E1[2] * E1[2], E1[0] * E1[1], E1[1] * E1[2], E1[0] * E1[2]]
        .map((v) => v * stress);
      const rows = rowsOf(run, "ShellGridPoints", "stress");
      assert.deepEqual([...new Set(rows.map((row) => row.id))], model.cornerIds, "one sector at every corner grid point");
      assert.equal(rows.length, 2 * model.cornerIds.length, "two fibres per grid point");
      for (const row of rows) {
        const where = `grid point ${row.id}, fibre ${row.layer}`;
        assert.equal(row.nodeId, row.id);
        assert.ok(row.elements >= 1 && row.sector >= 1 && row.sector <= model.elementCount, where);
        assert.ok(Math.abs(row.fiberDistance - (row.layer === 1 ? -1 : 1) * PATCH.thickness / 2) < 1e-12, where);
        [row.oxx, row.oyy, row.ozz, row.txy, row.tyz, row.txz].forEach((value, k) =>
          assert.ok(Math.abs(value - expected[k]) < 1e-6 * stress, `${where}, component ${k}: ${value}, expected ${expected[k]}`));
        assert.ok(Math.abs(row.major - stress) < 1e-6 * stress && Math.abs(row.minor) < 1e-6 * stress, `${where}: principal values`);
        assert.ok(Math.abs(row.vonMises - stress) < 1e-6 * stress, `${where}: von Mises ${row.vonMises}`);
      }
      for (const row of rowsOf(run, "ShellGridPoints", "stressDiscontinuity"))
        assert.ok(row.vonMises < 1e-6 * stress && row.relative < 1e-6, `grid point ${row.id}: discontinuity ${row.vonMises}`);
      const elements = rowsOf(run, card, "stressDiscontinuity");
      assert.equal(elements.length, 2 * model.elementCount, "two fibres per element");
      for (const row of elements) {
        assert.equal(row.nodeId, 0);
        assert.ok(row.vonMises < 1e-6 * stress && row.relative < 1e-6, `element ${row.id}: discontinuity ${row.vonMises}`);
      }
      assert.equal(run.diagnostics.filter((d) => d.code === "stress-discontinuity").length, 0);
    });

// --- 2. The sectors ----------------------------------------------------------------------------------------------

// A skin of 4 × 2 unit quadrilaterals in the plane z = 0, the two left columns of property 1 and the two right ones of
// property 2 (thicker), with a web of two quadrilaterals (property 3) standing on the line y = 1 from x = 0 to x = 2.
// Skin elements 1 to 8 (row by row), web elements 9 and 10. Clamped on x = 0, loaded across at the far corners.
function stiffenedSkin({ control = GRID_REQUESTS, foldDegrees = null } = {}) {
  const id = (i, j) => j * 5 + i + 1; // skin grid points 1..15
  const top = (i) => 16 + i;          // web grid points above (i, 1), i = 0..2
  const bulk = [];
  for (let j = 0; j <= 2; ++j) for (let i = 0; i <= 4; ++i) bulk.push(`Node;${id(i, j)};;${i}.;${j}.;0.`);
  for (let i = 0; i <= 2; ++i) bulk.push(`Node;${top(i)};;${i}.;1.;0.5`);
  let element = 0;
  for (let j = 0; j < 2; ++j)
    for (let i = 0; i < 4; ++i)
      bulk.push(`ShellQuad4;${++element};${i < 2 ? 1 : 2};${id(i, j)};${id(i + 1, j)};${id(i + 1, j + 1)};${id(i, j + 1)}`);
  for (let i = 0; i < 2; ++i) bulk.push(`ShellQuad4;${++element};3;${id(i, 1)};${id(i + 1, 1)};${top(i + 1)};${top(i)}`);
  bulk.push("ShellProp;1;1;0.02;1;;1", "ShellProp;2;1;0.04;1;;1", "ShellProp;3;1;0.02;1;;1", "IsoMat;1;7.E10;;0.3;2700.");
  for (let j = 0; j <= 2; ++j) bulk.push(`SinglePointConstrList;1;123456;${id(0, j)}`);
  bulk.push(`SinglePointConstrList;1;123456;${top(0)}`, `PointForceLoad;2;${id(4, 0)};;100.;0.;0.;1.`,
    `PointForceLoad;2;${id(4, 2)};;50.;1.;0.;0.`);
  if (foldDegrees !== null) bulk.push(`Parameter;ShellNormalAngle;${real(foldDegrees)}`);
  return { id, top, text: deckOf(["SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2",
    "DisplacementOutput;All", "StressOutput;All", ...control], bulk) };
}

// The sectors of a grid point as [lowest element ID, number of elements], from the rows of fibre 1.
const sectorsAt = (rows, gridId) =>
  rows.filter((row) => row.id === gridId && row.layer === 1).map((row) => [row.sector, row.elements]);

for (const formulation of ["ClassicFormulation", "MixedHybridFormulation"])
  test(`the shells around a grid point of ${formulation} are cut into sectors at a junction, a property change and the outline`, () => {
    const model = stiffenedSkin();
    const run = runStatics(model.text, "sectors", formulation === "MixedHybridFormulation" ? MIXED : {});
    const rows = rowsOf(run, "ShellGridPoints", "stress");
    // a corner of the skin: one element
    assert.deepEqual(sectorsAt(rows, model.id(4, 0)), [[4, 1]]);
    // inside the thicker half: the four elements around it
    assert.deepEqual(sectorsAt(rows, model.id(3, 1)), [[3, 4]]);
    // on the line of the web: the skin on each side, and the web
    assert.deepEqual(sectorsAt(rows, model.id(1, 1)), [[1, 2], [5, 2], [9, 2]]);
    // at the end of the web on the line where the property changes: the two thin elements apart (the web between
    // them), the two thick ones together, the last element of the web
    assert.deepEqual(sectorsAt(rows, model.id(2, 1)), [[2, 1], [3, 2], [6, 1], [10, 1]]);
    // on the line where the property changes, away from the web
    assert.deepEqual(sectorsAt(rows, model.id(2, 0)), [[2, 1], [3, 1]]);
    // the top of the web
    assert.deepEqual(sectorsAt(rows, model.top(1)), [[9, 2]]);
    // every row of fibre 1 has its row of fibre 2, and the discontinuity table has the same rows
    assert.equal(rows.filter((row) => row.layer === 2).length, rows.length / 2);
    const discontinuities = rowsOf(run, "ShellGridPoints", "stressDiscontinuity");
    assert.deepEqual(discontinuities.map((row) => [row.id, row.layer, row.sector, row.elements]),
      rows.map((row) => [row.id, row.layer, row.sector, row.elements]));
    // a sector of one element has no discontinuity
    for (const row of discontinuities.filter((row) => row.elements === 1))
      assert.ok(row.vonMises === 0 && row.relative === 0, `grid point ${row.id}, sector ${row.sector}`);
    // one row per element and fibre
    assert.deepEqual(rowsOf(run, "ShellQuad4", "stressDiscontinuity").map((row) => [row.id, row.layer]),
      Array.from({ length: 20 }, (_, k) => [Math.floor(k / 2) + 1, (k % 2) + 1]));
  });

test("the requests of the grid point stresses take the grid points and the elements of their sets", () => {
  const model = stiffenedSkin({ control: ["SetDefinition;10;7;12", "SetDefinition;11;3;9", "NodeStressOutput;10",
    "ElemStressDiscontinuityOutput;11"] });
  const run = runStatics(model.text, "sets", {});
  assert.deepEqual([...new Set(rowsOf(run, "ShellGridPoints", "stress").map((row) => row.id))], [7, 12]);
  assert.deepEqual([...new Set(rowsOf(run, "ShellQuad4", "stressDiscontinuity").map((row) => row.id))], [3, 9]);
  assert.equal(tableOf(run, "ShellGridPoints", "stressDiscontinuity"), undefined, "a table that is not asked for");
  // nothing without a request
  const plain = runStatics(stiffenedSkin({ control: [] }).text, "no-request", {});
  assert.equal(plain.elementTables.filter((t) => t.elementType === "ShellGridPoints").length, 0);
  assert.equal(plain.elementTables.filter((t) => t.kind === "stressDiscontinuity").length, 0);
});

// Two plates of two quadrilaterals each that meet along the line x = 1 at the given angle (0: one plane).
function foldedPlates(degrees, parameter = null) {
  const c = Math.cos((degrees * Math.PI) / 180), s = Math.sin((degrees * Math.PI) / 180);
  const bulk = [];
  // grid points 1-3 on x = 0, 4-6 on the fold x = 1, 7-9 at the far edge of the second plate
  for (let j = 0; j <= 2; ++j) bulk.push(`Node;${j + 1};;0.;${j}.;0.`, `Node;${j + 4};;1.;${j}.;0.`,
    `Node;${j + 7};;${real(1 + c)};${j}.;${real(s)}`);
  for (let j = 0; j < 2; ++j)
    bulk.push(`ShellQuad4;${j + 1};1;${j + 1};${j + 4};${j + 5};${j + 2}`, `ShellQuad4;${j + 3};1;${j + 4};${j + 7};${j + 8};${j + 5}`);
  bulk.push("ShellProp;1;1;0.02;1;;1", "IsoMat;1;7.E10;;0.3;2700.", "SinglePointConstrList;1;123456;1;2;3",
    "PointForceLoad;2;8;;100.;0.;0.;1.");
  if (parameter !== null) bulk.push(`Parameter;ShellNormalAngle;${real(parameter)}`);
  return deckOf(["SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2", "StressOutput;All",
    "NodeStressOutput;All"], bulk);
}

test("a fold above the angle of the model separates the sectors of ClassicFormulation, a fold below it does not", () => {
  const sectorsOf = (degrees, parameter) =>
    sectorsAt(rowsOf(runStatics(foldedPlates(degrees, parameter), "fold", {}), "ShellGridPoints", "stress"), 5);
  assert.deepEqual(sectorsOf(0, null), [[1, 4]], "one plane");
  assert.deepEqual(sectorsOf(10, null), [[1, 4]], "10 degrees, within the 20 degrees of the model");
  assert.deepEqual(sectorsOf(30, null), [[1, 2], [3, 2]], "30 degrees");
  assert.deepEqual(sectorsOf(30, 45), [[1, 4]], "30 degrees within a model angle of 45");
  assert.deepEqual(sectorsOf(10, 5), [[1, 2], [3, 2]], "10 degrees above a model angle of 5");
});

test("the edges MixedHybridFormulation reads sharp separate the sectors, whatever their angle", () => {
  const sectorsOf = (degrees, geometry) =>
    sectorsAt(rowsOf(runStatics(foldedPlates(degrees), "fold-mixed",
      { elementFormulation: "MixedHybridFormulation", formulationGeometry: geometry }), "ShellGridPoints", "stress"), 5);
  assert.deepEqual(sectorsOf(30, {}), [[1, 2], [3, 2]], "a fold of 30 degrees, sharp by the angle of the model");
  assert.deepEqual(sectorsOf(0, {}), [[1, 4]], "one plane");
  assert.deepEqual(sectorsOf(0, { sharpEdges: [[4, 5], [5, 6]] }), [[1, 2], [3, 2]], "one plane, declared sharp");
});

// --- 3. A curved surface -----------------------------------------------------------------------------------------

// A ring of `around` quadrilaterals (radius R, length one element) under an internal pressure, free to breathe: the
// hoop stress p R / t everywhere, along the tangent of the circle at each grid point. The ShellQuad4 of
// MixedHybridFormulation and the ShellQuad8 of ClassicFormulation follow the circle (the axes of their rows are those
// of the tangent plane at each corner); the ShellQuad4 of ClassicFormulation are flat facets, 15 degrees apart.
for (const [card, formulation, tolerance] of [["ShellQuad4", "MixedHybridFormulation", 0.02],
  ["ShellQuad8", "ClassicFormulation", 0.02], ["ShellQuad4", "ClassicFormulation", 0.05]])
  test(`the grid point stresses of a ring of ${card} of ${formulation} under pressure are the hoop stress along its tangent`, () => {
    const around = 24, radius = 1.0, length = 0.25, thickness = 0.01, pressure = 1.0e5;
    // the points on the half-step lattice (k, j): k around (0 to 2 around − 1), j along the axis (0, 1, 2)
    const ids = new Map();
    const bulk = [];
    const cornerAngles = new Map();
    const at = (k, j) => {
      const key = `${((k % (2 * around)) + 2 * around) % (2 * around)},${j}`;
      if (!ids.has(key)) {
        ids.set(key, ids.size + 1);
        const angle = (Math.PI * (k % (2 * around))) / around;
        bulk.push(`Node;${ids.size};;${real(radius * Math.cos(angle))};${real(radius * Math.sin(angle))};${real((j * length) / 2)}`);
        if (k % 2 === 0 && j % 2 === 0) cornerAngles.set(ids.size, angle);
      }
      return ids.get(key);
    };
    // the normal of each element points outwards
    for (let e = 0; e < around; ++e) {
      const k = 2 * e;
      const grids = [at(k, 0), at(k + 2, 0), at(k + 2, 2), at(k, 2)];
      if (card === "ShellQuad8") grids.push(at(k + 1, 0), at(k + 2, 1), at(k + 1, 2), at(k, 1));
      bulk.push(`${card};${e + 1};1;${grids.join(";")}`);
    }
    bulk.push(`ShellProp;1;1;${real(thickness)};1;;1`, "IsoMat;1;7.E10;;0.3;2700.",
      `ShellPressureLoad;2;${real(pressure)};1;Through;${around}`,
      // the rigid motions: one end ring held along the axis, three of its points held around it
      ...Array.from({ length: around }, (_, e) => `SinglePointConstrList;1;3;${at(2 * e, 0)}`),
      `SinglePointConstrList;1;2;${at(0, 0)}`, `SinglePointConstrList;1;2;${at(around, 0)}`,
      `SinglePointConstrList;1;1;${at(around / 2, 0)}`);
    const text = deckOf(["SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2", "StressOutput;All",
      "NodeStressOutput;All", "NodeStressDiscontinuityOutput;All"], bulk);
    const run = runStatics(text, "ring", formulation === "MixedHybridFormulation" ? MIXED : {});
    const hoop = (pressure * radius) / thickness;
    const rows = rowsOf(run, "ShellGridPoints", "stress");
    assert.equal(rows.length, 2 * 2 * around, "one sector at each corner grid point: the surface is smooth");
    for (const row of rows) {
      const angle = cornerAngles.get(row.id);
      const tangent = [-Math.sin(angle), Math.cos(angle), 0];
      const expected = [tangent[0] * tangent[0], tangent[1] * tangent[1], 0, tangent[0] * tangent[1], 0, 0].map((v) => v * hoop);
      [row.oxx, row.oyy, row.ozz, row.txy, row.tyz, row.txz].forEach((value, k) =>
        assert.ok(Math.abs(value - expected[k]) < tolerance * hoop,
          `grid point ${row.id}, fibre ${row.layer}, component ${k}: ${value}, expected ${expected[k]}`));
      assert.ok(Math.abs(row.vonMises - hoop) < tolerance * hoop, `grid point ${row.id}: von Mises ${row.vonMises}, expected ${hoop}`);
      assert.equal(row.elements, 2);
    }
    for (const row of rowsOf(run, "ShellGridPoints", "stressDiscontinuity"))
      assert.ok(row.relative < tolerance, `grid point ${row.id}: relative discontinuity ${row.relative}`);
  });

// --- 4. The corner rows ------------------------------------------------------------------------------------------

// A clamped strip of four quadrilaterals under a tip force, with the given stress request.
function strip(stressRequest) {
  const bulk = [];
  for (let i = 0; i <= 4; ++i) bulk.push(`Node;${i + 1};;${i}.;0.;0.`, `Node;${i + 6};;${i}.;1.;0.`);
  for (let i = 0; i < 4; ++i) bulk.push(`ShellQuad4;${i + 1};1;${i + 1};${i + 2};${i + 7};${i + 6}`);
  bulk.push("ShellProp;1;1;0.05;1;;1", "IsoMat;1;7.E10;;0.3;2700.", "SinglePointConstrList;1;123456;1;6",
    "PointForceLoad;2;5;;100.;0.;0.;1.", "PointForceLoad;2;10;;100.;0.;0.;1.");
  return deckOf(["SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2", "DisplacementOutput;All",
    stressRequest, "ElemForceOutput;All"], bulk);
}

// Whether the tables of a run have corner rows of the shells: [stress, forces].
const hasCornerRows = (run) => ["stress", "forces"].map((kind) => rowsOf(run, "ShellQuad4", kind).some((row) => row.nodeId !== 0));

test("the shells of MixedHybridFormulation write their corner rows unless the centre is asked; those of ClassicFormulation their centre unless the corners are", () => {
  const classic = (request, settings) => hasCornerRows(runStatics(strip(request), "corners", {}, settings));
  const mixed = (request, settings) => hasCornerRows(runStatics(strip(request), "corners", MIXED, settings));
  // the requests decide
  assert.deepEqual(classic("StressOutput;All"), [false, false]);
  assert.deepEqual(classic("StressOutput;All;CornerResults"), [true, true]);
  assert.deepEqual(mixed("StressOutput;All"), [true, true]);
  assert.deepEqual(mixed("StressOutput;All;CenterOnly"), [false, false]);
  assert.deepEqual(mixed("StressOutput;All;CornerResults"), [true, true]);
  // the setting of the run has the last word
  assert.deepEqual(classic("StressOutput;All", { cornerResults: true }), [true, true]);
  assert.deepEqual(classic("StressOutput;All;CornerResults", { cornerResults: false }), [false, false]);
  assert.deepEqual(mixed("StressOutput;All", { cornerResults: false }), [false, false]);
  assert.deepEqual(mixed("StressOutput;All;CenterOnly", { cornerResults: true }), [true, true]);
  // five places of two fibres per element with the corners, one without
  const rows = (run) => rowsOf(run, "ShellQuad4", "stress").length;
  assert.equal(rows(runStatics(strip("StressOutput;All"), "corners", MIXED)), 4 * 5 * 2);
  assert.equal(rows(runStatics(strip("StressOutput;All"), "corners", {})), 4 * 2);
});

// --- 5. The note of the run and the paths ------------------------------------------------------------------------

test("a run names the grid points where the stresses of the shells disagree", () => {
  // the coarse skin of ClassicFormulation under its two corner forces
  const run = runStatics(stiffenedSkin().text, "note", {});
  const notes = run.diagnostics.filter((d) => d.code === "stress-discontinuity");
  assert.equal(notes.length, 1, JSON.stringify(run.diagnostics.map((d) => d.code)));
  assert.equal(notes[0].severity, "information");
  assert.match(notes[0].message ?? notes[0].text,
    /^at \d+ grid points? the stresses of the shells around the point differ by more than 20 % of the largest of them \(the largest differences at \d+ \(\d+ % in subcase 1\)/);
  // no note without the table of the discontinuities
  const silent = runStatics(stiffenedSkin({ control: ["NodeStressOutput;All"] }).text, "note-silent", {});
  assert.equal(silent.diagnostics.filter((d) => d.code === "stress-discontinuity").length, 0);
});

test("the full path streamed says that it gives no grid point stress", () => {
  const run = runStatics(stiffenedSkin().text, "streamed", {}, { streamed: true });
  assert.equal(run.elementTables.filter((t) => t.elementType === "ShellGridPoints").length, 0);
  assert.equal(run.elementTables.filter((t) => t.kind === "stressDiscontinuity").length, 0);
  const warnings = run.diagnostics.filter((d) => d.code === "streamed-output-not-produced");
  assert.ok(warnings.some((d) => /NodeStressOutput/.test(d.message ?? d.text)), JSON.stringify(warnings));
});

test("normal modes give the grid point stresses of each mode", () => {
  const text = stiffenedSkin().text.replace("SolutionSequence;101", "SolutionSequence;103")
    .replace("StaticLoadSelection;2", "EigenMethodSelection;3").replace("IsoMat;1;", "LanczosEigenMethod;3;;;2\nIsoMat;1;");
  const run = withModel(text, "modes", {}, (model) => solver.run(model, "modes"));
  assert.deepEqual(run.diagnostics.filter((d) => d.severity === "error"), []);
  const tables = run.elementTables.filter((t) => t.elementType === "ShellGridPoints" && t.kind === "stress");
  assert.equal(tables.length, 2, "one table per mode");
  assert.deepEqual(tables.map((t) => t.analysis), ["modes", "modes"]);
  assert.ok(tables.every((t) => t.ids.length === tables[0].ids.length && t.ids.length > 0));
});

test("the condensed path that recovers every unit gives the grid point stresses of the full path", () => {
  // two plates joined by springs (a card without property beside the shells), each plate a unit
  const text = platePair("springs").replace("StressOutput;All", ["StressOutput;All", ...GRID_REQUESTS].join("\n"));
  withModel(text, "condensed", { condensation: true }, (model) => {
    const full = solver.run(model, "statics");
    const condensed = solver.run(model, "statics", { condensation: "all" });
    assert.deepEqual(condensed.condensation.condensedUnits, [1, 2]);
    for (const kind of ["stress", "stressDiscontinuity"]) {
      const expected = full.elementTables.filter((t) => t.elementType === "ShellGridPoints" && t.kind === kind);
      const actual = condensed.elementTables.filter((t) => t.elementType === "ShellGridPoints" && t.kind === kind);
      assert.equal(expected.length, 2, `a ${kind} table per subcase`);
      assert.equal(actual.length, 2);
      expected.forEach((table, k) => {
        assert.deepEqual(Array.from(actual[k].ids), Array.from(table.ids));
        const scale = Math.max(...Array.from(table.values, Math.abs));
        table.values.forEach((value, i) =>
          assert.ok(Math.abs(actual[k].values[i] - value) <= 1e-7 * scale, `${kind}, value ${i}: ${actual[k].values[i]}, expected ${value}`));
      });
    }
  });
});
