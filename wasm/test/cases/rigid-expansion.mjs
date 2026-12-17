// The thermal expansion of the rigid elements on every path: a structure of one expansion coefficient, rigid elements
// included, grows freely (every point by α·ΔT·x from its support, no stress); held, the condensed path gives the
// results of the full path.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";
import { real } from "../helpers/static-models.mjs";

const FORMULATIONS = ["ClassicFormulation", "MixedHybridFormulation"];
const ALPHA = 2e-5, RISE = 100;
// The largest factor of a unit: about twenty units in each formulation.
const UNIT_BYTES = { ClassicFormulation: 60000, MixedHybridFormulation: 1e6 };

// A plate of nx × ny ShellQuad4 of side 10 in the plane XY: a star of rigid arms inside it (points 5-ring around a hub
// of its own), a chain of two rigid bars from its corner, whose end carries a spring, an interpolation on its far edge.
// `isHeld`: clamped along x = 0, and the springs press on the chain; otherwise held isostatically at the origin.
const NX = 12, NY = 6, SIDE = 10;
const node = (i, j) => 1 + i + (NX + 1) * j;
const HUB = 500, CHAIN = [501, 502], REFERENCE = 503, EXTRA = 504;
const POINTS = new Map();
for (let j = 0; j <= NY; ++j) for (let i = 0; i <= NX; ++i) POINTS.set(node(i, j), [SIDE * i, SIDE * j, 0]);
POINTS.set(HUB, [35, 30, 8]).set(CHAIN[0], [130, 70, 5]).set(CHAIN[1], [150, 60, 0]).set(REFERENCE, [125, 30, 4])
  .set(EXTRA, [160, 60, 0]);
function deck(formulation, isHeld) {
  const tail = `;${ALPHA};20.`;
  const bulk = [`IsoMat;1;70000.;;0.3;2.7e-9;${ALPHA};20.`, "ShellProp;1;1;2.;1;;1", "DefaultTemperatureLoad;3;120.",
    "Parameter;AutoSpc;Yes", `Parameter;ElementFormulation;${formulation}`, "Parameter;GeometryDeclarations;Given",
    ...(formulation === "ClassicFormulation" ? [] : ["Parameter;MixedHybridDegree;2"])];
  for (const [id, x] of POINTS) bulk.push(`Node;${id};;${x.map(real).join(";")}`);
  for (let j = 0; j < NY; ++j)
    for (let i = 0; i < NX; ++i)
      bulk.push(`ShellQuad4;${1 + i + NX * j};1;${node(i, j)};${node(i + 1, j)};${node(i + 1, j + 1)};${node(i, j + 1)}`);
  bulk.push(`RigidBodyStar;900;${HUB};123;${[node(3, 2), node(4, 2), node(4, 4), node(3, 4)].join(";")}${tail}`,
    `SinglePointConstrList;1;456;${HUB}`,
    `RigidBar;901;${node(NX, NY)};${CHAIN[0]};123456;;;123456${tail}`,
    `RigidBar;902;${CHAIN[0]};${CHAIN[1]};123456;;;123456${tail}`,
    `RigidInterpolation;903;${REFERENCE};123456;1;1.;123;4;${node(NX - 2, 3)};${node(NX, 1)};${node(NX, 3)};${node(NX, 5)};ThermalExpansion${tail}`,
    // A relation of the subcase on a point that a rigid element moves.
    `MultiPointConstr;7;${EXTRA};1;1.;${CHAIN[1]};1;-1.`, `SinglePointConstrList;1;23456;${EXTRA}`);
  if (isHeld) {
    bulk.push(`SinglePointConstrList;1;123456;${Array.from({ length: NY + 1 }, (_, j) => node(0, j)).join(";")}`,
      `SpringDofInline;990;5000.;${CHAIN[1]};2`, `SpringDofInline;991;8000.;${EXTRA};1`,
      `SpringDofInline;992;300.;${REFERENCE};3`, `PointForceLoad;4;${REFERENCE};;10.;0.3;0.;1.`);
  } else bulk.push(`SinglePointConstrList;1;123;${node(0, 0)}`, `SinglePointConstrList;1;23;${node(NX, 0)}`,
    `SinglePointConstrList;1;3;${node(0, NY)}`);
  return ["[executive]", "SolutionSequence;101", "[case]", "SinglePointConstrSelection;1", "DisplacementOutput;All",
    "SinglePointConstrForceOutput;All", "MultiPointConstrForceOutput;All", "StressOutput;All", "NodeForceOutput;All",
    "SubcaseStart;1", "TemperatureSelection;3;TemperatureLoadPart", "MultiPointConstrSelection;7",
    "SubcaseStart;2", "TemperatureSelection;3;TemperatureLoadPart",
    ...(isHeld ? ["StaticLoadSelection;4"] : []), "[model]", ...bulk, ""].join("\n");
}
function withUnits(text, maxUnitBytes, action) {
  oor.writeFile("/work/rigid-expansion.oos", text);
  const read = oor.readModel("/work/rigid-expansion.oos", { strict: true });
  const model = solver.modelFromReader(oor, read, { condensation: { units: "automatic", maxUnitBytes } });
  try { return action(model); } finally { model.delete(); read.delete(); }
}
const CONDENSED = ["speed", "low_memory"].map((memoryMode) => ({ condensation: { units: "all", memoryMode } }));

// The largest difference between two runs in the tables of a kind, over their largest value.
function difference(full, other, list, kind) {
  let largest = 0, apart = 0;
  for (const table of full[list].filter((t) => t.kind === kind)) {
    const same = other[list].find((t) => t.kind === kind && t.subcase === table.subcase &&
      (t.elementType ?? "") === (table.elementType ?? ""));
    assert.ok(same, `${kind} of subcase ${table.subcase}`);
    table.values.forEach((value, k) => {
      if (/angle/i.test(table.components[k % table.components.length])) return;
      largest = Math.max(largest, Math.abs(value));
      apart = Math.max(apart, Math.abs(value - same.values[k]));
    });
  }
  assert.ok(largest > 0, `${kind} are given`);
  return apart / largest;
}

const same = (full, run, options) => {
  assert.ok(run.condensation.condensedUnits.length > 1, "several units");
  for (const [list, kind] of [["nodalTables", "displacements"], ["nodalTables", "singlePointConstrForces"],
    ["nodalTables", "multiPointConstrForces"], ["elementTables", "stress"]]) {
    const apart = difference(full, run, list, kind);
    assert.ok(apart < 1e-8, `${JSON.stringify(options)}: ${kind} ${apart}`);
  }
};

for (const formulation of FORMULATIONS)
  for (const options of [{}, ...CONDENSED]) {
    const path = options.condensation ? `condensed, ${options.condensation.memoryMode}` : "on the full path";
    test(`${formulation}: a free plate and its rigid elements expand together, ${path}`, () =>
      withUnits(deck(formulation, false), UNIT_BYTES[formulation], (model) => {
        const run = solver.run(model, "statics", options);
        if (options.condensation) assert.ok(run.condensation.condensedUnits.length > 1, "several units");
        for (const table of run.nodalTables.filter((t) => t.kind === "displacements"))
          table.ids.forEach((id, row) => POINTS.get(id).forEach((x, c) => {
            if (id === EXTRA) return;
            const error = Math.abs(table.values[6 * row + c] - ALPHA * RISE * x);
            assert.ok(error < 1e-9, `point ${id}, ${c + 1}: ${error} off`);
          }));
      }));
    if (options.condensation)
      test(`${formulation}: the growth of rigid elements held by a structure, ${path}`, () =>
        withUnits(deck(formulation, true), UNIT_BYTES[formulation], (model) =>
          same(solver.run(model, "statics"), solver.run(model, "statics", options), options)));
  }

test("the growth of rigid elements when most units are not recovered", () => {
  // Outputs on a few grid points: the units that a rigid element moves are recovered, the others are not.
  const asked = [node(0, 0), node(NX, NY), node(NX, 1), CHAIN[1], REFERENCE];
  const text = deck("ClassicFormulation", true).replace("[case]", `[case]\nSetDefinition;9;${asked.join(";")}`)
    .replace(/^(Displacement|SinglePointConstrForce|MultiPointConstrForce|NodeForce)Output;All$/gm, "$1Output;9")
    .replace("StressOutput;All\n", "");
  withUnits(text, UNIT_BYTES.ClassicFormulation, (model) => {
    const full = solver.run(model, "statics"), options = CONDENSED[0], run = solver.run(model, "statics", options);
    for (const kind of ["displacements", "singlePointConstrForces", "multiPointConstrForces"]) {
      const apart = difference(full, run, "nodalTables", kind);
      assert.ok(apart < 1e-8, `${kind} ${apart}`);
    }
  });
});

// The derivatives of a design point against differences of whole analyses: the thickness and the position of a grid
// point of the plate, on displacements of the points that the rigid elements move and on a stress.
// A smaller plate: three rods from a held line of points to a star that a pair of shells carries.
function designedPlate(formulation, { moved = 3 } = {}) {
  const tail = ";2.e-4;20.";
  return ["[executive]", "SolutionSequence;101", "[case]", "SinglePointConstrSelection;1", "SubcaseStart;1",
    "TemperatureSelection;3;TemperatureLoadPart", "StaticLoadSelection;4", "[model]",
    "Node;1;;0.;0.;0.", "Node;2;;10.;0.;0.", "Node;3;;20.;0.;0.", "Node;4;;0.;10.;0.", "Node;5;;10.;11.;0.",
    "Node;6;;20.;10.;0.", "Node;7;;14.;5.;6.", "Node;8;;25.;5.;9.", "Node;9;;25.;5.;30.", "Node;10;;40.;5.;9.",
    "ShellQuad4;1;1;1;2;5;4", "ShellQuad4;2;1;2;3;6;5", "ShellProp;1;1;2.;1;;1", "IsoMat;1;70000.;;0.3;0.;2.e-5;20.",
    `RigidBodyStar;900;7;123;2;3;6${tail}`, `RigidBar;901;7;8;123456;;;123456${tail}`, "Rod2;10;2;8;9", "Rod2;11;2;8;10",
    "RodProp;2;1;0.5", "SinglePointConstrList;1;123456;1;4;9;10", "DefaultTemperatureLoad;3;120.",
    "PointForceLoad;4;8;;5.;0.;1.;0.3", `Parameter;ElementFormulation;${formulation}`,
    "Parameter;GeometryDeclarations;Given", "DesignVar;1;T;2.;0.5;5.", "DesignVar;2;X;0.;-2.;2.", "DesignVar;3;A;0.5;0.1;2.",
    "DesignPropRelationLinear;1;ShellProp;1;thickness;;;;1;1.", "DesignPropRelationLinear;2;RodProp;2;area;;;;3;1.",
    `DesignNodeMove;2;${moved};0;1.;1.;0.5;0.`, "DesignRespStructural;10;BAR;Displacement;;;3;;8",
    "DesignRespStructural;11;PLATE;Displacement;;;1;;5", "DesignRespStructural;12;EDGE;Displacement;;;3;;3", ""].join("\n");
}
function withDesign(text, parts, action) {
  oor.writeFile("/work/rigid-expansion.oos", text);
  const read = oor.readModel("/work/rigid-expansion.oos", { strict: true });
  const problem = solver.optimizationFromReader(oor, read, parts, { analyses: { statics: [1] } });
  try { return action(problem); } finally { problem.delete(); read.delete(); }
}
const gradientsOf = (problem, options) => {
  const point = problem.evaluate([1.7, 0.4, 0.6]);
  try { return point.gradients(options).responses.map((response) => [...response.values]); } finally { point.delete(); }
};
for (const formulation of FORMULATIONS)
  test(`${formulation}: the derivatives of a design whose rigid elements expand`, () =>
    withDesign(designedPlate(formulation, { moved: 5 }), {}, (problem) => {
      const found = gradientsOf(problem), expected = gradientsOf(problem, { method: "finiteDifference" });
      found.forEach((row, r) => row.forEach((value, k) => {
        const scale = Math.max(...expected[r].map(Math.abs));
        assert.ok(scale > 0 && Math.abs(value - expected[r][k]) < 2e-5 * scale, `${r}, ${k}: ${value}, ${expected[r][k]}`);
      }));
    }));

test("what a design does not take of rigid elements that expand is refused", () => {
  // The compliance: the displacements are not those of the loads alone.
  withDesign(designedPlate("ClassicFormulation", { moved: 5 }),
    { responses: [{ id: 13, label: "C", type: "Compliance" }] }, (problem) => assert.throws(() => problem.evaluate([2, 0, 0.5]), /rigid elements that expand/));
  // An interpolation whose arms a shape changes.
  const text = designedPlate("ClassicFormulation").replace("RigidBodyStar;900;7;123;2;3;6;",
    "RigidInterpolation;900;7;123456;1;1.;123;4;2;3;5;6;ThermalExpansion;");
  withDesign(text, {}, (problem) =>
    assert.throws(() => gradientsOf(problem), /thermal expansion with the length of its arms/));
});
