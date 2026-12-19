// The offset of the shells of a curved surface.
//
// The nodes of a shell offset by d are its grid points moved by d along the normals they share with the neighbouring
// shells: x_i + d n_i, and u_i + θ_i × d n_i. On a cylinder of radius R these are the grid points of the cylinder of
// radius R + d, meshed the same way. With the mass and the loads on the offset (OffsetDefinition ElemOffsetZ), the two
// models are then one, written in other unknowns: K = Tᵀ K' T, M = Tᵀ M' T, and their eigenvalues are the same to the
// rounding. This holds whatever the size of the elements, and nothing in it is an approximation of the shell. The normals
// of the surface are given (ShellNormal): those averaged from the elements lean at a free edge, and where the triangles
// around a grid point are not laid out evenly.
//
// With an offset along the normal of each element instead, the elements that meet at a grid point turn by the rotation
// about its normal, which shears their membranes: the first frequency of such a cylinder was 12 % too low for d = R/50,
// on any mesh, and the drilling stabilisation alone held that rotation.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";
import { real } from "../helpers/static-models.mjs";

const RADIUS = 100, LENGTH = 60, THICKNESS = 1, OFFSET = -2;
const YOUNG = 70000, NU = 0.3, DENSITY = 2.7e-9, EXPANSION = 2e-5, RISE = 50;
const AROUND = 24, ALONG = 3; // cells: 15 degrees each (30 for the quadratic shells), which share their normals

// A quarter of a cylinder of `radius` along Z, clamped at z = 0: one quadrilateral or two triangles per cell, each
// written from its corner `start` (0: the first corner of the cell). `twist` turns the section at the far end by
// that angle about Z: the cells then lie along helices, and a quadrilateral of four grid points is warped.
function cylinder(card, { radius, offset = 0, held = true, laminate = false, normals = true, start = 0, twist = 0,
  extra = [] }) {
  const isQuad = card.startsWith("ShellQuad"), isQuadratic = /[86]$/.test(card), step = isQuadratic ? 2 : 1;
  const around = (isQuadratic ? AROUND / 2 : AROUND) / 4, along = isQuadratic ? 2 : ALONG;
  const ids = new Map(), records = [...extra];
  const node = (i, j) => {
    const key = `${i},${j}`;
    if (!ids.has(key)) {
      const angle = (Math.PI / 2) * (i / (around * step)) + twist * (j / (along * step));
      ids.set(key, ids.size + 1);
      records.push(`Node;${ids.size};;${[radius * Math.cos(angle), radius * Math.sin(angle),
        (LENGTH * j) / (along * step)].map(real).join(";")}`);
      if (normals) records.push(`ShellNormal;${ids.size};0;${real(Math.cos(angle))};${real(Math.sin(angle))};0.`);
      if (held && j === 0) records.push(`SinglePointConstrList;1;123456;${ids.size}`);
    }
    return ids.get(key);
  };
  // The offset follows the material angle and its system, after the corner thicknesses of a ShellQuad8.
  const tail = offset === 0 ? "" : `${card === "ShellQuad8" ? ";;;;" : ""};;;${real(offset)}`;
  let element = 0;
  const add = (grids) => {
    // A quadratic shell writes its corners, then its mid-side grid points.
    records.push(`${card};${++element};1;${grids.join(";")}${tail}`);
  };
  for (let j = 0; j < along; ++j)
    for (let i = 0; i < around; ++i) {
      const [a, b, c, d] = [[0, 0], [1, 0], [1, 1], [0, 1]].map(([x, y]) => [(i + x) * step, (j + y) * step]);
      const mid = (p, q) => [(p[0] + q[0]) / 2, (p[1] + q[1]) / 2];
      for (const cell of isQuad ? [[a, b, c, d]] : [[a, b, c], [a, c, d]]) {
        const corners = cell.map((_, k) => cell[(k + start) % cell.length]);
        const sides = isQuadratic ? corners.map((p, k) => mid(p, corners[(k + 1) % corners.length])) : [];
        add([...corners, ...sides].map(([x, y]) => node(x, y)));
      }
    }
  records.push(...laminate
    ? ["CompProp;1;;;;;;;;1;0.25;90.;;1;0.25;0.;;1;0.25;45.;;1;0.25;-45.",
       `OrthoMat2D;1;135000.;9000.;0.3;4500.;4500.;3200.;${DENSITY}`]
    : [`ShellProp;1;1;${real(THICKNESS)};1;;1`, `IsoMat;1;${real(YOUNG)};;${NU};${DENSITY};${EXPANSION};0.`]);
  return { records, ids };
}

function run(analysis, records, control, options = {}) {
  const solution = { statics: 101, modes: 103, buckling: 105 }[analysis];
  oor.writeFile("/work/offsets.oos", ["[executive]", `SolutionSequence;${solution}`, "[case]", ...control, "[model]",
    ...records, ""].join("\n"));
  const deck = oor.readModel("/work/offsets.oos", { strict: true });
  let model;
  try {
    model = solver.modelFromReader(oor, deck);
    return solver.run(model, analysis, options);
  } finally { model?.delete(); deck.delete(); }
}
const HELD = "SinglePointConstrSelection;1";
const MODES = [HELD, "SubcaseStart;1", "EigenMethodSelection;6"];
const METHOD = "LanczosEigenMethod;6;;;5";
const definition = (value) => `ModelParams;OffsetDefinition;${value}`;
const eigenvalues = (result) => Array.from(result.eigenvalues[0].rows, (row) => row.eigenvalue);

function assertSame(actual, expected, tolerance, what) {
  assert.equal(actual.length, expected.length, what);
  actual.forEach((value, k) => assert.ok(Math.abs(value / expected[k] - 1) <= tolerance,
    `${what}, ${k + 1}: ${value}, expected ${expected[k]} (ratio ${value / expected[k]})`));
}

const SHELLS = ["ShellQuad4", "ShellTria3", "ShellQuad8", "ShellTria6"];

// The material angle of a triangle is measured from its first side, a diagonal of the cell, whose direction on the
// surface of the grid points is not that on the offset one: an isotropic material then.
for (const card of SHELLS)
  for (const laminate of card.startsWith("ShellQuad") ? [false, true] : [false])
    test(`modes of a cylinder of ${card} with an offset${laminate ? ", laminate" : ""}: those of the cylinder there`,
      () => {
        const at = (radius, offset, extra) =>
          eigenvalues(run("modes", [...cylinder(card, { radius, offset, laminate, extra }).records, METHOD], MODES));
        const expected = at(RADIUS + OFFSET, 0, []);
        assert.equal(expected.length, 5);
        // The mass on the offset whatever the definition (it is where the material is).
        for (const value of ["ElemOffsetZ", "LoadRecoveryOffsets", "ElemOffsetsOnly"])
          assertSame(at(RADIUS, OFFSET, [definition(value)]), expected, 1e-7, value);
        assertSame(at(RADIUS, OFFSET, []), expected, 1e-7, "the default");
      });

for (const card of ["ShellQuad4", "ShellTria3"])
  test(`the drilling stabilisation of an offset cylinder of ${card} holds no more than that of the cylinder there`, () => {
    // The first eigenvalues with a drilling stiffness, over those with one a hundred times stronger.
    const ratios = (radius, offset) => {
      const [weak, strong] = [100, 10000].map((stiffness) => run("modes", [...cylinder(card, { radius, offset,
        extra: [definition("ElemOffsetZ"), `Parameter;ShellDrillingStiffness;${stiffness}.`] }).records, METHOD], MODES));
      assert.ok(!weak.diagnostics.some((d) => d.code === "stabilisation-carries-load"));
      return eigenvalues(weak).map((value, k) => value / eigenvalues(strong)[k]);
    };
    assertSame(ratios(RADIUS, OFFSET), ratios(RADIUS + OFFSET, 0), 1e-7, "ratio");
  });

for (const card of SHELLS)
  test(`the mass of a cylinder of ${card} with an offset is that of the cylinder there`, () => {
    const massOf = (radius, offset) => run("modes", [...cylinder(card, { radius, offset,
      extra: ["Parameter;WeightReferenceNode;0"] }).records, METHOD], MODES).gridPointWeight.masses[0];
    assertSame([massOf(RADIUS, OFFSET)], [massOf(RADIUS + OFFSET, 0)], 1e-12, "mass");
  });

for (const card of SHELLS)
  test(`a free cylinder of ${card} with an offset dilates without stress when its loads are on the offset`, () => {
    const { records, ids } = cylinder(card, { radius: RADIUS, offset: OFFSET, held: false,
      extra: [definition("ElemOffsetZ"), `DefaultTemperatureLoad;7;${real(RISE)}`] });
    // One grid point holds the six rigid motions.
    const result = run("statics", [...records, "SinglePointConstrList;1;123456;1"],
      ["TemperatureSelection;7;TemperatureLoadPart", HELD, "SubcaseStart;1", "StressOutput;All",
        "DisplacementOutput;All"]);
    const table = result.nodalTables.find((t) => t.kind === "displacements");
    const free = EXPANSION * RISE;
    const at = (id) => Array.from(table.values.slice(6 * table.ids.indexOf(id), 6 * table.ids.indexOf(id) + 6));
    // The grid point at 90 degrees, from the one held at 0: the cylinder of the offset, of radius R + d, expands by
    // its homothety, which the rigid arms of the offset carry to the grid points.
    const last = at(ids.get(`${AROUND / 4},0`));
    const radius = RADIUS + OFFSET;
    for (const [k, expected] of [-free * radius, free * radius, 0, 0, 0, 0].entries())
      assert.ok(Math.abs(last[k] - expected) < 1e-7 * free * radius, `component ${k + 1}: ${last[k]}, ${expected}`);
    const stresses = result.elementTables.find((t) => t.kind === "stress");
    const held = YOUNG * free; // the stress of a bar whose dilatation is held
    assert.ok(stresses.values.length > 0 && stresses.components.includes("vonMises"));
    const column = stresses.components.indexOf("vonMises"), width = stresses.components.length;
    for (let k = column; k < stresses.values.length; k += width)
      assert.ok(Math.abs(stresses.values[k]) < 1e-7 * held, `stress ${stresses.values[k]}`);
  });

for (const card of SHELLS)
  test(`buckling of a cylinder of ${card} with an offset under pressure: that of the cylinder there`, () => {
    const factor = (radius, offset, extra) => {
      const { records } = cylinder(card, { radius, offset, extra: [...extra, "Parameter;FollowerStiffness;No"] });
      const count = records.filter((r) => r.startsWith(`${card};`)).length;
      const result = run("buckling", [...records, `ShellPressureLoad;2;-1.;1;Through;${count}`, "LanczosEigenMethod;6;;;2"],
        [HELD, "SubcaseStart;1", "StaticLoadSelection;2", "SubcaseStart;2", "EigenMethodSelection;6"]);
      return eigenvalues(result);
    };
    assertSame(factor(RADIUS, OFFSET, [definition("ElemOffsetZ")]), factor(RADIUS + OFFSET, 0, []), 1e-6, card);
  });

// The x axis of an element follows its first side, and the results of an isotropic shell do not depend on it. The
// membrane forces of the preload are tensors in the tangent plane of their place: those of two places of a curved
// element are not compared by their components, and the differential stiffness takes them at each of its points.
// The curved ShellTria6 took them from its corners, and its load factor moved by 5e-3 here with its first side.
for (const card of SHELLS)
  test(`buckling of a cylinder of ${card} under pressure does not depend on the first side of its elements`, () => {
    const factor = (start) => {
      const { records } = cylinder(card, { radius: RADIUS, start, extra: ["Parameter;FollowerStiffness;No"] });
      const count = records.filter((r) => r.startsWith(`${card};`)).length;
      const result = run("buckling", [...records, `ShellPressureLoad;2;-1.;1;Through;${count}`, "LanczosEigenMethod;6;;;2"],
        [HELD, "SubcaseStart;1", "StaticLoadSelection;2", "SubcaseStart;2", "EigenMethodSelection;6"]);
      return eigenvalues(result);
    };
    const expected = factor(0);
    assert.equal(expected.length, 2);
    for (let start = 1; start < (card.startsWith("ShellQuad") ? 4 : 3); ++start)
      assertSame(factor(start), expected, 1e-9, `${card} from its corner ${start + 1}`);
  });

// The same on a twisted cylinder, whose ShellQuad4 are warped: the local frame of each of their points turns with the
// element axes (the smallest rotation that lays them on the tangent plane), so the strains the element puts together
// from several points are those of the same element whatever its first corner. With a frame made from the y axis
// alone the eigenvalues of these ShellQuad4 moved by 8e-4 when the cards started one corner further.
for (const card of SHELLS)
  test(`modes of a twisted cylinder of ${card} do not depend on the first side of its elements`, () => {
    const at = (start) => eigenvalues(run("modes",
      [...cylinder(card, { radius: RADIUS, start, twist: 0.4 }).records, METHOD], MODES));
    const expected = at(0);
    assert.equal(expected.length, 5);
    for (let start = 1; start < (card.startsWith("ShellQuad") ? 4 : 3); ++start)
      assertSame(at(start), expected, 1e-9, `${card} from its corner ${start + 1}`);
  });

test("a flat plate with an offset is the laminate moved by its bottomOffset", () => {
  const at = (offset, bottom) => {
    const records = [];
    const node = (i, j) => 1 + i + 5 * j;
    for (let j = 0; j < 5; ++j)
      for (let i = 0; i < 5; ++i) records.push(`Node;${node(i, j)};;${10 * i}.;${10 * j}.;0.`);
    for (let j = 0; j < 4; ++j) {
      records.push(`SinglePointConstrList;1;123456;${node(0, j)}`);
      for (let i = 0; i < 4; ++i)
        records.push(`ShellQuad4;${1 + i + 4 * j};1;${node(i, j)};${node(i + 1, j)};${node(i + 1, j + 1)};${node(i, j + 1)
          }${offset ? `;;;${real(offset)}` : ""}`);
    }
    records.push(`SinglePointConstrList;1;123456;${node(0, 4)}`, METHOD,
      `CompProp;1;${bottom};;;;;;;1;0.5;0.;;1;0.5;90.`,
      `OrthoMat2D;1;135000.;9000.;0.3;4500.;4500.;3200.;${DENSITY}`);
    return eigenvalues(run("modes", records, MODES));
  };
  // Not to the rounding: the shear correction of the element reads the bending stiffness about its reference surface.
  assertSame(at(1.5, ""), at(0, "1."), 1e-5, "offset 1.5, bottomOffset 1");
});

test("an offset beyond the radius of curvature is refused", () => {
  assert.throws(() => run("modes", [...cylinder("ShellQuad4", { radius: RADIUS, offset: -1.5 * RADIUS }).records,
    METHOD], MODES), /radius of curvature/);
});

// The thickness, a grid point that leaves the surface and, for the cards that take it, the offsets of two elements: the closed forms and the
// differences on the elements, against differences of whole analyses. The grid point turns the normals of the shells
// around it, with which their offsets turn.
for (const card of SHELLS)
  for (const value of ["ElemOffsetsOnly", "ElemOffsetZ"])
    test(`the derivatives of a cylinder of ${card} with an offset, ${value}`, () => {
      const isLinear = !/[86]$/.test(card);
      const { records, ids } = cylinder(card, { radius: RADIUS, offset: OFFSET, normals: false, extra: [
        definition(value), METHOD, "DesignVar;1;T;1.;0.5;2.", "DesignVar;2;X;0.;-5.;5.",
        "DesignPropRelationLinear;1;ShellProp;1;thickness;;;;1;1.", ...(isLinear ? ["DesignVar;3;D;-2.;-5.;5.",
          ...[1, 4].map((element, k) => `DesignElemRelationLinear;${k + 2};${card};${element};offset;;;;3;1.`)] : [])] });
      const [inside, loaded] = [ids.get("2,2"), ids.get(isLinear ? "1,3" : "2,4")];
      records.push(`DesignNodeMove;2;${inside};0;1.;1.;0.5;0.`, `PointForceLoad;2;${loaded};;10.;1.;0.3;0.2`,
        `GravityLoad;2;;1.e6;0.;1.;0.`);
      const text = ["[executive]", "SolutionSequence;101", "[case]", HELD, "SubcaseStart;1", "StaticLoadSelection;2",
        "SubcaseStart;2", "EigenMethodSelection;6", "[model]", ...records, ""].join("\n");
      oor.writeFile("/work/offset-design.oos", text);
      const deck = oor.readModel("/work/offset-design.oos", { strict: true });
      let problem, point;
      try {
        problem = solver.optimizationFromReader(oor, deck, { responses: [
          { id: 1, type: "Displacement", attributeA: 1, targets: [loaded], subcases: [1] },
          { id: 2, type: "Frequency", attributeA: 1, subcases: [2] }] }, { analyses: { statics: [1], modes: [2] } });
        point = problem.evaluate(isLinear ? [1.1, 0.4, -1.8] : [1.1, 0.4]);
        const found = point.gradients().responses, expected = point.gradients({ method: "finiteDifference" }).responses;
        assert.equal(found.length, 2);
        found.forEach((response, r) => {
          const scale = Math.max(...expected[r].values.map(Math.abs));
          response.values.forEach((rate, k) => {
            assert.ok(Math.abs(rate - expected[r].values[k]) <= 2e-5 * scale,
              `response ${response.id}, variable ${k + 1}: ${rate}, ${expected[r].values[k]}`);
            assert.ok(Math.abs(expected[r].values[k]) > 1e-9 * scale, `variable ${k + 1} moves response ${response.id}`);
          });
        });
      } finally { point?.delete(); problem?.delete(); deck.delete(); }
    });
