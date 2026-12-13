import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { solver } from "../helpers/runtime.mjs";
import { product, label, withModel, displacement, near, assertFinite, lineModel, real } from "../helpers/static-models.mjs";

export const CONNECTION_ELEMENTS = ["SpringDofProperty", "SpringDofInline", "SpringScalarProperty", "SpringScalarInline",
  "Bushing", "Bushing1D", "Gap2", "Weld", "Fastener"];
export const MASS_ELEMENTS = ["PointMassMatrix", "PointMassInertia", "MassDofProperty", "MassDofInline",
  "MassScalarProperty", "MassScalarInline"];

function connectionModel(element, sign) {
  const scalar = element.includes("Scalar");
  const records = {
    SpringDofProperty: ["SpringDofProperty;1;1;1;1;2;1", "SpringProp;1;1000."],
    SpringDofInline: ["SpringDofInline;1;1000.;1;1;2;1"],
    SpringScalarProperty: ["SpringScalarProperty;1;1;101;0", "SpringProp;1;1000."],
    SpringScalarInline: ["SpringScalarInline;1;1000.;101;0"],
    Bushing: ["Bushing;1;1;1;2;;;;;0", "BushProp;1;Stiffness;1000.;1000.;1000.;1000.;1000.;1000."],
    Bushing1D: ["Bushing1D;1;1;1;2;0", "BushProp1D;1;1000."],
    Gap2: ["Gap2;1;1;1;2;;0.;1.;0.", "GapProp;1;0.;0.;1000.;1000."],
    Weld: ["Weld;1;1;;AlignedNodes;1;2", "WeldProp;1;1;2.", "IsoMat;1;1000.;;0.3;1."],
  };
  const control = scalar ? [] : ["SinglePointConstrSelection;1"];
  const bulk = scalar ? ["ScalarPoint;101", `ScalarPointLoad;2;101;${real(sign * 10)}`]
    : ["Node;1;;0.;0.;0.", "Node;2;;3.;0.;0.", "SinglePointConstrList;1;123456;1",
       "SinglePointConstrList;1;23456;2", `PointForceLoad;2;2;;${real(sign * 10)};1.;0.;0.`];
  return { text: ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1", ...control,
    "StaticLoadSelection;2", "DisplacementOutput;All", "[model]", ...bulk, ...records[element], ""].join("\n"),
    node: scalar ? 101 : 2, expected: element === "Weld" ? sign * 30 / (1000 * Math.PI) : sign * 0.01 };
}
for (const values of product({ element: CONNECTION_ELEMENTS.filter(x => x !== "Fastener"), sign: [-1, 1] }))
  test(`connection ${label(values)}`, () => {
    const built = connectionModel(values.element, values.sign);
    withModel(built.text, model => {
      const run = solver.run(model, "statics");
      assertFinite(run);
      near(displacement(run, built.node), built.expected, "spring or axial connector solution");
    });
  });

for (const sign of [-1, 1]) test(`Fastener joins two surface patches sign=${sign}`, () => {
  const points = [[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,0.1],[1,0,0.1],[1,1,0.1],[0,1,0.1],
    [0.5,0.5,0.05],[0.5,0.5,0],[0.5,0.5,0.1]];
  const bulk = points.map(([x,y,z], i) => `Node;${i+1};;${real(x)};${real(y)};${real(z)}`);
  bulk.push("ShellQuad4;1;1;1;2;3;4", "ShellQuad4;2;2;5;6;7;8", "ShellProp;1;1;0.1;1;;1",
    "ShellProp;2;1;0.1;1;;1", "IsoMat;1;1000.;;0.3;1.", "Fastener;101;3;Elements;1;2;9;10;11",
    "FastenerProp;3;0.1;0;1;1000.;1000.;1000.;0.;0.;0.", "SinglePointConstrList;1;123456;1;2;3;4",
    "SinglePointConstrList;1;12456;5;6;7;8;9", `PointForceLoad;2;11;;${real(sign * 10)};0.;0.;1.`);
  withModel(["[case]", "SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2",
    "DisplacementOutput;All", "[model]", ...bulk, ""].join("\n"), model => {
    const run = solver.run(model, "statics");
    assertFinite(run);
    near(displacement(run, 11, 2) - displacement(run, 10, 2), sign * 0.01, "connector extension F/K");
  });
});

// Where a fastener reads the rotation of the sheet it pierces (Parameter FastenerSheetRotation). Two triangles of
// 10 x 10, one above the other, 1 apart: the lower one clamped, the upper one held out of its plane and sheared by
// 100. The fastener carries the shear over its length: a moment of 50 at each of its ends, about y. The clamped sheet
// takes it by the moments of its grid points, shared by the shape functions at the piercing point (0.4, 0.3, 0.3), when
// the fastener follows their rotations; by forces along z at the grid points 1 and 2, 50 / 10, when it follows the
// slope of the sheet.
function shearedFastener(parameters = []) {
  const third = real(100 / 3);
  return ["[case]", "SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2", "DisplacementOutput;All",
    "SinglePointConstrForceOutput;All", "[model]", "Node;1;;0.;0.;0.", "Node;2;;10.;0.;0.", "Node;3;;0.;10.;0.",
    "Node;4;;0.;0.;1.", "Node;5;;10.;0.;1.", "Node;6;;0.;10.;1.", "Node;7;;3.;3.;0.5", "ShellTria3;1;1;1;2;3",
    "ShellTria3;2;1;4;5;6", "ShellProp;1;1;2.;1;;1", "IsoMat;1;70000.;;0.3", "Fastener;30;30;Elements;1;2;7",
    "FastenerProp;30;2.;;;1000.;1000.;1000.;100.;100.;100.", "SinglePointConstrList;1;123456;1;2;3",
    "SinglePointConstrList;1;3456;4;5;6", ...[4, 5, 6].map((node) => `PointForceLoad;2;${node};;${third};1.;0.;0.`),
    ...parameters, ""].join("\n");
}
function reaction(run, node, component) {
  const table = run.nodalTables.find((t) => t.kind === "singlePointConstrForces");
  assert.ok(table, "the forces of single-point constraint");
  return table.values[table.ids.indexOf(node) * 6 + component];
}
test("a fastener follows the rotations of the grid points of its sheet, or its slopes when the model asks", () => {
  const settle = (parameters) => withModel(shearedFastener(parameters), (model) => {
    const run = solver.run(model, "statics");
    assertFinite(run);
    return run;
  });
  const close = (actual, expected, what) => assert.ok(Math.abs(actual - expected) < 1e-6, `${what}: ${actual}`);
  for (const parameters of [[], ["Parameter;FastenerSheetRotation;GridRotations"]]) {
    const run = settle(parameters);
    [0.4, 0.3, 0.3].forEach((share, k) => {
      close(Math.abs(reaction(run, k + 1, 4)), 50 * share, `moment about y at grid point ${k + 1}`);
      close(reaction(run, k + 1, 2), 0, `force along z at grid point ${k + 1}`);
    });
  }
  const sloped = settle(["Parameter;FastenerSheetRotation;Slopes"]);
  [5, 5, 0].forEach((force, k) => {
    close(Math.abs(reaction(sloped, k + 1, 2)), force, `force along z at grid point ${k + 1}`);
    close(reaction(sloped, k + 1, 3), 0, `moment about x at grid point ${k + 1}`);
    close(reaction(sloped, k + 1, 4), 0, `moment about y at grid point ${k + 1}`);
  });
  close(reaction(sloped, 1, 2) + reaction(sloped, 2, 2), 0, "the two forces along z are a couple");
  // Either way the sheets carry the whole shear, and the fastener the same force.
  for (const run of [settle([]), sloped])
    close(reaction(run, 1, 0) + reaction(run, 2, 0) + reaction(run, 3, 0), -100, "the shear at the clamped sheet");
});

// The auxiliary points of the fastener, asked by the model parameter FastenerAuxiliaryPoints (the ID of the first):
// A and B, then the four corners of side A and the four of side B, appended to every nodal table of every point
// (the forces of multipoint constraint of A and B, in a model that has them, are checked by O_o_Nastran).
test("the auxiliary points of a fastener are given in the nodal tables when the model asks for them", () => {
  const runOf = (parameters) => withModel(shearedFastener(parameters), (model) => {
    const run = solver.run(model, "statics");
    assertFinite(run);
    return run;
  });
  const plain = runOf([]);
  const run = runOf(["Parameter;FastenerAuxiliaryPoints;1001"]);
  const tableOf = (result, kind) => result.nodalTables.find((t) => t.kind === kind);
  const ids = Array.from({ length: 10 }, (_, k) => 1001 + k);
  for (const kind of ["displacements", "singlePointConstrForces"]) {
    assert.equal(tableOf(run, kind).ids.length, tableOf(plain, kind).ids.length + 10, `${kind}: ten points more`);
    assert.deepEqual(Array.from(tableOf(run, kind).ids.slice(-10)), ids, `${kind}: their IDs`);
  }
  const rowOf = (kind, id) => {
    const table = tableOf(run, kind);
    const row = table.ids.indexOf(id);
    return Array.from(table.values.slice(row * 6, row * 6 + 6));
  };
  const close = (actual, expected, what) => assert.ok(Math.abs(actual - expected) < 1e-9, `${what}: ${actual}`);
  // Side A is on the clamped sheet: it and its corners do not move. B moves with the mean translation of its corners.
  for (const id of [1001, 1003, 1004, 1005, 1006])
    rowOf("displacements", id).forEach((value, c) => close(value, 0, `point ${id}, component ${c}`));
  const corners = [1007, 1008, 1009, 1010].map((id) => rowOf("displacements", id));
  for (let c = 0; c < 3; ++c)
    close(rowOf("displacements", 1002)[c], corners.reduce((sum, corner) => sum + corner[c], 0) / 4, `mean ${c}`);
  corners.forEach((corner) => corner.slice(3).forEach((value) => close(value, 0, "a corner has no rotation")));
  assert.ok(rowOf("displacements", 1002)[0] > 0, "B moves with the load");
  // No auxiliary point takes a force of single-point constraint.
  for (const id of ids)
    rowOf("singlePointConstrForces", id).forEach((value) => close(value, 0, `no reaction at ${id}`));
});

test("a FastenerSheetRotation that is neither GridRotations nor Slopes is refused", () => {
  withModel(shearedFastener(["Parameter;FastenerSheetRotation;Sometimes"]), (model) => {
    const refusals = model.checkSupport("statics").refusals.filter((d) => d.code === "invalid-parameter");
    assert.equal(refusals.length, 1, JSON.stringify(model.checkSupport("statics").refusals));
    assert.equal(refusals[0].field, "FastenerSheetRotation");
    assert.match(refusals[0].text, /GridRotations/);
    assert.match(refusals[0].text, /Slopes/);
    assert.match(refusals[0].text, /found Sometimes/);
    assert.throws(() => solver.run(model, "statics"), /FastenerSheetRotation/);
  });
});

// Where the shells of three and four nodes read their drilling term (Parameter ShellDrillingRule). A right triangle
// of 10 x 10 and a square of 10 x 10, 2 thick, every translation and the rotations about the axes of the plane held:
// only the drilling term stiffens the rotations about z, and a moment of 1 is applied at the first grid point of each.
// With k = c G t A, c = 1e-4 and A the area of the element:
//  - integrated over the element, the term ties the grid points to one another: the rotations are (9, -3, -3) / k
//    for the triangle and (16, -8, 4, -8) / k for the square;
//  - read at the corners, it holds each grid point alone, with the area of the parallelogram of its two sides: the
//    first grid point turns by 1 / (2 k) for the triangle and 1 / k for the square, and the others do not turn.
function drilledShells(parameters = []) {
  return ["[case]", "SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2", "DisplacementOutput;All",
    "[model]", "Node;1;;0.;0.;0.", "Node;2;;10.;0.;0.", "Node;3;;0.;10.;0.", "Node;11;;100.;0.;0.",
    "Node;12;;110.;0.;0.", "Node;13;;110.;10.;0.", "Node;14;;100.;10.;0.", "ShellTria3;1;1;1;2;3",
    "ShellQuad4;2;1;11;12;13;14", "ShellProp;1;1;2.;1;;1", "IsoMat;1;70000.;;0.3",
    "SinglePointConstrList;1;12345;1;2;3;11;12;13;14", "PointMomentLoad;2;1;;1.;0.;0.;1.",
    "PointMomentLoad;2;11;;1.;0.;0.;1.", ...parameters, ""].join("\n");
}
test("the drilling term of a shell is integrated over the element, or read at its corners when the model asks", () => {
  const shear = 70000 / 2.6 * 2 * 1e-4; // c G t
  const [triangle, square] = [shear * 50, shear * 100];
  const turns = (parameters) => withModel(drilledShells(parameters), (model) => {
    const run = solver.run(model, "statics");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    return (node) => displacement(run, node, 5);
  });
  const close = (actual, expected, what) =>
    assert.ok(Math.abs(actual - expected) < 1e-9 * Math.abs(expected) + 1e-15, `${what}: ${actual}, not ${expected}`);
  for (const parameters of [[], ["Parameter;ShellDrillingRule;Integrated"]]) {
    const turn = turns(parameters);
    [9, -3, -3].forEach((value, k) => close(turn(k + 1), value / triangle, `triangle, grid point ${k + 1}`));
    [16, -8, 4, -8].forEach((value, k) => close(turn(k + 11), value / square, `square, grid point ${k + 11}`));
  }
  const turn = turns(["Parameter;ShellDrillingRule;GridPoints"]);
  close(turn(1), 1 / (2 * triangle), "triangle, the loaded grid point");
  close(turn(11), 1 / square, "square, the loaded grid point");
  for (const node of [2, 3, 12, 13, 14]) assert.equal(turn(node), 0, `grid point ${node} does not turn`);
});

test("a ShellDrillingRule that is neither Integrated nor GridPoints is refused", () => {
  withModel(drilledShells(["Parameter;ShellDrillingRule;Sometimes"]), (model) => {
    const refusals = model.checkSupport("statics").refusals.filter((d) => d.code === "invalid-parameter");
    assert.equal(refusals.length, 1, JSON.stringify(model.checkSupport("statics").refusals));
    assert.equal(refusals[0].field, "ShellDrillingRule");
    assert.match(refusals[0].text, /Integrated/);
    assert.match(refusals[0].text, /GridPoints/);
    assert.match(refusals[0].text, /found Sometimes/);
    assert.throws(() => solver.run(model, "statics"), /ShellDrillingRule/);
  });
});

// Which temperature change the shells of four and three nodes take for their thermal loads (Parameter
// ShellTemperatureField). A free strip of 8 x 2 squares, 80 long and 20 wide, under a temperature rise linear along
// it, from 0 to 60: the strains e_x = e_y = a x, a = alpha 60 / 80, are compatible, and the strip takes them
// without stress, u = a (x^2 - y^2) / 2, v = a x y (held at the origin, and across at the end of its axis).
//  - With the mean of each element, every element expands as a block, by a step from one to the next: the grid
//    points across the strip do not follow v = a x y, and the elements are stressed.
//  - With the rise of each grid point interpolated over the element, the grid points follow the free field.
const HEATED = { nx: 8, ny: 2, size: 10, alpha: 1e-5, rise: 60 };
function heatedStrip({ element = "ShellQuad4", parameters = [], uniform = false } = {}) {
  const { nx, ny, size, alpha, rise } = HEATED;
  const node = (i, j) => 1 + i + (nx + 1) * j;
  const records = [];
  for (let j = 0; j <= ny; ++j)
    for (let i = 0; i <= nx; ++i)
      records.push(`Node;${node(i, j)};;${real(size * i)};${real(size * j)};0.`,
        `SinglePointConstrList;1;3456;${node(i, j)}`,
        `NodeTemperatureLoad;7;${node(i, j)};${real(uniform ? rise : (rise * i) / nx)}`);
  let id = 0;
  for (let j = 0; j < ny; ++j)
    for (let i = 0; i < nx; ++i) {
      const corners = [node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)];
      if (element === "ShellQuad4") records.push(`ShellQuad4;${++id};1;${corners.join(";")}`);
      else records.push(`ShellTria3;${++id};1;${corners[0]};${corners[1]};${corners[2]}`,
        `ShellTria3;${++id};1;${corners[0]};${corners[2]};${corners[3]}`);
    }
  records.push("ShellProp;1;1;2.;1;;1", `IsoMat;1;70000.;;0.3;;${real(alpha)};0.`,
    `SinglePointConstrList;1;12;${node(0, 0)}`, `SinglePointConstrList;1;2;${node(nx, 0)}`);
  return { node, text: ["[case]", "TemperatureSelection;7;TemperatureLoadPart", "SubcaseStart;1",
    "SinglePointConstrSelection;1", "DisplacementOutput;All", "[model]", ...records, ...parameters, ""].join("\n") };
}
function heatedDisplacements(options) {
  const strip = heatedStrip(options);
  return withModel(strip.text, (model) => {
    const run = solver.run(model, "statics");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    return (i, j, component) => displacement(run, strip.node(i, j), component);
  });
}
// The largest distance of the grid points across the strip from the free field v = a x y, over a times the area.
function departureFromFreeField(at) {
  const { nx, ny, size, alpha, rise } = HEATED;
  const a = (alpha * rise) / (nx * size);
  let worst = 0;
  for (let j = 0; j <= ny; ++j)
    for (let i = 0; i <= nx; ++i)
      worst = Math.max(worst, Math.abs(at(i, j, 1) - a * (size * i) * (size * j)));
  return worst / (a * nx * size * ny * size);
}
test("a shell takes the mean temperature of its grid points, or the temperature of each when the model asks", () => {
  const mean = departureFromFreeField(heatedDisplacements());
  const named = departureFromFreeField(heatedDisplacements({ parameters: ["Parameter;ShellTemperatureField;Mean"] }));
  const followed = departureFromFreeField(
    heatedDisplacements({ parameters: ["Parameter;ShellTemperatureField;GridPoints"] }));
  assert.equal(named, mean, "Mean is the default");
  assert.ok(mean > 0.02, `with the mean of each element the grid points leave the free field: ${mean}`);
  assert.ok(followed < 0.1 * mean, `with the grid points they follow it: ${followed} against ${mean}`);
  assert.ok(followed < 0.005, `and stay within half a percent of it: ${followed}`);
});

test("a uniform temperature, or a triangle of constant strain, is loaded the same under both temperature fields", () => {
  const cases = [{ uniform: true }, { element: "ShellTria3" }];
  for (const options of cases) {
    const mean = heatedDisplacements(options);
    const followed = heatedDisplacements({ ...options, parameters: ["Parameter;ShellTemperatureField;GridPoints"] });
    const scale = Math.abs(mean(HEATED.nx, 0, 0));
    assert.ok(scale > 0, "the strip expands");
    for (let j = 0; j <= HEATED.ny; ++j)
      for (let i = 0; i <= HEATED.nx; ++i)
        for (const component of [0, 1])
          assert.ok(Math.abs(mean(i, j, component) - followed(i, j, component)) <= 1e-9 * scale,
            `${JSON.stringify(options)}, grid point (${i}, ${j}), component ${component}`);
  }
});

test("a ShellTemperatureField that is neither Mean nor GridPoints is refused", () => {
  withModel(heatedStrip({ parameters: ["Parameter;ShellTemperatureField;Sometimes"] }).text, (model) => {
    const refusals = model.checkSupport("statics").refusals.filter((d) => d.code === "invalid-parameter");
    assert.equal(refusals.length, 1, JSON.stringify(model.checkSupport("statics").refusals));
    assert.equal(refusals[0].field, "ShellTemperatureField");
    assert.match(refusals[0].text, /Mean/);
    assert.match(refusals[0].text, /GridPoints/);
    assert.match(refusals[0].text, /found Sometimes/);
    assert.throws(() => solver.run(model, "statics"), /ShellTemperatureField/);
  });
});

// The strains of the connectors, and the forces of the bushing of one axis. Each connector joins two grid points
// 3 apart along x (a scalar point for the scalar spring), the first clamped, the second pulled by 10:
//  - a spring with a stress coefficient S: its stress is S times its force and its strain S times its relative
//    displacement, so that stress / strain is its stiffness K (Dof property 1000, S 0.5; inline 2000, S 0.25;
//    scalar 500, S 2), and the strain S F / K in size;
//  - a bushing of one axis (K 1000): the same record in its forces as in its stresses, force 10, displacement 0.01;
//  - a weld of diameter 2 and of modulus E = 1000: each of its strains is its stress over E, and it has no
//    bearing strain.
function pulledConnectors() {
  const pair = (first, records) => [`Node;${first};;0.;${real(first)};0.`, `Node;${first + 1};;3.;${real(first)};0.`,
    `SinglePointConstrList;1;123456;${first}`, `SinglePointConstrList;1;23456;${first + 1}`,
    `PointForceLoad;2;${first + 1};;10.;1.;0.;0.`, ...records];
  return ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2", "DisplacementOutput;All", "StressOutput;All", "StrainOutput;All", "ElemForceOutput;All",
    "[model]",
    ...pair(1, ["SpringDofProperty;11;1;1;1;2;1", "SpringProp;1;1000.;;0.5"]),
    ...pair(3, ["SpringDofInline;12;2000.;3;1;4;1;;0.25"]),
    "ScalarPoint;101", "ScalarPointLoad;2;101;10.", "SpringScalarProperty;13;2;101;0", "SpringProp;2;500.;;2.",
    ...pair(5, ["Bushing1D;14;4;5;6;0", "BushProp1D;4;1000."]),
    ...pair(7, ["Weld;15;5;;AlignedNodes;7;8", "WeldProp;5;1;2.", "IsoMat;1;1000.;;0.3;1."]), ""].join("\n");
}
// The row of the element type in the table `kind` of the run, as an object of its columns.
function connectorRow(run, elementType, kind) {
  const table = run.elementTables.find((t) => t.elementType === elementType && t.kind === kind);
  assert.ok(table, `a ${kind} table of ${elementType}; the run has ${run.elementTables.map((t) =>
    `${t.elementType}/${t.kind}`).join(", ")}`);
  return Object.fromEntries(table.components.map((name, k) => [name, table.values[k]]));
}
test("a spring with a stress coefficient has a strain, the coefficient times its relative displacement", () => {
  withModel(pulledConnectors(), (model) => {
    const run = solver.run(model, "statics");
    assertFinite(run);
    for (const [elementType, stiffness, coefficient] of [["SpringDofProperty", 1000, 0.5],
      ["SpringDofInline", 2000, 0.25], ["SpringScalarProperty", 500, 2]]) {
      const stress = connectorRow(run, elementType, "stress").springStress;
      const strain = connectorRow(run, elementType, "strain").springStrain;
      const force = connectorRow(run, elementType, "forces").springForce;
      near(Math.abs(force), 10, `${elementType}: its force`);
      near(Math.abs(strain), coefficient * 10 / stiffness, `${elementType}: S times its relative displacement`);
      near(stress / strain, stiffness, `${elementType}: its stress over its strain`);
      near(stress, coefficient * force, `${elementType}: S times its force`);
    }
  });
});
test("a bushing of one axis has the record of its stresses in its forces", () => {
  withModel(pulledConnectors(), (model) => {
    const run = solver.run(model, "statics");
    const forces = connectorRow(run, "Bushing1D", "forces");
    assert.deepEqual(forces, connectorRow(run, "Bushing1D", "stress"));
    near(Math.abs(forces.elementForce), 10, "its force");
    near(Math.abs(forces.axialDisplacement), 0.01, "its displacement");
  });
});
test("the strains of a weld are its stresses over the modulus of its material, with no bearing strain", () => {
  withModel(pulledConnectors(), (model) => {
    const run = solver.run(model, "statics");
    const stresses = connectorRow(run, "Weld", "stress");
    const strains = connectorRow(run, "Weld", "strain");
    assert.deepEqual(Object.keys(strains), Object.keys(stresses));
    near(stresses.axial, 10 / Math.PI, "the axial stress, F / (pi D^2 / 4)");
    for (const name of Object.keys(stresses).filter((column) => column !== "bearing"))
      near(strains[name], stresses[name] / 1000, `the strain ${name}`);
    assert.equal(strains.bearing, 0);
  });
});
test("the strains of a fastener are the relative displacements and rotations of its ends", () => {
  const outputs = ["StressOutput;All", "StrainOutput;All", "ElemForceOutput;All"];
  const text = shearedFastener().replace("DisplacementOutput;All", ["DisplacementOutput;All", ...outputs].join("\n"));
  withModel(text, (model) => {
    const run = solver.run(model, "statics");
    assertFinite(run);
    const strains = connectorRow(run, "Fastener", "strain");
    const stresses = connectorRow(run, "Fastener", "stress");
    assert.deepEqual(Object.keys(strains),
      ["displacementX", "displacementY", "displacementZ", "rotationX", "rotationY", "rotationZ"]);
    // each force or moment is the stiffness of its direction (1000 along, 100 about) times the relative motion
    const pairs = [["displacementX", "forceX", 1000], ["displacementY", "forceY", 1000], ["displacementZ", "forceZ", 1000],
      ["rotationX", "momentX", 100], ["rotationY", "momentY", 100], ["rotationZ", "momentZ", 100]];
    for (const [motion, force, stiffness] of pairs)
      assert.ok(Math.abs(stresses[force] - stiffness * strains[motion]) < 1e-9,
        `${force} = ${stiffness} x ${motion}: ${stresses[force]} and ${strains[motion]}`);
    const size = Math.hypot(strains.displacementX, strains.displacementY, strains.displacementZ);
    assert.ok(Math.abs(size - 0.1) < 1e-9, `the fastener shears by F / K = 0.1: ${size}`);
  });
});

for (const values of product({ element: MASS_ELEMENTS, mass: [0.5, 3], weight: [0.5, 1] }))
  test(`concentrated mass ${label(values)}`, () => {
    const { element, mass, weight } = values;
    const scalar = element.includes("Scalar");
    if (scalar) {
      const records = element === "MassScalarProperty"
        ? [`MassScalarProperty;2;1;101;0`, `MassProp;1;${real(mass)}`]
        : [`MassScalarInline;2;${real(mass)};101;0`];
      withModel(["[case]", "SubcaseStart;1", "StaticLoadSelection;2", "EigenMethodSelection;3",
        "DisplacementOutput;All", "[model]", "ScalarPoint;101", "SpringScalarInline;1;1000.;101;0",
        "ScalarPointLoad;2;101;10.", "LanczosEigenMethod;3;;;1", `Parameter;WeightToMass;${real(weight)}`,
        ...records, ""].join("\n"), model => {
        near(displacement(solver.run(model, "statics"), 101), 0.01);
        const modes = solver.run(model, "modes");
        near(modes.eigenvalues[0].rows[0].eigenvalue, 1000 / (mass * weight), "scalar omega squared");
      });
    } else {
      const records = {
        PointMassMatrix: [`PointMassMatrix;2;2;;${real(mass)}`],
        PointMassInertia: [`PointMassInertia;2;2;;${real(mass)}`],
        MassDofProperty: ["MassDofProperty;2;2;2;1;0;0", `MassProp;2;${real(mass)}`],
        MassDofInline: [`MassDofInline;2;${real(mass)};2;1;0;0`],
      };
      const built = lineModel({ load: "gravity", weight });
      withModel(built.text + records[element].join("\n") + "\n", model => {
        const run = solver.run(model, "statics");
        assertFinite(run);
        near(displacement(run), built.expected + mass * weight * 10 * 3 / (1000 * 2), "point mass gravity");
      });
    }
  });
