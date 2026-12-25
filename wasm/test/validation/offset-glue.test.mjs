// Validation of the shells glued by the point tie (the model parameter GlueMethod = PointTie) when their grid points
// are off their middle surface: an offset of the elements, or a laminate whose bottomOffset is given. The tie holds
// their surfaces, not their grid points (assembly/constraints/GlueConstraints), on a shell and on a solid, flat or
// curved, in both formulations. Every model is synthetic.
//
//   1. The free modes of a joint are those of the same joint with the grid points on the middle surfaces, and its six
//      rigid body modes are free.
//   2. The gradients with respect to what moves the middle surface off the grid points (a ply of a laminate whose
//      bottomOffset is given, the offset of the elements) are those of whole analyses: the relations of the glue
//      change with it. Without their derivative the gradient of a deflection was 6 to 9 % off.
//   3. The same gradients of a laminate alone whose bottomOffset is given and centres it at the design point: its
//      middle surface is on the grid points there and moves off them with a ply. Without its rate a frequency was
//      0.1 % off, and those of a glued laminate up to 13 %.
//
// Run: node --test wasm/test/validation/offset-glue.test.mjs   (Node.js 24; needs ../O_o_Model/build/wasm/dist)

import assert from "node:assert/strict";
import { oor, real, runModel, solver, test } from "./support.mjs";

const FORMULATIONS = [["ClassicFormulation", {}],
  ["MixedHybridFormulation", { elementFormulation: "MixedHybridFormulation", formulationGeometry: {} }]];
// The mixed formulation is run at the degree 2: the relations of the glue are made and differentiated the same way at
// every degree, in a tenth of the time.
const degreeOf = (options) => (options.elementFormulation ? ["Parameter;MixedHybridDegree;2"] : []);
// Where a point (x, y) of a surface stands at the height z: on planes, or on cylinders of radius `radius` + z.
const flat = (x, y, z) => [x, y, z];
const cylinder = (radius) => (x, y, z) =>
  [x, (radius + z) * Math.sin(y / radius), (radius + z) * Math.cos(y / radius)];

// A sheet of ShellQuad4 of nx × ny cells, its middle surface at the height `middle` and its grid points `offset`
// below. `lean`: how much its lines turn in the sheet, so that they are not those of the other body.
function sheet(records, { first, nx, ny, x, y, middle, offset = 0, place, property, lean = 0 }) {
  const node = (i, j) => first + 1 + i + (nx + 1) * j;
  for (let j = 0; j <= ny; ++j)
    for (let i = 0; i <= nx; ++i) {
      const along = x[0] + (x[1] - x[0]) * i / nx;
      const across = y[0] + (y[1] - y[0]) * j / ny + lean * along;
      records.push(`Node;${node(i, j)};;${place(along, across, middle - offset).map(real).join(";")}`);
    }
  const elements = [];
  for (let j = 0; j < ny; ++j)
    for (let i = 0; i < nx; ++i) {
      elements.push(first + 1 + elements.length);
      records.push(`ShellQuad4;${elements.at(-1)};${property};${node(i, j)};${node(i + 1, j)};${node(i + 1, j + 1)};` +
        `${node(i, j + 1)}${offset === 0 ? "" : `;;;${real(offset)}`}`);
    }
  return { node, elements };
}

// A layer of nx × ny SolidHexa between two heights.
function slab(records, { nx, ny, x, y, z, place, property }) {
  const node = (i, j, k) => 1 + i + (nx + 1) * (j + (ny + 1) * k);
  for (const k of [0, 1])
    for (let j = 0; j <= ny; ++j)
      for (let i = 0; i <= nx; ++i)
        records.push(`Node;${node(i, j, k)};;${place(x[1] * i / nx, y[1] * j / ny, z[k]).map(real).join(";")}`);
  const elements = [];
  for (let j = 0; j < ny; ++j)
    for (let i = 0; i < nx; ++i) {
      elements.push(1 + elements.length);
      const corners = (k) => [node(i, j, k), node(i + 1, j, k), node(i + 1, j + 1, k), node(i, j + 1, k)];
      records.push(`SolidHexa;${elements.at(-1)};${property};${corners(0).join(";")};${corners(1).join(";")}`);
    }
  return { node, elements };
}

// The body `secondary` glued on the body `primary` (their elements) within the distance `tolerance`.
const glued = (primary, secondary, tolerance) => [`ContactElemSurface;1;${primary.join(";")}`,
  `ContactElemSurface;2;${secondary.join(";")}`, "ContactBody;1;ThreeDimensional;Deformable;1",
  "ContactBody;2;ThreeDimensional;Deformable;2", "Parameter;GlueMethod;PointTie",
  `ContactTable;5;;;1;;;Secondary;2;${real(tolerance)};;;;1;Primary;1`];

// ---------------------------------------------------------------------------------------------------------------------
// 1. Free joints
//
// A sheet of 2 mm of 5 × 4 cells glued on another one of 6 × 5 cells, or on a layer of solids of 10 mm, both free. On
// planes the first frequency does not depend on where the grid points are (measured: 1e-9 in ClassicFormulation, 3e-3
// in MixedHybridFormulation, whose edges are tied over their length); on cylinders of 50 mm the facets of the sheets
// change with the radius their grid points are at, and the frequency with them. The offset of the primary sheet is left
// out there in ClassicFormulation: the tie carries the motion of the facets of its grid points to the other sheet, over
// a distance the offset triples (6 mm for 2 mm, cells of 10 mm turning by 0.2 rad), and the error of the facets grows
// with it. The first frequency is then 15 % under that without offset, and 3 % under it on cells eight times smaller:
// both joints converge to the same one.

const SHEET = 0.002;
const OFFSETS = [[0.004, 0], [0, 0.004], [0, -0.004], [-0.003, 0.005]]; // of the primary sheet, of the secondary one

function freeModes(options, { place, onSolid, primaryOffset = 0, offset = 0 }) {
  const records = ["IsoMat;1;7.e10;;0.3;2700.", `ShellProp;1;1;${real(SHEET)};1;;1`, "SolidProp;3;1",
    "LanczosEigenMethod;6;;;7", ...degreeOf(options)];
  const x = [0, 0.06], y = [0, 0.05];
  const lower = onSolid ? slab(records, { nx: 6, ny: 5, x, y, z: [-0.01, 0], place, property: 3 })
    : sheet(records, { first: 0, nx: 6, ny: 5, x, y, middle: 0, offset: primaryOffset, place, property: 1 });
  const upper = sheet(records, { first: 1000, nx: 5, ny: 4, x: [0.004, 0.054], y: [0.004, 0.042], lean: 0.05,
    middle: onSolid ? SHEET / 2 : SHEET, offset, place, property: 1 });
  const text = ["[executive]", "SolutionSequence;103", "[case]", "ContactSelection;5", "SubcaseStart;1",
    "EigenMethodSelection;6", "[model]", ...records, ...glued(lower.elements, upper.elements, 1e-3), ""].join("\n");
  const run = runModel(text, options, "modes");
  assert.ok(run.diagnostics.some((d) => d.code === "glued-pair" && /30 grid points tied/.test(d.text)), "the tie");
  assert.ok(!run.diagnostics.some((d) => d.code === "glue-offset-secondary" || d.code === "glue-gap-kept"),
    "no gap and no offset is left out");
  const cycles = run.eigenvalues[0].rows.map((row) => Math.sqrt(Math.abs(row.eigenvalue)) / (2 * Math.PI));
  return { rigid: Math.max(...cycles.slice(0, 6)), first: cycles[6] };
}

for (const [formulation, options] of FORMULATIONS)
  for (const [shape, place, limit] of [["flat", flat, 5e-3], ["curved", cylinder(0.05), 4e-2]])
    for (const onSolid of [false, true])
      test(`1. a ${shape} sheet glued on ${onSolid ? "a solid" : "a sheet"}: the modes do not depend on its offset ` +
        `(${formulation})`, (t) => {
        const reference = freeModes(options, { place, onSolid });
        const isPrimaryMoved = shape === "flat" || formulation === "MixedHybridFormulation";
        const cases = onSolid ? [SHEET / 2, 0.004, -0.004].map((offset) => [0, offset])
          : OFFSETS.filter(([primaryOffset]) => primaryOffset === 0 || isPrimaryMoved);
        for (const [primaryOffset, offset] of cases) {
          const { rigid, first } = freeModes(options, { place, onSolid, primaryOffset, offset });
          t.diagnostic(`offsets ${primaryOffset}, ${offset}: rigid body modes up to ${rigid.toExponential(1)} Hz, ` +
            `first frequency over that without offset ${(first / reference.first).toFixed(5)}`);
          assert.ok(rigid <= 1e-4 * first, `${rigid} Hz for ${first} Hz`);
          assert.ok(Math.abs(first / reference.first - 1) <= limit, `${first} for ${reference.first}`);
        }
      });

// ---------------------------------------------------------------------------------------------------------------------
// 2. Gradients
//
// A laminate of two plies glued on a sheet or on a layer of solids, clamped at one end and loaded at the other. The
// variable is the first ply (bottomOffset given, 0 or minus half the thickness at the design point: the middle surface
// moves by half of what the ply gains) or the offset of the elements. Every response against central differences of
// whole analyses, and against the analysis of a variable changed by its rounding: over the common edge of two facets of
// a curved primary face, the rounding chose the face a point is tied to and a support force moved by 1e-3.

const PLIES = 0.06;
const RESPONSES = { 10: "a displacement", 11: "a displacement of the primary body", 12: "a support force",
  13: "a frequency", 14: "a buckling factor" };

function designText({ place, onSolid, variable, options }) {
  const isOffset = variable === "offset", offset = isOffset ? 0.05 : 0, isCentred = variable === "centred ply";
  const records = ["OrthoMat2D;1;140000.;10000.;0.3;5000.;5000.;3000.;1.e-6", "IsoMat;2;20000.;;0.3;1.e-6",
    `CompProp;1;;;;;;;;1;${real(PLIES)};0.`, "SolidProp;3;2", ...degreeOf(options),
    `CompProp;2;${isOffset ? "" : isCentred ? real(-PLIES / 2) : "0."};;;;;;;1;${real(PLIES / 2)};0.;;1;` +
      `${real(PLIES / 2)};90.`];
  const x = [0, 1], y = [0, 0.5];
  const lower = onSolid ? slab(records, { nx: 3, ny: 2, x, y, z: [-0.1, 0], place, property: 3 })
    : sheet(records, { first: 0, nx: 3, ny: 2, x, y, middle: 0, place, property: 1 });
  // The grid points of the laminate stand on its lower side, on its middle surface, or 0.05 below it.
  const top = onSolid ? 0 : PLIES / 2;
  const upper = sheet(records, { first: 1000, nx: 5, ny: 4, x, y: [0.02, 0.47], place, property: 2, offset,
    middle: isOffset || isCentred ? top + PLIES / 2 : top });
  const held = [0, 1, 2].flatMap((j) => (onSolid ? [0, 1] : [0]).map((k) => lower.node(0, j, k)));
  const loaded = lower.node(3, 1, onSolid ? 1 : 0);
  for (let j = 0; j <= 4; ++j) records.push(`PointForceLoad;2;${upper.node(5, j)};;0.01;-3.;0.2;1.`);
  records.push(...glued(lower.elements, upper.elements, 0.03),
    `SinglePointConstrList;1;${onSolid ? 123 : 123456};${held.join(";")}`,
    "LanczosEigenMethod;3;;;2", "LanczosEigenMethod;4;0.001;;1",
    ...(isOffset ? ["DesignVar;1;X;0.05;0.02;0.1", ...upper.elements.map((element, k) =>
      `DesignElemRelationLinear;${k + 1};ShellQuad4;${element};offset;;;;1;1.`)]
      : ["DesignVar;1;X;0.03;0.01;0.1", "DesignPropRelationLinear;1;CompProp;2;plyThickness(1);;;;1;1."]),
    `DesignRespStructural;10;U;Displacement;;;3;;${upper.node(5, 2)}`,
    `DesignRespStructural;11;V;Displacement;;;3;;${loaded}`,
    `DesignRespStructural;12;R;ConstraintForce;;;3;;${held[1]}`, "DesignRespStructural;13;F;Frequency;;;1");
  // The buckling solution takes no offset of the elements in ClassicFormulation: the laminate alone shows it.
  if (!isOffset) records.push("DesignRespStructural;14;B;BucklingFactor;;;1");
  return ["[executive]", "SolutionSequence;101", "[case]", "SinglePointConstrSelection;1", "ContactSelection;5",
    "SubcaseStart;1", "StaticLoadSelection;2", "SubcaseStart;2", "EigenMethodSelection;3",
    ...(isOffset ? [] : ["SubcaseStart;3", "EigenMethodSelection;4", "StaticSubcaseSelection;1"]),
    "[model]", ...records, ""].join("\n");
}

// The responses of the deck and their gradients at the value `x` of its variable, against central differences.
function checkGradients(text, options, x, { hasBuckling, count }) {
  oor.writeFile("/work/offset-glue.oos", text);
  const deck = oor.readModel("/work/offset-glue.oos", { strict: true });
  let problem;
  const values = (at) => {
    const point = problem.evaluate([at]);
    try {
      return new Map(point.values().responses.map((r) => [r.id, r.values[0]]));
    } finally { point.delete(); }
  };
  try {
    problem = solver.optimizationFromReader(oor, deck, {}, { analyses: { statics: [1], modes: [2],
      ...(hasBuckling ? { buckling: [3] } : {}) } }, options);
    const h = 1e-3 * x;
    const [plus, minus, at, near] = [values(x + h), values(x - h), values(x), values(x * (1 + 1e-13))];
    const point = problem.evaluate([x]);
    let gradients;
    try { gradients = point.gradients().responses; } finally { point.delete(); }
    assert.equal(gradients.length, count);
    for (const { id, values: [rate] } of gradients) {
      const expected = (plus.get(id) - minus.get(id)) / (2 * h);
      // the rounding of the differences beside a small rate: 1e-6 of the value over the variable
      const scale = Math.abs(expected) + 1e-2 * Math.abs(at.get(id) / x);
      assert.ok(Math.abs(rate - expected) <= 5e-5 * scale, `${RESPONSES[id]}: ${rate}, expected ${expected}`);
      assert.ok(Math.abs(near.get(id) / at.get(id) - 1) <= 1e-7,
        `${RESPONSES[id]}: ${near.get(id)} for a variable changed by its rounding, ${at.get(id)} without`);
    }
  } finally { problem?.delete(); deck.delete(); }
}

const VARIABLES = { ply: "a ply, bottomOffset given", "centred ply": "a ply, bottomOffset given and centred",
  offset: "its offset" };
for (const [elementFormulation, options] of FORMULATIONS)
  for (const [shape, place] of [["flat", flat], ["curved", cylinder(1)]])
    for (const onSolid of [false, true])
      for (const variable of Object.keys(VARIABLES))
        test(`2. a ${shape} laminate glued on ${onSolid ? "a solid" : "a sheet"}: the gradients with respect to ` +
          `${VARIABLES[variable]} (${elementFormulation})`, () => {
          const isPly = variable !== "offset";
          checkGradients(designText({ place, onSolid, variable, options }), options, isPly ? PLIES / 2 : 0.05,
            { hasBuckling: isPly, count: isPly ? 5 : 4 });
        });

// ---------------------------------------------------------------------------------------------------------------------
// 3. A laminate alone, centred by its given bottomOffset
//
// A cantilever of 0/90 plies compressed at its end, of 4 × 3 cells of each shell.

function laminateText(card, options) {
  const isQuadratic = card === "ShellQuad8" || card === "ShellTria6", isTriangle = card.startsWith("ShellTria");
  const step = isQuadratic ? 2 : 1, nx = 4 * step, ny = 3 * step;
  const node = (i, j) => 1 + i + (nx + 1) * j;
  const records = ["OrthoMat2D;1;140000.;10000.;0.3;5000.;5000.;3000.;1.e-6",
    `CompProp;2;${real(-PLIES / 2)};;;;;;;1;${real(PLIES / 2)};0.;;1;${real(PLIES / 2)};90.`, ...degreeOf(options)];
  const used = new Set();
  let element = 0;
  const add = (corners) => {
    const middles = !isQuadratic ? [] : corners.map(([i, j], k) => {
      const [m, n] = corners[(k + 1) % corners.length];
      return [(i + m) / 2, (j + n) / 2];
    });
    const nodes = [...corners, ...middles].map(([i, j]) => node(i, j));
    nodes.forEach((n) => used.add(n));
    records.push(`${card};${++element};2;${nodes.join(";")}`);
  };
  for (let j = 0; j < ny; j += step)
    for (let i = 0; i < nx; i += step) {
      const [a, b, c, d] = [[i, j], [i + step, j], [i + step, j + step], [i, j + step]];
      for (const corners of isTriangle ? [[a, b, c], [a, c, d]] : [[a, b, c, d]]) add(corners);
    }
  for (let j = 0; j <= ny; ++j)
    for (let i = 0; i <= nx; ++i)
      if (used.has(node(i, j))) records.push(`Node;${node(i, j)};;${real(i / nx)};${real(0.5 * j / ny)};0.`);
  const side = (i) => Array.from({ length: ny + 1 }, (_, j) => node(i, j)).filter((n) => used.has(n));
  records.push(`SinglePointConstrList;1;123456;${side(0).join(";")}`,
    ...side(nx).map((n) => `PointForceLoad;2;${n};;0.01;-3.;0.2;1.`),
    "LanczosEigenMethod;3;;;2", "LanczosEigenMethod;4;0.001;;1",
    "DesignVar;1;X;0.03;0.01;0.1", "DesignPropRelationLinear;1;CompProp;2;plyThickness(1);;;;1;1.",
    `DesignRespStructural;10;U;Displacement;;;3;;${node(nx, 0)}`,
    `DesignRespStructural;12;R;ConstraintForce;;;3;;${node(0, step)}`, "DesignRespStructural;13;F;Frequency;;;1",
    "DesignRespStructural;14;B;BucklingFactor;;;1");
  return ["[executive]", "SolutionSequence;101", "[case]", "SinglePointConstrSelection;1", "SubcaseStart;1",
    "StaticLoadSelection;2", "SubcaseStart;2", "EigenMethodSelection;3", "SubcaseStart;3", "EigenMethodSelection;4",
    "StaticSubcaseSelection;1", "[model]", ...records, ""].join("\n");
}

for (const [elementFormulation, options] of FORMULATIONS)
  for (const card of ["ShellQuad4", "ShellTria3", "ShellQuad8", "ShellTria6"])
    test(`3. a laminate of ${card} centred by its given bottomOffset: the gradients with respect to a ply ` +
      `(${elementFormulation})`, () => {
      checkGradients(laminateText(card, options), options, PLIES / 2, { hasBuckling: true, count: 4 });
    });
