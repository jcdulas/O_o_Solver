// The reading of the surface of the shells of the mixed hybrid formulation (docs/mixed-hybrid-formulation-spec.md,
// sections 4.4 and 10.5) and what its report says: the fold angle of the model makes a fold sharp where nothing
// declares it; a corner of the outline that no declaration keeps is rounded, with a warning that names its edges, and
// refused where the rounding leaves an element no angle; the kinks and roundings along edges read smooth are warnings;
// nothing depends on the corner an element starts from.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";

const MIXED = "MixedHybridFormulation";
// The results of a model must not depend on the corner its elements start from.
const INVARIANCE = 1e-8;

// A real as a model file writes it: with a decimal point or an exponent.
function real(value) {
  const text = String(value);
  return /[.eE]/.test(text) ? text : `${text}.`;
}

let deckCount = 0;

// Reads `text` as a model file, builds the model with the declarations `formulationGeometry` and runs `action(model)`.
function withModel(text, formulationGeometry, action) {
  const file = `/work/mixed-geometry-${++deckCount}.oos`;
  oor.writeFile(file, text);
  const deck = oor.readModel(file);
  try {
    const model = solver.modelFromReader(oor, deck, { elementFormulation: MIXED, formulationGeometry });
    try { return action(model); } finally { model.delete(); }
  } finally { deck.delete(); }
}

// The static run of `text`; an error diagnostic fails the case.
function solve(text, formulationGeometry) {
  return withModel(text, formulationGeometry, (model) => {
    const run = solver.run(model, "statics");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    return run;
  });
}

function table(run, kind) {
  const found = run.nodalTables.find((t) => t.kind === kind);
  assert.ok(found, `a ${kind} table`);
  return found;
}

// The sum of the support forces along z, with its sign changed: the pressure the plate carries.
function carried(run) {
  const forces = table(run, "singlePointConstrForces");
  let sum = 0;
  for (let row = 0; row < forces.ids.length; ++row) sum -= forces.values[6 * row + 2];
  return sum;
}

// The largest difference between two tables of the same grid points, over the largest value of the first.
function relativeDifference(first, second) {
  assert.deepEqual(Array.from(first.ids), Array.from(second.ids));
  let scale = 0, difference = 0;
  for (let i = 0; i < first.values.length; ++i) {
    assert.ok(Number.isFinite(first.values[i]) && Number.isFinite(second.values[i]), `value ${i} of ${first.kind}`);
    scale = Math.max(scale, Math.abs(first.values[i]));
    difference = Math.max(difference, Math.abs(first.values[i] - second.values[i]));
  }
  return difference / scale;
}

// The three orders of the grid points of a triangle that keep its orientation.
const turns = (grids) => [0, 1, 2].map((k) => [grids[k], grids[(k + 1) % 3], grids[(k + 2) % 3]]);

test("the curve that a mid-side grid point gives an outline edge of MixedHybridFormulation is not reported as a rounding", () => {
  // One ShellQuad8 on the unit square whose edge 2-3 bulges by 0.2 through its mid-side grid point: the parabola
  // leaves its chord by atan(4 × 0.2) = 38.7 degrees, as the model says.
  const lines = ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2", "DisplacementOutput;All", "[model]",
    "Node;1;;0.;0.;0.", "Node;2;;1.;0.;0.", "Node;3;;1.;1.;0.", "Node;4;;0.;1.;0.",
    "Node;5;;0.5;0.;0.", "Node;6;;1.2;0.5;0.", "Node;7;;0.5;1.;0.", "Node;8;;0.;0.5;0.",
    "ShellQuad8;1;1;1;2;3;4;5;6;7;8", "ShellProp;1;1;0.01;1;;1", "IsoMat;1;7.e10;;0.3;2700.",
    "SinglePointConstrList;1;123456;1;4", "PointForceLoad;2;2;;1.;0.;0.;1."];
  const run = solve(lines.join("\n") + "\n", {});
  assert.deepEqual(run.diagnostics.filter((d) => d.severity !== "information").map((d) => d.code), []);
  assert.doesNotMatch(run.diagnostics.find((d) => d.code === "geometry-report").text, /outline/);
});

// Two legs at 90 degrees along the x axis, one shell each: the leg z = 0 and the leg y = 0, clamped at x = 0, a force
// at the end of the fold. ShellQuad4, or ShellQuad8 with the mid-side grid points at the middle of their edges.
function angleSection(shape) {
  const lines = ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2", "DisplacementOutput;All", "[model]"];
  const corners = { 1: [0, 0, 0], 2: [1, 0, 0], 3: [1, 0.3, 0], 4: [0, 0.3, 0], 5: [1, 0, 0.3], 6: [0, 0, 0.3] };
  const node = (id, x) => lines.push(`Node;${id};;${x.map(real).join(";")}`);
  for (const [id, x] of Object.entries(corners)) node(id, x);
  const legs = [[1, 2, 3, 4], [1, 6, 5, 2]];
  const middles = new Map();
  let next = 10;
  legs.forEach((leg, e) => {
    const grids = [...leg];
    if (shape === "ShellQuad8")
      for (let k = 0; k < 4; ++k) {
        const [a, b] = [leg[k], leg[(k + 1) % 4]];
        const key = `${Math.min(a, b)}-${Math.max(a, b)}`;
        if (!middles.has(key)) {
          middles.set(key, ++next);
          node(next, corners[a].map((v, c) => 0.5 * (v + corners[b][c])));
        }
        grids.push(middles.get(key));
      }
    lines.push(`${shape};${e + 1};1;${grids.join(";")}`);
  });
  lines.push("ShellProp;1;1;0.01;1;;1", "IsoMat;1;7.e10;;0.3;2700.", "SinglePointConstrList;1;123456;1;4;6",
    "PointForceLoad;2;2;;1.;0.;0.;-1.");
  return lines.join("\n") + "\n";
}

test("the geometry report of MixedHybridFormulation says what a fold is read as: sharp by the fold angle or as declared, rounded or kinked when declared smooth", () => {
  const named = (run) => run.diagnostics.filter((d) => d.code === "geometry-kink" || d.code === "geometry-rounding");
  // Not declared: the fold angle of the model makes the fold sharp, and its kink is expected.
  for (const shape of ["ShellQuad4", "ShellQuad8"]) {
    const byAngle = named(solve(angleSection(shape), {}));
    assert.deepEqual(byAngle.map((d) => [d.code, d.severity]), [["geometry-kink", "information"]], shape);
    assert.match(byAngle[0].text, /differ by up to (89\.9|90\.0)\d* degrees \(sharp by the fold angle of the model\)$/);
  }
  // Declared sharp or raw: the same kink, with the declaration named.
  for (const [geometry, reason] of [[{ sharpEdges: [[1, 2]] }, "declared sharp"], [{ rawEdges: [[1, 2]] }, "declared raw"]]) {
    const declared = named(solve(angleSection("ShellQuad4"), geometry));
    assert.deepEqual(declared.map((d) => [d.code, d.severity]), [["geometry-kink", "information"]]);
    assert.match(declared[0].text, new RegExp(`differ by up to (89\\.9|90\\.0)\\d* degrees \\(${reason}\\)$`));
  }
  // Declared smooth: the reading rounds the fold of the ShellQuad4, 45 degrees from the plane of each leg along it.
  const rounded = named(solve(angleSection("ShellQuad4"), { smoothEdges: [[1, 2]] }));
  assert.ok(rounded.length >= 1, JSON.stringify(rounded));
  for (const d of rounded) assert.deepEqual([d.code, d.severity], ["geometry-rounding", "warning"], d.text);
  assert.match(rounded[0].text, /the surface read along the edge between grid points 1 and 2 turns by up to 4[0-9]\.\d+ degrees from the plane of the corners of its shells: a fold shallower than the fold angle of the model is rounded there/);
  assert.match(rounded[0].text, /declare sharp the edges along the fold \(formulationGeometry\.sharpEdges\), or raw when the fold is straight \(formulationGeometry\.rawEdges, or the shells: formulationGeometry\.rawElements\)/);
  // Mid-side grid points make every edge of the ShellQuad8 straight: declared smooth, the legs stay flat and the fold
  // is a kink, which the formulation takes as a fold whatever the declaration says.
  const kinked = named(solve(angleSection("ShellQuad8"), { smoothEdges: [[1, 2]] }));
  assert.deepEqual(kinked.map((d) => [d.code, d.severity]), [["geometry-kink", "warning"]], JSON.stringify(kinked));
  assert.match(kinked[0].text, /the normals of the 2 shells along the edge between grid points 1 and 2 differ by up to (89\.9|90\.0)\d* degrees and the edge is read smooth/);
  assert.match(kinked[0].text, /declare the edge sharp \(formulationGeometry\.sharpEdges\), or raw when the fold is straight \(formulationGeometry\.rawEdges\)/);
  assert.match(kinked[0].text, /give the shells mid-side nodes, or declare the shells raw \(formulationGeometry\.rawElements/);
  // The curve of that edge is given by its mid-side grid point: no normal is read at its ends, and none is asked.
  assert.doesNotMatch(kinked[0].text, /give the normals of the surface/);
});

test("the SurfaceEdge, SurfaceFacet and SurfaceLine cards of a deck declare the geometry of MixedHybridFormulation, and the program wins where both name an edge", () => {
  const named = (run) => run.diagnostics.filter((d) => d.code === "geometry-kink" || d.code === "geometry-rounding");
  const refusal = (text, geometry) => withModel(text, geometry, (model) => {
    try { solver.run(model, "statics"); } catch (error) { return error.message; }
    return "";
  });
  const angle = angleSection("ShellQuad4");
  // no declaration at all: refused, and the message names the cards and the parameter
  const missing = refusal(angle, undefined);
  assert.match(missing, /geometry-declarations-missing/);
  assert.match(missing, /SurfaceEdge, SurfaceFacet and SurfaceLine cards of the deck/);
  assert.match(missing, /the model parameter GeometryDeclarations with the value Given/);
  // the parameter alone is the empty declaration: the fold angle decides
  const prepared = named(solve(angle + "Parameter;GeometryDeclarations;Given\n", undefined));
  assert.match(prepared[0].text, /\(sharp by the fold angle of the model\)$/);
  // the cards: raw, smooth (the fold is rounded), sharp for one side
  assert.match(named(solve(angle + "SurfaceEdge;1;1;2;Raw\n", undefined))[0].text, /\(declared raw\)$/);
  assert.match(named(solve(angle + "SurfaceEdge;1;2;1;Sharp;2\n", undefined))[0].text, /\(declared sharp\)$/);
  const smooth = named(solve(angle + "SurfaceEdge;1;1;2;Smooth\n", undefined));
  assert.deepEqual([smooth[0].code, smooth[0].severity], ["geometry-rounding", "warning"]);
  // a facet: the four edges of the first shell are raw
  assert.match(solve(angle + "SurfaceFacet;1\n", undefined).diagnostics.find((d) => d.code === "geometry-report").text,
    /4 declared raw/);
  // the program wins on the edge it names: sharp, not the smooth of the deck, and no conflict
  const won = named(solve(angle + "SurfaceEdge;1;1;2;Smooth\n", { sharpEdges: [[1, 2]] }));
  assert.deepEqual(won.map((d) => [d.code, d.severity]), [["geometry-kink", "information"]]);
  assert.match(won[0].text, /\(declared sharp\)$/);
  // two cards of the deck that give one edge two states are refused, and so is a card that names no edge
  assert.match(refusal(angle + "SurfaceEdge;1;1;2;Smooth\nSurfaceEdge;2;2;1;Sharp\n", undefined),
    /geometry-declaration-conflict/);
  assert.match(refusal(angle + "SurfaceEdge;1;1;3;Sharp\n", undefined), /geometry-declaration-unknown/);
  assert.match(refusal(angle + "SurfaceLine;1;1;3\n", undefined), /geometry-declaration-unknown/);
  // the lines of the corner of the outline ended by two cards: the plate carries its area
  const ended = solve(cornerPlate() + "SurfaceLine;1;3;7\nSurfaceLine;2;8;7\n", undefined);
  assert.ok(Math.abs(carried(ended) - 3) < 1e-9, `carried ${carried(ended)}, area 3`);
  assert.deepEqual(ended.diagnostics.filter((d) => d.severity !== "information"), []);
  // a continuation in the deck: the outline goes on round the corner, as the reading takes it without a declaration
  const continued = refusal(cornerPlate() + "SurfaceLine;1;3;7;8\n", undefined);
  assert.match(continued, /degenerate-geometry/);
});

test("the table of the edges read by MixedHybridFormulation gives the state of every edge, where it comes from and its angles", () => {
  const edgesOf = (text, geometry, options) => {
    const file = `/work/mixed-geometry-edges-${++deckCount}.oos`;
    oor.writeFile(file, text);
    const deck = oor.readModel(file);
    try {
      const model = solver.modelFromReader(oor, deck, options ?? { elementFormulation: MIXED, formulationGeometry: geometry });
      try { return model.surfaceEdges(); } finally { model.delete(); }
    } finally { deck.delete(); }
  };
  const rowOf = (edges, a, b) => {
    for (let row = 0; row < edges.grid1.length; ++row)
      if (edges.grid1[row] === a && edges.grid2[row] === b)
        return { surface: edges.surface[row], state: edges.state[row], origin: edges.origin[row],
          angle: edges.angle[row], kink: edges.kink[row], rounding: edges.rounding[row] };
    return null;
  };
  const text = angleSection("ShellQuad4");
  // the fold 1-2 between the two legs, and the outline
  const byAngle = edgesOf(text, {});
  assert.equal(byAngle.grid1.length, 7, "seven edges");
  const fold = rowOf(byAngle, 1, 2);
  assert.deepEqual([fold.surface, fold.state, fold.origin], ["Shells", "Sharp", "Angle"]);
  assert.ok(Math.abs(fold.angle - 90) < 1e-6 && Math.abs(fold.kink - 90) < 1e-4 && fold.rounding < 1e-6, JSON.stringify(fold));
  const outline = rowOf(byAngle, 2, 3);
  assert.deepEqual([outline.state, outline.origin, outline.angle, outline.kink], ["Smooth", "Outline", 0, 0]);
  // declared: raw, sharp, and smooth, which rounds the fold by 45 degrees
  assert.deepEqual([rowOf(edgesOf(text, { rawEdges: [[1, 2]] }), 1, 2)].map((r) => [r.state, r.origin]), [["Raw", "Declared"]]);
  assert.deepEqual([rowOf(edgesOf(text, { sharpEdges: [[1, 2]] }), 1, 2)].map((r) => [r.state, r.origin]), [["Sharp", "Declared"]]);
  const smooth = rowOf(edgesOf(text, { smoothEdges: [[1, 2]] }), 1, 2);
  assert.deepEqual([smooth.state, smooth.origin], ["Smooth", "Declared"]);
  assert.ok(Math.abs(smooth.angle - 90) < 1e-6 && smooth.rounding > 40 && smooth.rounding < 50, JSON.stringify(smooth));
  // a raw element: its edges that nothing else declares
  const facet = edgesOf(text, { rawElements: [1] });
  assert.deepEqual([rowOf(facet, 1, 2)].map((r) => [r.state, r.origin]), [["Raw", "RawElement"]]);
  // without any declaration the model is refused by the analyses, and the table still shows what the angle decides
  assert.deepEqual([rowOf(edgesOf(text, undefined), 1, 2)].map((r) => [r.state, r.origin]), [["Sharp", "Angle"]]);
  // another formulation reads no surface from the mesh
  const classic = edgesOf(text, undefined, {});
  assert.deepEqual([classic.grid1.length, classic.state.length, classic.angle.length], [0, 0, 0]);
});

// A strip of `cells` ShellQuad4 round a quarter of a cylinder of radius 1 along x, clamped along one generator and
// pushed along the other; `angle`: the model's ShellNormalAngle, when it is given.
function quarterCylinder(cells, angle) {
  const lines = ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2", "DisplacementOutput;All", "[model]"];
  if (angle !== undefined) lines.push(`Parameter;ShellNormalAngle;${real(angle)}`);
  const node = (i, j) => 1 + 2 * j + i;
  for (let j = 0; j <= cells; ++j) {
    const theta = (0.5 * Math.PI * j) / cells;
    for (const i of [0, 1]) lines.push(`Node;${node(i, j)};;${real(0.5 * i)};${Math.sin(theta)};${Math.cos(theta)}`);
  }
  for (let j = 0; j < cells; ++j)
    lines.push(`ShellQuad4;${j + 1};1;${node(0, j)};${node(1, j)};${node(1, j + 1)};${node(0, j + 1)}`);
  lines.push("ShellProp;1;1;0.01;1;;1", "IsoMat;1;7.e10;;0.3;2700.", `SinglePointConstrList;1;123456;${node(0, 0)};${node(1, 0)}`,
    `PointForceLoad;2;${node(0, cells)};;1.;0.;0.;-1.`);
  return { text: lines.join("\n") + "\n", generators: Array.from({ length: cells - 1 }, (_, k) => [node(0, k + 1), node(1, k + 1)]) };
}

test("a curved mesh of MixedHybridFormulation coarser than the fold angle is read as facets, with a warning for each of its edges, unless declared smooth or given a larger angle", () => {
  const byAngle = (run) => run.diagnostics.filter((d) => d.code === "geometry-fold-by-angle");
  const tip = (run, model) => {
    const displacements = table(run, "displacements");
    const row = Array.from(displacements.ids).indexOf(1 + 2 * model.cells);
    return displacements.values[6 * row + 2];
  };
  // three cells of 30 degrees: above the default angle of 20 degrees
  const coarse = { ...quarterCylinder(3), cells: 3 };
  const faceted = solve(coarse.text, {});
  const warnings = byAngle(faceted);
  assert.deepEqual(warnings.map((d) => d.severity), ["warning", "warning"], JSON.stringify(faceted.diagnostics));
  assert.match(warnings[0].text, /differ by 30\.0\d* degrees at a grid point, more than the fold angle of the model \(ShellNormalAngle\)/);
  assert.match(warnings[0].text, /declare the edge smooth \(formulationGeometry\.smoothEdges\) or refine the mesh/);
  assert.match(faceted.diagnostics.find((d) => d.code === "geometry-report").text,
    /2 sharp \(2 by the fold angle of the model alone\).*2 edges are sharp by the fold angle alone with an angle under 40\.0\d* degrees/);
  // declared smooth, or under a larger angle: the same round surface, and no warning
  const declared = solve(coarse.text, { smoothEdges: coarse.generators });
  const wider = solve(quarterCylinder(3, 45).text, {});
  for (const run of [declared, wider]) {
    assert.deepEqual(byAngle(run), []);
    assert.deepEqual(run.diagnostics.filter((d) => d.severity !== "information"), []);
  }
  assert.ok(Math.abs(tip(wider, coarse) / tip(declared, coarse) - 1) < 1e-12, "the angle or the declaration: one reading");
  assert.ok(Math.abs(tip(faceted, coarse) / tip(declared, coarse) - 1) > 1e-3, "facets are another structure");
  // declared sharp: the facets are what the model means, and nothing is warned
  const sharp = solve(coarse.text, { sharpEdges: coarse.generators });
  assert.deepEqual(byAngle(sharp), []);
  assert.ok(Math.abs(tip(sharp, coarse) / tip(faceted, coarse) - 1) < 1e-12, "declared sharp: the facets of the angle");
  // six cells of 15 degrees: under the angle, round without a declaration
  const fine = solve(quarterCylinder(6).text, {});
  assert.deepEqual(fine.diagnostics.filter((d) => d.severity !== "information"), []);
  assert.match(fine.diagnostics.find((d) => d.code === "geometry-report").text, /0 sharp/);
});

// A flat plate whose outline turns into the plate at grid point 7 (cells dx × dy), under a unit pressure, clamped at
// grid points 2 and 3:
//   10 - 11 - 12     the cell 2-3-7-6 is cut in two ShellTria3 along 2-7, written from the corners `first` and
//    |    |    |     `second`; the cells above are ShellQuad4. The outline turns between its edges 3-7 and 7-8, and
//    6 -  7 -  8     three elements have grid point 7: the reading takes the outline round the corner unless one of
//    |  / |          these edges is declared raw.
//    2 -  3
function cornerPlate({ dx = 1, dy = 1, first = [2, 3, 7], second = [2, 7, 6] } = {}) {
  const lines = ["[executive]", "SolutionSequence;101", "[case]", "DisplacementOutput;All",
    "SinglePointConstrForceOutput;All", "SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2",
    "[model]"];
  const at = { 2: [1, 0], 3: [2, 0], 6: [1, 1], 7: [2, 1], 8: [3, 1], 10: [1, 2], 11: [2, 2], 12: [3, 2] };
  for (const [id, [i, j]] of Object.entries(at)) lines.push(`Node;${id};;${real(i * dx)};${real(j * dy)};0.`);
  lines.push(`ShellTria3;1;1;${first.join(";")}`, `ShellTria3;2;1;${second.join(";")}`, "ShellQuad4;3;1;6;7;11;10",
    "ShellQuad4;4;1;7;8;12;11", "ShellProp;1;1;0.01;1;;1", "IsoMat;1;7.e10;;0.3;2700.",
    "SinglePointConstrList;1;123456;2;3", "ShellPressureLoad;2;1.;1;2;3;4");
  return lines.join("\n") + "\n";
}

const CORNER_EDGES = [[3, 7], [7, 8]];
// The two triangles of cornerPlate written from each of their three corners.
const TRIANGLE_STARTS = turns([2, 3, 7]).map((first, k) => [first, turns([2, 7, 6])[k]]);
const outlineRoundings = (run) =>
  run.diagnostics.filter((d) => d.code === "geometry-rounding" && /outline/.test(d.text));

test("a corner of the outline that the reading closes on a triangle of MixedHybridFormulation is refused, from every starting corner", () => {
  // Square cells: the outline edge 3-7, rounded, leaves grid point 7 along the diagonal 7-2 of the first triangle,
  // which has no angle left there. Its normal at that corner is 0 / 0: the results were NaN, or not, with the corner
  // the triangle started from.
  for (const [first, second] of TRIANGLE_STARTS)
    withModel(cornerPlate({ first, second }), {}, (model) => {
      // the run stops before the assembly, on the one problem of the first triangle
      let refusal = "";
      try { solver.run(model, "statics"); } catch (error) { refusal = error.message; }
      assert.match(refusal, /the model has 1 problem /, `${first} / ${second}`);
      assert.match(refusal, /error \[degenerate-geometry\] ShellTria3 1: the edges of the shell from grid point 7 /);
      assert.match(refusal, /are tangent to each other at grid point 7 as the mesh is read, or cross there/);
      assert.match(refusal, /declare raw \(formulationGeometry\.rawEdges\) the edges read curved at grid point 7: /);
      assert.match(refusal, /: the edge between grid points 3 and 7, the edge between grid points 7 and 8$/m);
    });
});

test("a corner of the outline of MixedHybridFormulation declared raw is kept: the plate carries its area, from every starting corner", () => {
  let reference = null;
  for (const [first, second] of TRIANGLE_STARTS) {
    const run = solve(cornerPlate({ first, second }), { rawEdges: CORNER_EDGES });
    assert.ok(Math.abs(carried(run) - 3) < 1e-9, `carried ${carried(run)}, area 3`);
    assert.deepEqual(run.diagnostics.filter((d) => d.severity !== "information"), []);
    reference ??= run;
    for (const kind of ["displacements", "singlePointConstrForces"]) {
      const difference = relativeDifference(table(reference, kind), table(run, kind));
      assert.ok(difference < INVARIANCE, `${kind} from ${first} / ${second}: ${difference}`);
    }
  }
});

test("a corner of the outline of MixedHybridFormulation whose line is declared ended is kept, from every starting corner", () => {
  // The line of the outline edge 3-7 ends at grid point 7, and so does that of the edge 8-7: no edge is raw, and the
  // plate carries its area as with the two edges declared raw.
  const raw = solve(cornerPlate(), { rawEdges: CORNER_EDGES });
  for (const [first, second] of TRIANGLE_STARTS) {
    const run = solve(cornerPlate({ first, second }), { lineEnds: [[3, 7], [8, 7]] });
    assert.ok(Math.abs(carried(run) - 3) < 1e-9, `carried ${carried(run)}, area 3`);
    assert.deepEqual(run.diagnostics.filter((d) => d.severity !== "information"), []);
    assert.match(run.diagnostics.find((d) => d.code === "geometry-report").text, /0 declared raw/);
    for (const kind of ["displacements", "singlePointConstrForces"]) {
      const difference = relativeDifference(table(raw, kind), table(run, kind));
      assert.ok(difference < INVARIANCE, `${kind} from ${first} / ${second}: ${difference}`);
    }
  }
});

test("a rounded corner of the outline of MixedHybridFormulation that leaves its shells an angle is solved with warnings that name its edges", () => {
  // Cells 2 × 1: the rounded edge 3-7 stays short of the diagonal 7-2. The plate is solved, without the area between
  // the two rounded edges and their chords (5.0365 of 6), and the report names the edge that leaves its chord most
  // (the other, at 26.57 degrees, is below the angle a smooth outline may reach).
  let reference = null;
  for (const [first, second] of TRIANGLE_STARTS) {
    const run = solve(cornerPlate({ dx: 2, first, second }), {});
    assert.ok(Math.abs(carried(run) - 5.036504591) < 1e-8, `carried ${carried(run)}`);
    const warnings = outlineRoundings(run);
    assert.deepEqual(warnings.map((d) => d.severity), ["warning"], JSON.stringify(run.diagnostics));
    const texts = warnings.map((d) => d.text).join(" | ");
    assert.match(texts, /along the edge between grid points 7 and 8 is read as a curve that leaves the chord of the edge by up to 63\.43\d+ degrees/);
    for (const warning of warnings)
      assert.match(warning.text, /declare raw the outline edges that meet there \(formulationGeometry\.rawEdges\)/);
    const report = run.diagnostics.find((d) => d.code === "geometry-report");
    assert.match(report.text, /the outline read leaves the chord of an edge by up to 63\.43\d+ degrees, along the edge between grid points 7 and 8/);
    assert.match(report.text, /0 kinks and 0 roundings along edges that the reading takes as smooth, and of 1 rounded edges of the outline/);
    reference ??= run;
    for (const kind of ["displacements", "singlePointConstrForces"]) {
      const difference = relativeDifference(table(reference, kind), table(run, kind));
      assert.ok(difference < INVARIANCE, `${kind} from ${first} / ${second}: ${difference}`);
    }
  }
  // Declared raw: the area, and nothing to name.
  const declared = solve(cornerPlate({ dx: 2 }), { rawEdges: CORNER_EDGES });
  assert.ok(Math.abs(carried(declared) - 6) < 1e-9, `carried ${carried(declared)}, area 6`);
  assert.deepEqual(declared.diagnostics.filter((d) => d.severity !== "information"), []);
  assert.doesNotMatch(declared.diagnostics.find((d) => d.code === "geometry-report").text, /outline/);
});

// ---------------------------------------------------------------------------------------------------------------------
// A mesh transition on a boundary that goes straight on (spec section 4.4): three quadrilaterals at a grid point of
// a straight outline or junction are not a re-entrant corner.

// A flat skin of 3 × 2 unit quadrilaterals in the plane z = 0 with a flat rib under its middle line (the plane
// y = 0, 1.2 deep), clamped at the end x = 3, under its weight. `transition`: the rib has one element across its
// depth at the clamped end and two at the free end, with three quadrilaterals at grid point 3 of the junction.
function ribbedSkin(transition) {
  const lines = ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2", "DisplacementOutput;All", "[model]", "ShellProp;1;1;0.01;1;;1",
    "IsoMat;1;7.e10;;0.3;2700.", "GravityLoad;2;;9.81;0.;0.;-1."];
  const node = (id, x, y, z) => lines.push(`Node;${id};;${real(x)};${real(y)};${real(z)}`);
  const quad = (id, corners) => lines.push(`ShellQuad4;${id};1;${corners.join(";")}`);
  // the skin: grid point 1 + 3 i + j at (i, j − 1, 0)
  const skin = (i, j) => 1 + 3 * i + j;
  for (let i = 0; i <= 3; ++i)
    for (let j = 0; j <= 2; ++j) node(skin(i, j), i, j - 1, 0);
  for (let i = 0; i < 3; ++i)
    for (let j = 0; j < 2; ++j) quad(1 + 2 * i + j, [skin(i, j), skin(i + 1, j), skin(i + 1, j + 1), skin(i, j + 1)]);
  const top = (i) => skin(i, 1);
  const held = [skin(3, 0), skin(3, 1), skin(3, 2)];
  if (transition) {
    node(20, 0, 0, -0.6); node(21, 0, 0, -1.2); node(22, 0.5, 0, -0.6); node(23, 0.5, 0, -1.2);
    node(24, 1, 0, -1.2); node(25, 2, 0, -1.2); node(26, 3, 0, -1.2);
    quad(11, [20, 22, top(1), top(0)]); quad(12, [21, 23, 22, 20]); quad(13, [top(1), 22, 23, 24]);
    quad(14, [24, 25, top(2), top(1)]); quad(15, [25, 26, top(3), top(2)]);
    held.push(26);
  } else {
    for (let i = 0; i <= 3; ++i) { node(20 + 2 * i, i, 0, -0.6); node(21 + 2 * i, i, 0, -1.2); }
    for (let i = 0; i < 3; ++i) {
      quad(11 + 2 * i, [20 + 2 * i, 22 + 2 * i, top(i + 1), top(i)]);
      quad(12 + 2 * i, [21 + 2 * i, 23 + 2 * i, 22 + 2 * i, 20 + 2 * i]);
    }
    held.push(26, 27);
  }
  for (const id of held) lines.push(`SinglePointConstrList;1;123456;${id}`);
  return lines.join("\n") + "\n";
}

test("a mesh transition of the rib on its junction with a skin of MixedHybridFormulation leaves the junction straight", () => {
  // Everything is plane: no kink, no rounding, and the skin answers as it does over the regular rib. Read as a
  // re-entrant corner of the rib, the three quadrilaterals at the junction bent it towards the mesh line inside the
  // rib (kinks of 27 degrees between coplanar shells of the skin, a deflection seven times too small).
  const deflection = (transition) => {
    const run = solve(ribbedSkin(transition), {});
    const warnings = run.diagnostics.filter((d) => d.severity === "warning");
    assert.deepEqual(warnings.map((d) => d.code), [], JSON.stringify(warnings));
    const displacements = table(run, "displacements");
    return displacements.values[6 * Array.from(displacements.ids).indexOf(1) + 2];
  };
  const [regular, withTransition] = [deflection(false), deflection(true)];
  assert.ok(Math.abs(withTransition / regular - 1) < 0.02,
    `corner deflection ${withTransition} with the transition, ${regular} over the regular rib`);
});

test("a re-entrant corner of three ShellQuad4 of MixedHybridFormulation beside a triangle of another surface is kept", () => {
  // An L of three unit quadrilaterals in the plane z = 0 (its re-entrant corner at grid point 5, the origin) with a
  // web of four triangles through the line y = 0. The side of the L has quadrilaterals only at grid point 5: it is read
  // as between quadrilaterals (each edge of the outline goes on into the L), whatever the web is made of, and the
  // L carries the pressure on its area of 3. Read by the rule of the grid points that have a triangle, the outline
  // went round the corner (a rounding of 42 degrees).
  const pressure = 100.0;
  const lines = ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2", "DisplacementOutput;All", "SinglePointConstrForceOutput;All", "[model]",
    "ShellProp;1;1;0.01;1;;1", "IsoMat;1;7.e10;;0.3;2700."];
  // grid point 1 + 3 i + j at (i − 1, j − 1, 0); the quadrant x < 0, y > 0 has no element
  const id = (i, j) => 1 + 3 * i + j;
  for (let i = 0; i <= 2; ++i)
    for (let j = 0; j <= 2; ++j)
      if (!(i === 0 && j === 2)) lines.push(`Node;${id(i, j)};;${real(i - 1)};${real(j - 1)};0.`);
  let element = 0;
  for (const [i, j] of [[0, 0], [1, 0], [1, 1]]) {
    lines.push(`ShellQuad4;${++element};1;${id(i, j)};${id(i + 1, j)};${id(i + 1, j + 1)};${id(i, j + 1)}`,
      `ShellPressureLoad;2;${real(pressure)};${element}`);
  }
  // the web: two triangles under the line y = 0 and two above it, so that both edges of the L along it are junctions
  const [centre, before, after] = [id(1, 1), id(0, 1), id(2, 1)];
  lines.push("Node;20;;0.;0.;-1.", "Node;21;;0.;0.;1.", `ShellTria3;11;1;${centre};${after};20`,
    `ShellTria3;12;1;${centre};20;${before}`, `ShellTria3;13;1;${centre};${before};21`,
    `ShellTria3;14;1;${centre};21;${after}`);
  for (const j of [0, 1, 2]) lines.push(`SinglePointConstrList;1;123456;${id(2, j)}`);
  const run = solve(lines.join("\n") + "\n", {});
  const warnings = run.diagnostics.filter((d) => d.severity === "warning");
  assert.deepEqual(warnings.map((d) => d.code), [], JSON.stringify(warnings));
  assert.ok(Math.abs(carried(run) / (3 * pressure) - 1) < 1e-9, `the L carries ${carried(run)}`);
});

// ---- the declared normals (formulationGeometry.normals, the ShellNormal cards) ----------------------------------

// A strip of `cells` ShellQuad4 over a quarter of a cylinder of radius 1 along x, of length 0.5, clamped on the
// generator θ = 0 and loaded at the other: grid points 1 + 2 j and 2 + 2 j at the angle θ_j = j π / (2 cells).
// Returns the model file and the normals of the cylinder at its grid points, as [g, nx, ny, nz].
function cylinderStrip(cells) {
  const lines = ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2", "DisplacementOutput;All", "[model]", "ShellProp;1;1;0.01;1;;1",
    "IsoMat;1;7.e10;;0.3;2700."];
  const angle = (j) => 0.5 * Math.PI * j / cells;
  for (let j = 0; j <= cells; ++j)
    for (const [k, x] of [[1, 0], [2, 0.5]])
      lines.push(`Node;${k + 2 * j};;${real(x)};${real(Math.sin(angle(j)))};${real(Math.cos(angle(j)))}`);
  for (let j = 0; j < cells; ++j)
    lines.push(`ShellQuad4;${j + 1};1;${1 + 2 * j};${2 + 2 * j};${4 + 2 * j};${3 + 2 * j}`);
  lines.push("SinglePointConstrList;1;123456;1;2", `PointForceLoad;2;${1 + 2 * cells};;1.;0.;1.;0.`,
    `PointForceLoad;2;${2 + 2 * cells};;1.;0.;1.;0.`);
  const normals = [];
  for (let j = 0; j <= cells; ++j)
    for (const k of [1, 2]) normals.push([k + 2 * j, 0, Math.sin(angle(j)), Math.cos(angle(j))]);
  return { text: lines.join("\n") + "\n", normals };
}

// The ShellNormal records of declared normals [g, nx, ny, nz] or [g, nx, ny, nz, element], in the basic system.
const normalRecords = (normals) => normals
  .map(([g, x, y, z, element]) => `ShellNormal;${g};;${real(x)};${real(y)};${real(z)}${element ? `;${element}` : ""}\n`)
  .join("");

// The message of the refusal of a static run of `text` ("" when it runs).
function refusalOf(text, formulationGeometry) {
  return withModel(text, formulationGeometry, (model) => {
    try { solver.run(model, "statics"); } catch (error) { return error.message; }
    return "";
  });
}

// Reads `text` as a model file, builds the model with the classic shells and runs `action(model)`.
function withClassicModel(text, action) {
  const file = `/work/mixed-geometry-${++deckCount}.oos`;
  oor.writeFile(file, text);
  const deck = oor.readModel(file);
  try {
    const model = solver.modelFromReader(oor, deck);
    try { return action(model); } finally { model.delete(); }
  } finally { deck.delete(); }
}

// The static run of `text` with the classic shells; an error diagnostic fails the case.
function classicRun(text) {
  return withClassicModel(text, (model) => {
    const run = solver.run(model, "statics");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    return run;
  });
}

const reportOf = (run) => run.diagnostics.find((d) => d.code === "geometry-report").text;
const warningsOf = (run) => run.diagnostics.filter((d) => d.severity === "warning");

test("the normals declared for the shells of MixedHybridFormulation are optional, and the report says what takes them", () => {
  const { text, normals } = cylinderStrip(6);
  const fromMesh = solve(text, {});
  assert.doesNotMatch(reportOf(fromMesh), /declared normal/);
  // The cylinder is read exactly from its mesh lines: its normals declared change nothing, in either sense and
  // whatever their length. An element turns by 15 degrees: its normal at a corner is 7.5 degrees from the cylinder's.
  const taken = /; 24 corners of shells take the declared normal of their grid point, up to 7\.5\d+ degrees from the normal of their shell there \(element \d+ at grid point \d+\)/;
  for (const scale of [1, -2.5]) {
    const declared = solve(text, { normals: normals.map(([g, ...n]) => [g, ...n.map((v) => scale * v)]) });
    assert.match(reportOf(declared), taken);
    assert.deepEqual(warningsOf(declared), []);
    const difference = relativeDifference(table(fromMesh, "displacements"), table(declared, "displacements"));
    assert.ok(difference < 1e-6, `displacements changed by ${difference}`);
  }
  // some of the grid points only: the others keep the normal read
  const partial = solve(text, { normals: normals.filter(([g]) => g % 4 === 1) });
  assert.match(reportOf(partial), /; 6 corners of shells take/);
});

test("the ShellNormal cards of a deck are the declared normals of MixedHybridFormulation, and the program wins at the grid points it names", () => {
  const { text, normals } = cylinderStrip(6);
  const byProgram = solve(text, { normals });
  // the cards alone declare nothing of the geometry: a deck of the classic shells has them too
  assert.match(refusalOf(text + normalRecords(normals), undefined), /geometry-declarations-missing/);
  const byDeck = solve(text + normalRecords(normals), {});
  assert.match(reportOf(byDeck), /; 24 corners of shells take the declared normal/);
  assert.ok(relativeDifference(table(byProgram, "displacements"), table(byDeck, "displacements")) < 1e-9);
  // a card with a zero vector gives no normal
  assert.match(reportOf(solve(text + "ShellNormal;7\n" + normalRecords(normals.filter(([g]) => g !== 7)), {})),
    /; 22 corners of shells take/);
  // a card 60 degrees off at grid point 7 is refused; the program's normal there replaces it
  const off = `ShellNormal;7;;0.;${real(Math.sin(-Math.PI / 12))};${real(Math.cos(-Math.PI / 12))}\n`;
  assert.match(refusalOf(text + off, {}), /geometry-declaration-conflict/);
  const won = solve(text + off, { normals: normals.filter(([g]) => g === 7) });
  assert.match(reportOf(won), /; 2 corners of shells take/);
});

test("a declared normal of MixedHybridFormulation far from the normal of its shell is used with a warning, and refused beyond 45 degrees", () => {
  const { text, normals } = cylinderStrip(6);
  // grid point 7 (θ = 45 degrees) turned about x by `degrees` towards the clamped generator
  const turned = (degrees) => normals.map(([g, x, y, z]) => {
    if (g !== 7) return [g, x, y, z];
    const [c, s] = [Math.cos(degrees * Math.PI / 180), Math.sin(degrees * Math.PI / 180)];
    return [g, x, c * y - s * z, s * y + c * z];
  });
  // 20 degrees from the surface: 12.5 degrees from the normal of element 3 there, 27.5 from that of element 4
  // (a normal that is not the surface's also kinks the edges around it, which the report names)
  const far = warningsOf(solve(text, { normals: turned(20) })).filter((d) => d.code === "geometry-normal-far");
  assert.deepEqual(far.map((d) => [d.card, d.id]), [["Node", 7]]);
  assert.match(far[0].text, /1 declared normals are more than 20\.0+ degrees \(the fold angle of the model\) from the normal of a shell that takes them at their grid point: the farthest is at grid point 7, 27\.5\d* degrees from the normal of element 4 there\. The declared normals are used/);
  // 60 degrees from the surface: more than 45 degrees from the normal of each of the two shells there
  const refused = refusalOf(text, { normals: turned(60) });
  assert.match(refused, /the model has 2 problems/);
  assert.match(refused, /error \[geometry-declaration-conflict\] Node 7: expected a declared normal within 45\.0+ degrees of the normal of each shell that takes it at its grid point, found the normal at grid point 7 52\.5\d* degrees from that of element 3 there; check the grid point and the coordinate system of the normal \(the basic system\), or name the element of the side it is meant for/);
});

test("the normals declared at a fold of MixedHybridFormulation are given side by side", () => {
  // the two legs of angleSection: element 1 in the plane z = 0, element 2 in the plane y = 0, the fold from 1 to 2
  const text = angleSection("ShellQuad4");
  const [z, y] = [[0, 0, 1], [0, 1, 0]];
  // one normal for the two sides of the fold
  assert.match(refusalOf(text, { normals: [[1, ...z]] }), /error \[geometry-declaration-conflict\] Node 1: expected a normal declared without an element at a grid point where the surface of the shells does not fold, found grid point 1, where sharp or raw edges, a junction or the outline part the shells into several sides; declare one normal for each side, with an element of that side/);
  // one normal for each side, and one for a grid point of one leg
  const sides = solve(text, { normals: [[1, ...z, 1], [1, ...y, 2], [2, ...z, 1], [2, ...y, 2], [3, ...z]] });
  assert.match(reportOf(sides), /; 5 corners of shells take the declared normal of their grid point, up to 0\.0+ degrees/);
  assert.deepEqual(warningsOf(sides), []);
  // the same by ShellNormal records, whose last field is the shell element of the side: two cards at grid point 1
  const records = "ShellNormal;1;;0.;0.;1.;1\nShellNormal;1;;0.;1.;0.;2\nShellNormal;3;;0.;0.;1.\n";
  const byRecords = solve(text + records, {});
  assert.match(reportOf(byRecords), /; 3 corners of shells take the declared normal of their grid point, up to 0\.0+ degrees/);
  assert.deepEqual(warningsOf(byRecords), []);
  assert.match(refusalOf(text + "ShellNormal;1;;0.;0.;1.\n", {}), /geometry-declaration-conflict/);
  // the classic shells take the same cards, each for the side of its element: each leg has the normal of its plane
  // at the fold, as without the cards (a fold of 90 degrees, which the shell normal angle parts already)
  const [withCards, without] = [classicRun(text + records), classicRun(text)];
  assert.ok(relativeDifference(table(without, "displacements"), table(withCards, "displacements")) < 1e-12);
  // two normals for one side
  assert.match(refusalOf(text, { normals: [[3, ...z], [3, 0, 0.2, 1, 1]] }),
    /error \[geometry-declaration-conflict\] Node 3: expected one normal for each side of the surface at a grid point, found a second normal at grid point 3 for the side of element 1, 11\.3\d* degrees from the first/);
});

test("a declared normal of MixedHybridFormulation that names nothing of the model is refused", () => {
  const text = angleSection("ShellQuad8");
  const z = [0, 0, 1];
  // a grid point the model does not have
  assert.match(refusalOf(text, { normals: [[99, ...z]] }), /error \[geometry-declaration-unknown\]: expected each declared normal at a grid point of the model, found grid point 99; correct the declaration/);
  // an element that has no corner at the grid point
  assert.match(refusalOf(angleSection("ShellQuad4"), { normals: [[3, ...z, 2]] }), /error \[geometry-declaration-unknown\]: expected the element of a declared normal to be a shell of MixedHybridFormulation with a corner at its grid point, found element 2 for the normal at grid point 3, where it has no corner/);
  // The edges of a ShellQuad8 are the parabolas through its mid-side grid points, whatever the normals at their
  // ends: neither a normal at a mid-side grid point nor one at a corner is taken, and the report counts none.
  const midSide = solve(text, { normals: [[3, ...z], [12, ...z]] });
  assert.deepEqual(warningsOf(midSide).map((d) => d.code), ["geometry-declaration-not-applied"]);
  assert.match(warningsOf(midSide)[0].text, /2 declared normals are at grid points where no shell of MixedHybridFormulation reads a normal \(a mid-side grid point, a corner of shells whose edges there all have a mid-side grid point, a grid point of the solids or of the line elements alone\): the first is at grid point 3; the normals are taken at the corners of the shells, on their edges without a mid-side grid point, remove the others$/);
  assert.doesNotMatch(reportOf(midSide), /declared normal/);
  // what the program gives is checked when the model is made
  const make = (normals) => () => withModel(text, { normals }, () => undefined);
  assert.throws(make([[3, 0, 0, 0]]), /expected a vector that is not zero for the normal declared at grid point 3/);
  assert.throws(make([[3, 0, 1]]), /formulationGeometry\.normals: each item is \[g, nx, ny, nz\] or \[g, nx, ny, nz, element\]/);
  assert.throws(() => withModel(text, { normal: [] }, () => undefined), TypeError);
});

// A patch of the surface z = `height` sin x sin y over a quarter of its period, clamped on its outline under a
// pressure, in cells x cells ShellQuad4. Returns the model file, the normals of the surface at its grid points and
// the edges inside the patch.
function wavePatch(cells, height) {
  const lines = ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2", "DisplacementOutput;All", "[model]", "ShellProp;1;1;0.01;1;;1",
    "IsoMat;1;7.e10;;0.3;2700."];
  const node = (i, j) => 1 + j * (cells + 1) + i;
  const normals = [];
  for (let j = 0; j <= cells; ++j)
    for (let i = 0; i <= cells; ++i) {
      const [x, y] = [0.5 * Math.PI * i / cells, 0.5 * Math.PI * j / cells];
      lines.push(`Node;${node(i, j)};;${real(x)};${real(y)};${real(height * Math.sin(x) * Math.sin(y))}`);
      normals.push([node(i, j), -height * Math.cos(x) * Math.sin(y), -height * Math.sin(x) * Math.cos(y), 1]);
      if (i === 0 || i === cells || j === 0 || j === cells) lines.push(`SinglePointConstrList;1;123456;${node(i, j)}`);
    }
  for (let j = 0; j < cells; ++j)
    for (let i = 0; i < cells; ++i)
      lines.push(`ShellQuad4;${1 + j * cells + i};1;` +
        [node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)].join(";"));
  lines.push(`ShellPressureLoad;2;1.e5;1;Through;${cells * cells}`);
  const inner = [];
  for (let k = 1; k < cells; ++k)
    for (let i = 0; i < cells; ++i) inner.push([node(i, k), node(i + 1, k)], [node(k, i), node(k, i + 1)]);
  return { text: lines.join("\n") + "\n", normals, inner };
}

test("a run of MixedHybridFormulation says when the normals it read from the mesh disagree and could be declared", () => {
  // the note is a warning, under another code, when the disagreement passes a tenth of a degree
  const notesOf = (run) => run.diagnostics.filter((d) => d.code === "normals-read-from-mesh" || d.code === "mesh-coarse-for-curvature");
  const kinksOf = (run) => warningsOf(run).filter((d) => d.code === "geometry-kink");
  // A doubly curved surface is not read exactly: the normals of two shells disagree along edges read smooth.
  const { text, normals } = wavePatch(4, 0.3);
  const fromMesh = notesOf(solve(text, {}));
  assert.deepEqual(fromMesh.map((d) => [d.code, d.severity, d.card]), [["mesh-coarse-for-curvature", "warning", "Node"]],
    JSON.stringify(fromMesh));
  assert.match(fromMesh[0].text, /those of two shells disagree along \d+ edges read smooth, by up to \d+\.\d+ degrees along the edge between grid points \d+ and \d+: /);
  assert.match(fromMesh[0].text, /give the normal of that surface at the grid points of the shells \(formulationGeometry\.normals, or ShellNormal cards\)/);
  assert.match(fromMesh[0].text, /never from the mesh/);
  // With the normal of the surface at every grid point there is nothing left to say; with some of them, there is.
  assert.deepEqual(notesOf(solve(text, { normals })), []);
  assert.equal(notesOf(solve(text, { normals: normals.slice(0, 5) })).length, 1);
  // A cylinder is read exactly from its mesh: nothing to declare.
  assert.deepEqual(notesOf(solve(cylinderStrip(6).text, {})), []);
  // A deeper surface on the same mesh, whose elements turn by more than the fold angle: its edges are declared
  // smooth. Its kinks pass one degree, and their warnings name the normals as the first thing to give; with the
  // normals declared the kinks left are not said to need them.
  const deep = wavePatch(4, 1.2);
  const kinks = kinksOf(solve(deep.text, { smoothEdges: deep.inner }));
  assert.ok(kinks.length >= 1, "kinks of the deep surface");
  for (const kink of kinks)
    assert.match(kink.text, /to be read: give the normals of the surface at its grid points when the mesh was made on a known geometry \(formulationGeometry\.normals, or ShellNormal cards\), refine it, /);
  for (const kink of kinksOf(solve(deep.text, { smoothEdges: deep.inner, normals: deep.normals })))
    assert.doesNotMatch(kink.text, /give the normals of the surface/);
});

// ---- the ShellNormal cards with an element in the classic shells ------------------------------------------------

// Two strips of `along` ShellQuad4 folded by `degrees` along the x axis: the elements 1 + i in the plane z = 0, the
// elements 101 + i turned down from that plane by the angle. The grid points of the fold are 1 + i, those of the
// far edges 101 + i and 201 + i; clamped at x = 0, a force and a moment at the end of the fold. Returns the model
// file and the normals of the two planes.
function shallowFold(degrees, along = 1) {
  const [c, s] = [Math.cos(degrees * Math.PI / 180), Math.sin(degrees * Math.PI / 180)];
  const lines = ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2", "DisplacementOutput;All", "[model]", "ShellProp;1;1;0.01;1;;1",
    "IsoMat;1;7.e10;;0.3;2700.", "SinglePointConstrList;1;123456;1;101;201",
    `PointForceLoad;2;${1 + along};;1.;0.;0.;-1.`, `PointMomentLoad;2;${1 + along};;1.;1.;0.;0.`];
  for (let i = 0; i <= along; ++i) {
    const x = real(i / along);
    lines.push(`Node;${1 + i};;${x};0.;0.`, `Node;${101 + i};;${x};0.3;0.`,
      `Node;${201 + i};;${x};${real(-0.3 * c)};${real(-0.3 * s)}`);
  }
  for (let i = 0; i < along; ++i)
    lines.push(`ShellQuad4;${1 + i};1;${1 + i};${2 + i};${102 + i};${101 + i}`,
      `ShellQuad4;${101 + i};1;${1 + i};${201 + i};${202 + i};${2 + i}`);
  return { text: lines.join("\n") + "\n", planes: [[0, 0, 1], [0, -s, c]] };
}

// A ShellNormal record at grid point g, for the side of `element` when one is given.
const shellNormal = (g, normal, element) =>
  `ShellNormal;${g};;${normal.map(real).join(";")}${element ? `;${element}` : ""}\n`;

test("a ShellNormal card with an element gives the classic shells the normal of the side of that element", () => {
  const { text, planes } = shallowFold(10);
  const displacementsOf = (model, extra) => table(classicRun(model + extra), "displacements");
  // Without a card the two elements share one normal along the fold, which is shallower than the shell normal
  // angle; with ShellNormalAngle -1 each keeps its own, that of its plane.
  const [shared, own] = [displacementsOf(text, ""), displacementsOf(text, "Parameter;ShellNormalAngle;-1.\n")];
  const sharing = relativeDifference(own, shared);
  assert.ok(sharing > 1e-6, `sharing a normal along the fold changes the displacements by ${sharing}`);
  // One card for each side at the two grid points of the fold: each element takes the normal of its plane.
  const sided = [1, 2].map((g) => shellNormal(g, planes[0], 1) + shellNormal(g, planes[1], 101)).join("");
  const bySide = relativeDifference(own, displacementsOf(text, sided));
  assert.ok(bySide < 1e-8, `each side with the normal of its plane: ${bySide}`);
  // The same cards without their element are both within the angle of both elements: the last one is kept for both.
  const unsided = [1, 2].map((g) => shellNormal(g, planes[0]) + shellNormal(g, planes[1])).join("");
  const byAngle = relativeDifference(own, displacementsOf(text, unsided));
  assert.ok(byAngle > 1e-6, `one normal for both sides: ${byAngle}`);
  // One card that names an element is for its whole smooth group: both elements take it, as from a card without one.
  const oneCard = relativeDifference(displacementsOf(text, [1, 2].map((g) => shellNormal(g, planes[1])).join("")),
    displacementsOf(text, [1, 2].map((g) => shellNormal(g, planes[1], 101)).join("")));
  assert.ok(oneCard < 1e-12, `one card for the side of the two elements: ${oneCard}`);

  // Two elements on each side of the fold: at its middle grid point one card names one element of each side, and
  // the two others take the card whose normal is the nearest to theirs, that of their own side.
  const strips = shallowFold(10, 2);
  const cards = shellNormal(1, planes[0], 1) + shellNormal(1, planes[1], 101) + shellNormal(2, planes[0], 2) +
    shellNormal(2, planes[1], 101) + shellNormal(3, planes[0], 2) + shellNormal(3, planes[1], 102);
  const nearest = relativeDifference(displacementsOf(strips.text, "Parameter;ShellNormalAngle;-1.\n"),
    displacementsOf(strips.text, cards));
  assert.ok(nearest < 1e-8, `the elements no card names take the normal of their side: ${nearest}`);
});

test("a ShellNormal card with an element is checked against that element by the classic shells", () => {
  const { text } = shallowFold(10);
  const turned = (degrees) => [0, Math.sin(degrees * Math.PI / 180), Math.cos(degrees * Math.PI / 180)];
  const noted = (extra) => classicRun(text + extra).diagnostics.filter((d) => d.severity === "warning");
  assert.deepEqual(noted(shellNormal(1, turned(0), 1)), []);
  // 30 degrees from the normal of its element: used, with a warning
  const far = noted(shellNormal(1, turned(30), 1));
  assert.deepEqual(far.map((d) => [d.code, d.card, d.id]), [["geometry-normal-far", "ShellNormal", 1]]);
  assert.match(far[0].text, /1 ShellNormal cards give a normal farther than the shell normal angle of the model \(ShellNormalAngle\) from the normal of the element they name at their grid point: the farthest is the card of grid point 1, (29\.9|30\.0)\d* degrees from the normal of element 1 there\. These normals are used/);
  // an element that has not the grid point: the card is not taken
  const elsewhere = noted(shellNormal(101, turned(0), 101));
  assert.deepEqual(elsewhere.map((d) => [d.code, d.card, d.id]),
    [["geometry-declaration-not-applied", "ShellNormal", 101]]);
  assert.match(elsewhere[0].text, /1 ShellNormal cards name an element that is no ShellQuad4, ShellTria3, ShellQuad8 or ShellTria6 with the grid point of the card: the first is the card of grid point 101 for element 101; these cards are not taken/);
  // 60 degrees from the normal of its element: refused
  const refusal = withClassicModel(text + shellNormal(1, turned(60), 1), (model) => {
    try { solver.run(model, "statics"); } catch (error) { return error.message; }
    return "";
  });
  assert.match(refusal, /geometry-declaration-conflict/);
  assert.match(refusal, /expected the normal of a ShellNormal card within 45\.0+ degrees of the normal of the element it names at its grid point, found the card of grid point 1 (59\.9|60\.0)\d* degrees from the normal of element 1 there/);
});

// ---- flattened triangles ----------------------------------------------------------------------------------------

// A quarter of a ring of a cylinder of radius 1 and axis x under internal pressure, between symmetry planes: the
// radial displacement is p R² (1 − ν²) / (E t) at every grid point. `grids` gives the parameters (s along the axis,
// t along the circle, both in [0, 1]) of the grid points 1, 2, ..., `triangles` the grid points of the ShellTria3, and
// the fold angle of the model decides the state of every edge. `degree`: that of the shells.
const RING = { thickness: 0.01, young: 7.0e10, poisson: 0.3, pressure: 1.0e5 };
function pressurisedRing(grids, triangles, { length = 1, degree = 2 } = {}) {
  const lines = ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2", "DisplacementOutput;All", "[model]", "Parameter;GeometryDeclarations;Given",
    `Parameter;MixedHybridDegree;${degree}`,
    `ShellProp;1;1;${real(RING.thickness)};1;;1`, `IsoMat;1;${real(RING.young)};;${real(RING.poisson)};0.`,
    `ShellPressureLoad;2;${real(RING.pressure)};1;Through;${triangles.length}`];
  grids.forEach(([s, t], g) => {
    const angle = 0.5 * Math.PI * t;
    lines.push(`Node;${g + 1};;${real(length * s)};${real(Math.sin(angle))};${real(Math.cos(angle))}`);
    // the two ends of the ring and its two meridian planes are symmetry planes
    const held = `${s === 0 || s === 1 ? "156" : ""}${t === 0 ? "246" : ""}${t === 1 ? "345" : ""}`;
    if (held) lines.push(`SinglePointConstrList;1;${[...new Set(held)].sort().join("")};${g + 1}`);
  });
  triangles.forEach((t, e) => lines.push(`ShellTria3;${e + 1};1;${t.join(";")}`));
  return lines.join("\n") + "\n";
}

// The radial displacements of the grid points of a ring over the exact one: the least and the largest.
function radialRange(run, grids) {
  const exact = RING.pressure * (1 - RING.poisson ** 2) / (RING.young * RING.thickness);
  const displacements = table(run, "displacements");
  const ratios = Array.from(displacements.ids, (id, row) => {
    const angle = 0.5 * Math.PI * grids[id - 1][1];
    return (displacements.values[6 * row + 1] * Math.sin(angle) + displacements.values[6 * row + 2] * Math.cos(angle)) / exact;
  });
  return [Math.min(...ratios), Math.max(...ratios)];
}

// Rows of isosceles triangles whose long sides run along the circles: `cells` triangles over the quarter circle in
// each of the `rows` rows along the axis, the grid points of the odd rows at the middles of those of the even rows.
function ringInRows(cells, rows) {
  const grids = [];
  const rowGrids = [];
  for (let j = 0; j <= rows; ++j) {
    const places = j % 2 === 0 ? Array.from({ length: cells + 1 }, (_, i) => i / cells)
      : [0, ...Array.from({ length: cells }, (_, i) => (i + 0.5) / cells), 1];
    rowGrids.push(places.map((t) => grids.push([j / rows, t])));
  }
  const triangles = [];
  for (let j = 0; j < rows; ++j) {
    const [even, odd] = j % 2 === 0 ? [rowGrids[j], rowGrids[j + 1]] : [rowGrids[j + 1], rowGrids[j]];
    for (let i = 0; i <= cells; ++i) {
      // each triangle turns from the axis to the circle: its normal points out of the cylinder
      if (j % 2 === 0) {
        if (i < cells) triangles.push([even[i], odd[i + 1], even[i + 1]]);
        triangles.push([even[i], odd[i], odd[i + 1]]);
      } else {
        triangles.push([odd[i], even[i], odd[i + 1]]);
        if (i < cells) triangles.push([odd[i + 1], even[i], even[i + 1]]);
      }
    }
  }
  return { grids, triangles };
}

// 8 × 8 cells cut along a diagonal, the grid point (5, 4) moved to `epsilon` of its distance from the middle of the
// diagonal it faces, that of the cell (4, 4): the triangle 73, of grid points 41, 50 and 51, has its three grid points
// along one line of the cylinder.
function ringWithFlattenedTriangle(epsilon) {
  const n = 8;
  const id = (i, j) => 1 + i * (n + 1) + j;
  const grids = [];
  for (let i = 0; i <= n; ++i) for (let j = 0; j <= n; ++j) grids.push([i / n, j / n]);
  grids[id(5, 4) - 1] = [(4.5 + 0.5 * epsilon) / n, (4.5 - 0.5 * epsilon) / n];
  const triangles = [];
  for (let i = 0; i < n; ++i)
    for (let j = 0; j < n; ++j)
      triangles.push([id(i, j), id(i + 1, j), id(i + 1, j + 1)], [id(i, j), id(i + 1, j + 1), id(i, j + 1)]);
  return { grids, triangles };
}

test("flattened triangles along the circles of a cylinder are read as the cylinder by MixedHybridFormulation", () => {
  // 4 triangles of 162 degrees over the quarter circle in each of 8 rows over a quarter of the radius: the plane of
  // each leans by 32 degrees from the cylinder, one way and the other by turns, 63 degrees between two neighbours
  // against a fold angle of 20. Before these triangles took the normal of the elements around them, the mesh was
  // read as folded along every edge.
  const { grids, triangles } = ringInRows(4, 8);
  const run = solve(pressurisedRing(grids, triangles, { length: 0.25, degree: 3 }), undefined);
  const [least, largest] = radialRange(run, grids);
  assert.ok(least > 0.999 && largest < 1.001, `radial displacement over the exact one: ${least} to ${largest}`);
  assert.deepEqual(warningsOf(run).map((d) => d.code).filter((code) => code === "geometry-fold-by-angle"), []);
  assert.match(reportOf(run), / 0 sharp /);
  assert.match(reportOf(run), /; \d+ triangles are flattened \(two angles whose tangents sum to less than 0\.4\d*, as seen along the surface\): the plane of their grid points is not that of the surface, and they take the normal of the elements around them/);
});

test("one flattened triangle in a mesh of MixedHybridFormulation is computed, and refused when it has no area left", () => {
  // a triangle of 179 degrees on the cylinder (a hundredth of the distance to the diagonal): computed. At degree 2,
  // which keeps the case short, the thin triangles around it cost 0.8 %; the validation suite has the case at the
  // default degree, to 1e-3.
  const thin = ringWithFlattenedTriangle(0.01);
  const run = solve(pressurisedRing(thin.grids, thin.triangles), undefined);
  const [least, largest] = radialRange(run, thin.grids);
  assert.ok(least > 0.98 && largest < 1.02, `radial displacement over the exact one: ${least} to ${largest}`);
  assert.match(reportOf(run), /; 1 triangles are flattened/);
  // the regular mesh has none, and its report does not speak of them
  const regular = ringWithFlattenedTriangle(1);
  assert.doesNotMatch(reportOf(solve(pressurisedRing(regular.grids, regular.triangles), undefined)), /flattened/);
  // its third grid point on the curve of its long edge: nothing can be computed, and the refusal says what to do
  const closed = ringWithFlattenedTriangle(0.0005);
  assert.throws(() => withModel(pressurisedRing(closed.grids, closed.triangles), undefined, (model) => solver.run(model, "statics")),
    /ShellTria3 73: .*the triangle of grid points 41, 50 and 51 is flattened until it has no area left on the surface: one of its grid points is on the curve the reading gives the opposite edge, or beyond it, and nothing can be computed on the triangle\. Move that grid point away from the edge, or remove the triangle by merging two of its grid points/s);
});

// ---- a mesh coarse for its curvature, and the normals of the surface given to it ------------------------------------

// 4 × 4 cells cut along a diagonal on the quarter ring, 22.5 degrees a cell, their inner grid points moved by up to
// 0.3 of a cell in each parameter. Returns the mesh and the normal of the cylinder at every grid point.
function scatteredRing() {
  const n = 4;
  const id = (i, j) => 1 + i * (n + 1) + j;
  // a number in [-1, 1) from the grid point, the same on every machine
  const noise = (g, salt) => { const s = Math.sin(12.9898 * g + 37.719 * salt) * 43758.5453; return 2 * (s - Math.floor(s)) - 1; };
  const grids = [];
  for (let i = 0; i <= n; ++i)
    for (let j = 0; j <= n; ++j) {
      const isInside = i > 0 && i < n && j > 0 && j < n;
      grids.push(isInside ? [(i + 0.3 * noise(id(i, j), 1)) / n, (j + 0.3 * noise(id(i, j), 2)) / n] : [i / n, j / n]);
    }
  const triangles = [];
  for (let i = 0; i < n; ++i)
    for (let j = 0; j < n; ++j)
      triangles.push([id(i, j), id(i + 1, j), id(i + 1, j + 1)], [id(i, j), id(i + 1, j + 1), id(i, j + 1)]);
  const normals = grids.map(([, t], g) => [g + 1, 0, Math.sin(0.5 * Math.PI * t), Math.cos(0.5 * Math.PI * t)]);
  return { grids, triangles, normals };
}

test("a mesh of MixedHybridFormulation too coarse for its curvature is a warning, and takes the normals of the surface", () => {
  const { grids, triangles, normals } = scatteredRing();
  const text = pressurisedRing(grids, triangles, { degree: 3 });
  // The normals read from this mesh disagree between two shells: the cylinder is not read, and the results are far
  // from the exact ones (the fold angle, which the cells pass, makes folds of the mesh besides).
  const read = solve(text, undefined);
  const coarse = warningsOf(read).filter((d) => d.code === "mesh-coarse-for-curvature");
  assert.equal(coarse.length, 1, JSON.stringify(warningsOf(read).map((d) => d.code)));
  assert.match(coarse[0].text, /the mesh of the shells is too coarse, or too irregular, for the curvature of the surface to be read from it, and the results may be far from those of a finer mesh/);
  assert.match(coarse[0].text, /refine the mesh, or give the normals as said below; the normals of the surface of the shells are read from the mesh, and those of two shells disagree along \d+ edges read smooth, by up to \d+\.\d+ degrees/);
  const [readLeast, readLargest] = radialRange(read, grids);
  assert.ok(readLeast < 0.9 || readLargest > 1.1, `the results read are wrong: ${readLeast} to ${readLargest}`);
  // With one normal at every grid point: no edge is sharp though the cells turn by more than the fold angle, no normal
  // is refused, the warning is gone and the radial displacement is the exact one.
  const declared = solve(text, { normals });
  assert.match(reportOf(declared), / 0 sharp /);
  assert.deepEqual(warningsOf(declared).map((d) => d.code).filter((code) => /coarse|fold-by-angle|kink/.test(code)), []);
  const [least, largest] = radialRange(declared, grids);
  assert.ok(least > 0.999 && largest < 1.001, `radial displacement over the exact one: ${least} to ${largest}`);
});
