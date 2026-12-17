import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";
import { product, label, real } from "../helpers/static-models.mjs";

// The condensed path of a static analysis: the components of the reader condensed onto their boundaries, the
// interface problem solved, the units recovered. Its results are those of the full path to round-off.

// The relative difference below which two results are one (round-off of the condensation on these small models).
const SAME_RESULT = 1e-9;

// Runs `action(model)` on a model read with its component tables.
// A model read without its units.
function withModelOf(text, action) {
  oor.writeFile("/work/condensation.oos", text);
  const deck = oor.readModel("/work/condensation.oos", { strict: true });
  let model;
  try {
    model = solver.modelFromReader(oor, deck);
    return action(model);
  } finally {
    model?.delete();
    deck.delete();
  }
}

function withComponents(text, action) {
  oor.writeFile("/work/condensation.oos", text);
  const deck = oor.readModel("/work/condensation.oos", { strict: true });
  let model;
  try {
    model = solver.modelFromReader(oor, deck, { condensation: true });
    return action(model);
  } finally {
    model?.delete();
    deck.delete();
  }
}

// The largest difference between the tables of a kind of two runs, against their largest value. The principal
// angles are left out: at a point of equal principal stresses (or no shear) round-off turns them by 180 degrees.
function relativeDifference(full, condensed, kind, tables = "nodalTables") {
  let largest = 0;
  let difference = 0;
  const fullTables = full[tables].filter((table) => table.kind === kind);
  assert.ok(fullTables.length > 0, `the full path gives ${kind}`);
  for (const table of fullTables) {
    const other = condensed[tables].find((candidate) => candidate.kind === kind && candidate.subcase === table.subcase &&
      (candidate.elementType ?? "") === (table.elementType ?? ""));
    assert.ok(other, `the condensed path gives ${kind} of subcase ${table.subcase}`);
    assert.deepEqual([...other.ids], [...table.ids], `the rows of ${kind}`);
    const width = table.components.length;
    for (let k = 0; k < table.values.length; ++k) {
      if (/angle/i.test(table.components[k % width])) continue;
      largest = Math.max(largest, Math.abs(table.values[k]));
      difference = Math.max(difference, Math.abs(table.values[k] - other.values[k]));
    }
  }
  return difference / Math.max(largest, Number.MIN_VALUE);
}

function assertSameResults(full, condensed) {
  assert.ok(!condensed.diagnostics.some((d) => d.severity === "error"), JSON.stringify(condensed.diagnostics));
  for (const kind of ["displacements", "singlePointConstrForces"])
    assert.ok(relativeDifference(full, condensed, kind) < SAME_RESULT, kind);
  assert.ok(relativeDifference(full, condensed, "stress", "elementTables") < SAME_RESULT, "stress");
}

// Two square plates of n × n ShellQuad4, A on x in [0, 1] held along x = 0, B on x in [1.5, 2.5] loaded along
// x = 2.5, joined across the gap by `connection`. Two subcases: a transverse load and an in-plane load, the second
// with B's far corner held too (a point constrained in some subcases only). Rigid bars across the gap would make the
// drilling rotations of A's edge hinges unless the shells stiffen them: ShellQuad4Drilling with rigidBodyStar.
const PLATE_DIVISIONS = 3;
const CONNECTIONS = ["springs", "rigidBodyStar", "rigidInterpolation", "mpc"];

export function platePair(connection, n = PLATE_DIVISIONS) {
  const id = (plate, i, j) => plate * 1000 + i * (n + 1) + j + 1;
  const card = connection === "rigidBodyStar" ? "ShellQuad4Drilling" : "ShellQuad4";
  const bulk = [];
  for (const plate of [0, 1])
    for (let i = 0; i <= n; ++i)
      for (let j = 0; j <= n; ++j) bulk.push(`Node;${id(plate, i, j)};;${real(plate * 1.5 + i / n)};${real(j / n)};0.`);
  let element = 1;
  for (const plate of [0, 1])
    for (let i = 0; i < n; ++i)
      for (let j = 0; j < n; ++j)
        bulk.push(`${card};${element++};1;${id(plate, i, j)};${id(plate, i + 1, j)};` +
          `${id(plate, i + 1, j + 1)};${id(plate, i, j + 1)}`);
  bulk.push("ShellProp;1;1;0.1;1;;1", "IsoMat;1;1000.;;0.3;1.");
  const control = [];
  const pairs = Array.from({ length: n + 1 }, (_, j) => [id(0, n, j), id(1, 0, j)]);
  switch (connection) {
  case "springs": {
    let spring = 500;
    for (const [a, b] of pairs)
      for (let c = 1; c <= 5; ++c) bulk.push(`SpringDofInline;${spring++};1000.;${a};${c};${b};${c}`);
    break;
  }
  case "rigidBodyStar":
    pairs.forEach(([a, b], k) => bulk.push(`RigidBodyStar;${600 + k};${a};123456;${b}`));
    break;
  case "rigidInterpolation": {
    // A connection-only point between the plates: B's edge follows it rigidly, it follows the last two columns of A
    // on average.
    const legs = [...pairs.map(([a]) => a), ...pairs.map(([a]) => a - (n + 1))];
    bulk.push("Node;900;;1.25;0.5;0.", `RigidBodyStar;700;900;12345;${pairs.map(([, b]) => b).join(";")}`,
      `RigidInterpolation;701;900;123456;1;1.;123;${legs.length};${legs.join(";")}`);
    break;
  }
  case "mpc":
    control.push("MultiPointConstrSelection;10");
    for (const [a, b] of pairs)
      for (let c = 1; c <= 5; ++c) bulk.push(`MultiPointConstr;10;${b};${c};1.;${a};${c};-1.`);
    break;
  default:
    throw new Error(`unknown connection ${connection}`);
  }
  for (let j = 0; j <= n; ++j) bulk.push(`SinglePointConstrList;1;123456;${id(0, 0, j)}`);
  bulk.push(`SinglePointConstrList;3;123456;${pairs.map(([a]) => a - 3 * (n + 1)).join(";")}`,
    `SinglePointConstrList;3;3;${id(1, n, n)}`);
  for (let j = 0; j <= n; ++j) {
    bulk.push(`PointForceLoad;2;${id(1, n, j)};;1.;0.;0.;1.`);
    bulk.push(`PointForceLoad;4;${id(1, n, j)};;10.;1.;0.5;0.`);
  }
  const cases = ["SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2",
    "SubcaseStart;2", "SinglePointConstrSelection;3", "StaticLoadSelection;4"];
  return ["[executive]", "SolutionSequence;101", "[case]", ...control, "DisplacementOutput;All",
    "SinglePointConstrForceOutput;All", "StressOutput;All", ...cases, "[model]", ...bulk,
    "Parameter;AutoSingularityConstr;Yes", ""].join("\n");
}

for (const values of product({ connection: CONNECTIONS, units: ["all", "recommended", "listed"] }))
  test(`condensed statics of two plates ${label(values)}`, () => {
    withComponents(platePair(values.connection), (model) => {
      const full = solver.run(model, "statics");
      assert.equal(full.condensation, null, "a run without condensation reports none");
      const units = values.units === "listed" ? { units: [1], fullUnits: [] } : values.units;
      const condensed = solver.run(model, "statics", { condensation: units });
      assert.ok(condensed.condensation, "the summary of the condensation");
      if (values.units === "listed") assert.deepEqual(condensed.condensation.condensedUnits, [1]);
      else if (values.units === "all") assert.deepEqual(condensed.condensation.condensedUnits, [1, 2]);
      assert.ok(condensed.condensation.condensedUnits.length > 0 || values.units === "recommended");
      assertSameResults(full, condensed);
    });
  });

test("condensed statics keeps the listed full units full", () => {
  withComponents(platePair("springs"), (model) => {
    const full = solver.run(model, "statics");
    const condensed = solver.run(model, "statics", { condensation: { units: "all", fullUnits: [2] } });
    assert.deepEqual(condensed.condensation.condensedUnits, [1]);
    assert.deepEqual(condensed.condensation.fullUnits, [2]);
    assertSameResults(full, condensed);
  });
});

test("condensed statics retains the asked points on the boundary", () => {
  withComponents(platePair("springs"), (model) => {
    const full = solver.run(model, "statics");
    const plain = solver.run(model, "statics", { condensation: "all" });
    const retained = solver.run(model, "statics", { condensation: { units: "all", retainedNodes: [6, 1006] } });
    assert.ok(retained.condensation.interfaceDofs > plain.condensation.interfaceDofs, "retained points join the interface");
    assertSameResults(full, retained);
  });
});

for (const sign of [-1, 1]) test(`condensed statics of a Fastener between two patches sign=${sign}`, () => {
  const points = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 0.1], [1, 0, 0.1], [1, 1, 0.1], [0, 1, 0.1],
    [0.5, 0.5, 0.05], [0.5, 0.5, 0], [0.5, 0.5, 0.1]];
  const bulk = points.map(([x, y, z], i) => `Node;${i + 1};;${real(x)};${real(y)};${real(z)}`);
  bulk.push("ShellQuad4;1;1;1;2;3;4", "ShellQuad4;2;2;5;6;7;8", "ShellProp;1;1;0.1;1;;1",
    "ShellProp;2;1;0.1;1;;1", "IsoMat;1;1000.;;0.3;1.", "Fastener;101;3;Elements;1;2;9;10;11",
    "FastenerProp;3;0.1;0;1;1000.;1000.;1000.;0.;0.;0.", "SinglePointConstrList;1;123456;1;2;3;4",
    "SinglePointConstrList;1;12456;5;6;7;8;9", `PointForceLoad;2;11;;${real(sign * 10)};0.;0.;1.`);
  const text = ["[case]", "SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2",
    "DisplacementOutput;All", "SinglePointConstrForceOutput;All", "StressOutput;All", "[model]", ...bulk, ""].join("\n");
  withComponents(text, (model) => {
    const full = solver.run(model, "statics");
    const condensed = solver.run(model, "statics", { condensation: "all" });
    // The lower patch is held at every grid point: nothing to condense, kept full.
    assert.deepEqual(condensed.condensation.condensedUnits, [2]);
    assert.deepEqual(condensed.condensation.fullUnits, [1]);
    assert.match(condensed.condensation.note, /unit 1 is kept full/);
    assertSameResults(full, condensed);
  });
});

test("condensed statics of one component takes the full path", () => {
  const text = ["[case]", "SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2",
    "DisplacementOutput;All", "[model]", "Node;1;;0.;0.;0.", "Node;2;;1.;0.;0.", "Node;3;;1.;1.;0.",
    "Node;4;;0.;1.;0.", "ShellQuad4;1;1;1;2;3;4", "ShellProp;1;1;0.1;1;;1", "IsoMat;1;1000.;;0.3;1.",
    "SinglePointConstrList;1;123456;1;4", "PointForceLoad;2;2;;1.;0.;0.;1.", "Parameter;AutoSingularityConstr;Yes",
    ""].join("\n");
  withComponents(text, (model) => {
    const full = solver.run(model, "statics");
    const condensed = solver.run(model, "statics", { condensation: "all" });
    assert.deepEqual(condensed.condensation.condensedUnits, []);
    assert.match(condensed.condensation.note, /one unit/);
    assert.ok(relativeDifference(full, condensed, "displacements") === 0, "the full path's results");
  });
});

test("condensed statics needs the component tables", () => {
  oor.writeFile("/work/condensation.oos", platePair("springs"));
  const deck = oor.readModel("/work/condensation.oos", { strict: true });
  const model = solver.modelFromReader(oor, deck);
  try {
    assert.throws(() => solver.run(model, "statics", { condensation: "all" }), /component tables .*condensation: true/);
  } finally {
    model.delete();
    deck.delete();
  }
});

// Normal modes and buckling condense their units by Craig-Bampton (eigenPlatePair, CRAIG_BAMPTON_MODES below).
for (const analysis of ["modes", "buckling"]) {
  test(`Craig-Bampton ${analysis} of two plates are those of the full path`, () => {
    withComponents(eigenPlatePair(analysis, PLATE_DIVISIONS), (model) => {
      const full = solver.run(model, analysis);
      const condensed = solver.run(model, analysis,
        { condensation: { units: "all", modeCount: CRAIG_BAMPTON_MODES } });
      assert.deepEqual(condensed.condensation.condensedUnits, [1, 2]);
      const difference = eigenvalueDifference(full, condensed);
      assert.ok(difference < CRAIG_BAMPTON_DIFFERENCE, `roots ${difference}`);
    });
  });
}

// The condensed path of normal modes and of buckling. With a count of fixed-interface modes per unit, its memory is
// estimated (the plan of its condensation, then its eigenvalue phases): a run given the estimate passes. With the
// cut-off, the modes the units keep are counted once solved: the estimate gives what the run needs at least, the
// memory plan it enforces before it condenses anything, and one byte below the run is refused before any work.
for (const analysis of ["modes", "buckling"]) {
  test(`the estimate of condensed ${analysis} with a count of modes per unit is a budget the run passes in`, () => {
    withComponents(eigenPlatePair(analysis, PLATE_DIVISIONS), (model) => {
      const condensation = { units: "all", modeCount: CRAIG_BAMPTON_MODES };
      const estimate = solver.estimate(model, analysis, { condensation });
      assert.equal(estimate.path, "condensed");
      assert.equal(estimate.condensed.estimated, true, JSON.stringify(estimate.condensed));
      assert.equal(estimate.condensed.lowerBound, false);
      assert.equal(estimate.fits, true);
      assert.ok(estimate.condensed.terms.length > 0, JSON.stringify(estimate.condensed));
      const within = solver.run(model, analysis, { condensation, memoryBytes: estimate.condensed.memoryBytes });
      assert.ok(within.report.peakBudgetBytes > 0 && within.report.peakBudgetBytes <= estimate.condensed.memoryBytes);
      assert.equal(solver.estimate(model, analysis, { condensation, memoryBytes: 1000 }).fits, false);
    });
  });

  test(`the estimate of condensed ${analysis} with the cut-off gives what the run needs at least`, () => {
    withComponents(eigenPlatePair(analysis, PLATE_DIVISIONS), (model) => {
      const condensation = "all";
      const estimate = solver.estimate(model, analysis, { condensation });
      assert.equal(estimate.path, "condensed");
      assert.equal(estimate.condensed.estimated, false);
      assert.equal(estimate.condensed.lowerBound, true);
      assert.equal(estimate.full.lowerBound, false);
      assert.equal(estimate.fits, null);
      assert.match(estimate.advice, /needs at least .* fixed-interface modes/);
      const least = estimate.condensed.memoryBytes;
      assert.ok(least > 0 && estimate.condensed.terms.length > 0, JSON.stringify(estimate.condensed));
      assert.throws(() => solver.run(model, analysis, { condensation, memoryBytes: least - 1 }), /memory budget/);
      const below = solver.estimate(model, analysis, { condensation, memoryBytes: least - 1 });
      assert.equal(below.fits, false);
      assert.match(below.advice, /^the run does not fit: the condensed path needs at least/);
    });
  });
}

test("condensation names an unknown unit", () => {
  withComponents(platePair("springs"), (model) => {
    assert.throws(() => solver.run(model, "statics", { condensation: { units: [7] } }), /unit 7/);
    assert.throws(() => solver.run(model, "statics", { condensation: "most" }), /expected "automatic", "all"/);
  });
});

// ---------------------------------------------------------------------------------------------------------------------
// MixedHybridFormulation (docs/mixed-hybrid-formulation-spec.md section 5.11): the units take the edges, faces and
// interiors of their elements, the formulation's relations and supports every subcase shares are eliminated inside
// them, the excluded rotations are filled after the recovery.

// The difference below which two results of the mixed formulation are one: its unknowns of several scales (moments of
// the edge displacements, rotations, shears) leave more round-off in the condensed stiffness than the classic shells.
const MIXED_SAME_RESULT = 1e-6;
// The divisions of each mixed plate (its elements carry many unknowns: two by two keeps a case within its budget).
const MIXED_DIVISIONS = 2;

// Two plates of n × n ShellQuad4 overlapping over a column of elements, B 0.1 above A, A held along x = 0, B loaded
// along its far edge and both by pressures, joined over the overlap by `connection` (two columns of points: no hinge).
// The second subcase holds B's far edge transversely (its edge unknowns held in that subcase only: on the boundary).
export function overlappingPlates(connection) {
  const n = MIXED_DIVISIONS;
  const id = (plate, i, j) => plate * 1000 + i * (n + 1) + j + 1;
  const origin = [0, 2 / 3];
  const bulk = [];
  for (const plate of [0, 1])
    for (let i = 0; i <= n; ++i)
      for (let j = 0; j <= n; ++j)
        bulk.push(`Node;${id(plate, i, j)};;${real(origin[plate] + i / n)};${real(j / n)};${plate ? "0.1" : "0."}`);
  let element = 1;
  for (const plate of [0, 1])
    for (let i = 0; i < n; ++i)
      for (let j = 0; j < n; ++j)
        bulk.push(`ShellQuad4;${element++};1;${id(plate, i, j)};${id(plate, i + 1, j)};` +
          `${id(plate, i + 1, j + 1)};${id(plate, i, j + 1)}`);
  bulk.push("ShellProp;1;1;0.1;1;;1", "IsoMat;1;1000.;;0.3;1.");
  const pairs = [];
  for (const i of [n - 1, n]) for (let j = 0; j <= n; ++j) pairs.push([id(0, i, j), id(1, i - (n - 1), j)]);
  const control = [];
  let spring = 500;
  switch (connection) {
  case "springs":
  case "rotationSprings":
    // Springs on the rotations make observer relations at their grid points (spec section 5.4).
    for (const [a, b] of pairs)
      for (let c = 1; c <= (connection === "springs" ? 3 : 5); ++c)
        bulk.push(`SpringDofInline;${spring++};1000.;${a};${c};${b};${c}`);
    break;
  case "mpc":
    control.push("MultiPointConstrSelection;10");
    for (const [a, b] of pairs)
      for (let c = 1; c <= 3; ++c) bulk.push(`MultiPointConstr;10;${b};${c};1.;${a};${c};-1.`);
    break;
  case "rigidBodyStar":
    // The corner pairs only: the edges of B between two dependent grid points follow them (spec section 5.6), each
    // by relations as long as the observer relation of the rotation of A's grid point they reach.
    pairs.filter((_, k) => k % (n + 1) !== 1)
      .forEach(([a, b], k) => bulk.push(`RigidBodyStar;${600 + k};${a};123;${b}`));
    break;
  case "fastener":
  case "fastenerGivenPoints":
    // A fastener reads the unknowns of the shells it pierces (spec section 5.10): they go on the boundaries.
    bulk.push("FastenerProp;3;0.1;0;1;1000.;1000.;1000.;100.;100.;100.");
    for (let j = 0; j < n; ++j) {
      const x = real(origin[1] + 0.5 / n);
      const y = real((j + 0.5) / n);
      bulk.push(`Node;${2000 + j};;${x};${y};0.05`);
      const [elementA, elementB] = [(n - 1) * n + 1 + j, n * n + 1 + j];
      if (connection === "fastener") {
        bulk.push(`Fastener;${700 + j};3;Elements;${elementA};${elementB};${2000 + j}`);
        continue;
      }
      bulk.push(`Node;${2100 + j};;${x};${y};0.`, `Node;${2200 + j};;${x};${y};0.1`,
        `Fastener;${700 + j};3;Elements;${elementA};${elementB};${2000 + j};${2100 + j};${2200 + j}`);
    }
    break;
  default:
    throw new Error(`unknown connection ${connection}`);
  }
  const heldEdge = Array.from({ length: n + 1 }, (_, j) => id(0, 0, j)).join(";");
  bulk.push(`SinglePointConstrList;1;123456;${heldEdge}`, `SinglePointConstrList;3;123456;${heldEdge}`,
    `SinglePointConstrList;3;3;${id(1, n, n - 1)};${id(1, n, n)}`);
  for (let j = 0; j <= n; ++j)
    bulk.push(`PointForceLoad;2;${id(1, n, j)};;1.;0.;0.;1.`, `PointForceLoad;4;${id(1, n, j)};;10.;1.;0.5;0.`);
  bulk.push(`ShellPressureLoad;2;0.5;${n * n + 1}`, `ShellPressureLoad;4;-0.3;${n * n + n}`);
  const cases = ["SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2",
    "SubcaseStart;2", "SinglePointConstrSelection;3", "StaticLoadSelection;4"];
  return ["[executive]", "SolutionSequence;101", "[case]", ...control, "DisplacementOutput;All",
    "SinglePointConstrForceOutput;All", "StressOutput;All", ...cases, "[model]", ...bulk,
    "Parameter;AutoSingularityConstr;Yes", ""].join("\n");
}

function withMixedComponents(text, action) {
  oor.writeFile("/work/condensation.oos", text);
  const deck = oor.readModel("/work/condensation.oos", { strict: true });
  let model;
  try {
    model = solver.modelFromReader(oor, deck, { condensation: true, elementFormulation: "MixedHybridFormulation",
      formulationGeometry: {} });
    return action(model);
  } finally {
    model?.delete();
    deck.delete();
  }
}

const MIXED_CONNECTIONS = ["springs", "rotationSprings", "mpc", "rigidBodyStar", "fastener", "fastenerGivenPoints"];
test("condensed statics with Auto uses the geometric shell degrees of its plan", () => {
  const text = overlappingPlates("springs") + "\nParameter;MixedHybridDegree;Auto\n";
  withMixedComponents(text, (model) => {
    const run = solver.run(model, "statics", { condensation: "all" });
    assert.deepEqual(run.condensation.condensedUnits, [1, 2]);
    assert.ok(run.diagnostics.some((d) => d.text.includes("degrees of the shells from their shape:")));
    assert.ok(!run.diagnostics.some((d) => d.code === "mixed-hybrid-shell-adaptation" || d.severity === "error"));
  });
});

for (const connection of MIXED_CONNECTIONS)
  test(`condensed statics of two mixed hybrid plates connection=${connection}`, () => {
    withMixedComponents(overlappingPlates(connection), (model) => {
      const full = solver.run(model, "statics");
      const condensed = solver.run(model, "statics", { condensation: "all" });
      assert.deepEqual(condensed.condensation.condensedUnits, [1, 2]);
      assert.ok(!condensed.diagnostics.some((d) => d.severity === "error"), JSON.stringify(condensed.diagnostics));
      for (const kind of ["displacements", "singlePointConstrForces"])
        assert.ok(relativeDifference(full, condensed, kind) < MIXED_SAME_RESULT, kind);
      assert.ok(relativeDifference(full, condensed, "stress", "elementTables") < MIXED_SAME_RESULT, "stress");
    });
  });

test("condensed statics of mixed hybrid plates keeps a listed unit full", () => {
  withMixedComponents(overlappingPlates("springs"), (model) => {
    const full = solver.run(model, "statics");
    const condensed = solver.run(model, "statics", { condensation: { units: [2] } });
    assert.deepEqual(condensed.condensation.condensedUnits, [2]);
    assert.deepEqual(condensed.condensation.fullUnits, [1]);
    for (const kind of ["displacements", "singlePointConstrForces"])
      assert.ok(relativeDifference(full, condensed, kind) < MIXED_SAME_RESULT, kind);
  });
});

// The memory modes, the cache and the eigenvalue analyses of the condensed path on mixed hybrid plates.
test("condensed statics of mixed hybrid plates recovered in sequence", () => {
  withMixedComponents(overlappingPlates("springs"), (model) => {
    const full = solver.run(model, "statics");
    const condensed = solver.run(model, "statics", { condensation: { units: "all", memoryMode: "low_memory" } });
    assert.ok(!condensed.diagnostics.some((d) => d.severity === "error"), JSON.stringify(condensed.diagnostics));
    for (const kind of ["displacements", "singlePointConstrForces"])
      assert.ok(relativeDifference(full, condensed, kind) < MIXED_SAME_RESULT, kind);
    assert.ok(relativeDifference(full, condensed, "stress", "elementTables") < MIXED_SAME_RESULT, "stress");
  });
});

// The recovery unit by unit (memoryMode "low_memory", envelopes and no per-case table): each unit's recovery made once
// for every case, the interface's points recovered from the cases' vectors. The excluded rotation of a grid point of the
// interface and the stress of a grid point of solids there read the interior unknowns of the units' elements around it,
// which the units keep for the cases (CondensedStatics::listKeptDofs): the envelopes are the full path's.
function assertSameEnvelopes(full, condensed) {
  assert.ok(full.envelopes.length > 0, "the full path gives the envelopes");
  for (const table of full.envelopes) {
    const other = condensed.envelopes.find((candidate) => candidate.kind === table.kind &&
      candidate.quantity === table.quantity && candidate.elementType === table.elementType);
    const what = `${table.kind} ${table.elementType} ${table.quantity}`;
    assert.ok(other, `the condensed path gives the envelope of ${what}`);
    assert.deepEqual([...other.ids], [...table.ids], `the rows of ${what}`);
    assert.deepEqual([...other.nodeIds], [...table.nodeIds], `the grid points of ${what}`);
    const largest = Math.max(...Array.from(table.values, Math.abs), 1e-30);
    table.values.forEach((value, k) =>
      assert.ok(Math.abs(other.values[k] - value) < MIXED_SAME_RESULT * largest,
        `${what}, row ${k}: ${other.values[k]} and ${value}`));
  }
}

const UNIT_BY_UNIT = { condensation: { units: "all", memoryMode: "low_memory" }, keepsCaseTables: false };
const envelopesOf = (kind, quantities, mode) => quantities.map((quantity) => ({ kind, quantity, mode }));

for (const connection of ["springs", "rotationSprings", "fastener"])
  test(`condensed statics of mixed hybrid plates recovered unit by unit connection=${connection}`, () => {
    withMixedComponents(overlappingPlates(connection), (model) => {
      const envelopes = [...envelopesOf("displacements", ["t1", "t3", "r1", "r2", "r3"], "absMax"),
        ...envelopesOf("singlePointConstrForces", ["t3", "r2"], "absMax"), ...envelopesOf("stress", ["vonMises"], "max")];
      const full = solver.run(model, "statics", { envelopes, keepsCaseTables: false });
      const condensed = solver.run(model, "statics", { ...UNIT_BY_UNIT, envelopes });
      assert.ok(!condensed.diagnostics.some((d) => d.severity === "error"), JSON.stringify(condensed.diagnostics));
      assert.equal(condensed.condensation.unitByUnit, true, "the units recovered unit by unit");
      assertSameEnvelopes(full, condensed);
    });
  });

// Two blocks of SolidHexa in MixedHybridFormulation, the second 0.5 beyond the first along x, joined by springs between
// their facing corners, the first held on its far face, the second loaded on its far face in two subcases; with
// `weight`, in one subcase, with the weight of the blocks: the stresses of the solids then take the particular
// stresses of the body force, on every path.
function solidBlockPair({ weight = false } = {}) {
  const id = (block, i, j, k) => block * 1000 + (k * 2 + j) * 2 + i + 1;
  const bulk = [];
  const sharpEdges = [];
  for (const block of [0, 1]) {
    for (let k = 0; k <= 1; ++k)
      for (let j = 0; j <= 1; ++j)
        for (let i = 0; i <= 1; ++i) bulk.push(`Node;${id(block, i, j, k)};;${real(1.5 * block + i)};${real(j)};${real(k)}`);
    const corners = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
    bulk.push(`SolidHexa;${block + 1};1;${corners.map(([i, j, k]) => id(block, i, j, k)).join(";")}`);
    // The twelve edges of the block are sharp.
    for (let t = 0; t <= 1; ++t)
      for (let u = 0; u <= 1; ++u)
        sharpEdges.push([id(block, 0, t, u), id(block, 1, t, u)], [id(block, t, 0, u), id(block, t, 1, u)],
          [id(block, t, u, 0), id(block, t, u, 1)]);
  }
  bulk.push("SolidProp;1;1", "IsoMat;1;1000.;;0.3;1.");
  let spring = 500;
  const held = [];
  for (let j = 0; j <= 1; ++j)
    for (let k = 0; k <= 1; ++k) {
      held.push(id(0, 0, j, k));
      for (let c = 1; c <= 3; ++c) bulk.push(`SpringDofInline;${spring++};100.;${id(0, 1, j, k)};${c};${id(1, 0, j, k)};${c}`);
      bulk.push(`PointForceLoad;2;${id(1, 1, j, k)};;1.;1.;0.;${real(0.2 * (j - k))}`,
        `PointForceLoad;4;${id(1, 1, j, k)};;1.;0.;${real(0.3 + 0.1 * j)};0.5`);
    }
  bulk.push(`SinglePointConstrList;1;123;${held.join(";")}`);
  if (weight) bulk.push("GravityLoad;2;;2.;0.;-1.;0.");
  const cases = ["SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2"];
  if (!weight) cases.push("SubcaseStart;2", "SinglePointConstrSelection;1", "StaticLoadSelection;4");
  return { sharpEdges, text: ["[executive]", "SolutionSequence;101", "[case]", "DisplacementOutput;All",
    "StressOutput;All", ...cases, "[model]", ...bulk, "Parameter;AutoSingularityConstr;Yes", ""].join("\n") };
}

for (const weight of [false, true])
  test(`condensed statics of mixed hybrid solids recovered unit by unit gives the grid point stresses${weight ? " under their weight" : ""}`, () => {
    const { text, sharpEdges } = solidBlockPair({ weight });
    oor.writeFile("/work/condensation.oos", text);
    const deck = oor.readModel("/work/condensation.oos", { strict: true });
    const model = solver.modelFromReader(oor, deck, { condensation: true, elementFormulation: "MixedHybridFormulation",
      formulationGeometry: { sharpEdges } });
    try {
      const envelopes = [...envelopesOf("displacements", ["t1", "t2", "t3"], "absMax"),
        ...envelopesOf("stress", ["oxx", "txy", "vonMises"], "max")];
      const full = solver.run(model, "statics", { envelopes, keepsCaseTables: false });
      const condensed = solver.run(model, "statics", { ...UNIT_BY_UNIT, envelopes });
      assert.equal(condensed.condensation.unitByUnit, true, "the units recovered unit by unit");
      assert.ok(full.envelopes.some((table) => table.elementType === "SolidGridPoints"), "the grid point stresses");
      assertSameEnvelopes(full, condensed);
    } finally {
      model.delete();
      deck.delete();
    }
  });

// The plates free, joined by RigidBodyStar, under inertia relief on FreeBodySupport DOFs of the first plate: the condensed
// path solves its interface on six farthest translations and brings the displacements back to the gauge of the
// FreeBodySupport DOFs, the entity unknowns of the shells with the formulation's rigid fields (assembly::addRigidMotion).
function freePlatesUnderRelief() {
  return overlappingPlates("rigidBodyStar").replace(/SinglePointConstrSelection;[13]\n/g, "")
    .replace("[model]\n", "[model]\nParameter;InertiaRelief;-1\nFreeBodySupport;1;123;7;23;3;3\n");
}

test("condensed statics of free mixed hybrid plates under inertia relief is the full path's", () => {
  withMixedComponents(freePlatesUnderRelief(), (model) => {
    const full = solver.run(model, "statics");
    const condensed = solver.run(model, "statics", { condensation: "all" });
    assert.ok(!condensed.diagnostics.some((d) => d.severity === "error"), JSON.stringify(condensed.diagnostics));
    assert.ok(relativeDifference(full, condensed, "displacements") < MIXED_SAME_RESULT, "displacements");
    assert.ok(relativeDifference(full, condensed, "stress", "elementTables") < MIXED_SAME_RESULT, "stress");
  });
});

test("condensed statics of free mixed hybrid plates under inertia relief recovered unit by unit", () => {
  withMixedComponents(freePlatesUnderRelief(), (model) => {
    const envelopes = [...envelopesOf("displacements", ["t1", "t3", "r1", "r2"], "absMax"),
      ...envelopesOf("stress", ["vonMises"], "max")];
    const full = solver.run(model, "statics", { envelopes, keepsCaseTables: false });
    const condensed = solver.run(model, "statics", { ...UNIT_BY_UNIT, envelopes });
    assert.equal(condensed.condensation.unitByUnit, true, "the units recovered unit by unit");
    assertSameEnvelopes(full, condensed);
  });
});

test("envelopes are asked of a static analysis only", () => {
  withMixedComponents(overlappingPlates("springs"), (model) => {
    assert.throws(() => solver.run(model, "modes", { envelopes: envelopesOf("displacements", ["t1"], "max") }),
      /envelopes are offered for statics only/);
  });
});

// The values of every table of a kind of two runs, compared to the bit.
function assertSameBits(first, second, kind, tables = "nodalTables") {
  const of = (run) => run[tables].filter((table) => table.kind === kind).flatMap((table) => [...table.values]);
  assert.deepEqual(of(second), of(first), kind);
}

test("condensed statics of mixed hybrid plates takes its units from the cache", () => {
  const text = overlappingPlates("springs");
  withMixedComponents(text, (model) => {
    const cache = solver.condensationCache();
    try {
      const settings = { condensation: { units: "all", cache } };
      const first = solver.run(model, "statics", settings);
      assert.equal(cache.statistics().misses, 2, "the first run condenses both units");
      const second = solver.run(model, "statics", settings);
      const statistics = cache.statistics();
      assert.equal(statistics.memoryHits, 2, JSON.stringify(statistics));
      assert.equal(statistics.misses, 2, JSON.stringify(statistics));
      for (const kind of ["displacements", "singlePointConstrForces"]) assertSameBits(first, second, kind);
      assertSameBits(first, second, "stress", "elementTables");
      // The same deck in ClassicFormulation: other matrices, other keys.
      withComponents(text, (classic) => {
        solver.run(classic, "statics", settings);
        assert.equal(cache.statistics().misses, 4, JSON.stringify(cache.statistics()));
      });
      // The same deck with another geometry declaration (a facet), which the reader's stamps do not see: the
      // declarations of the model enter the key of every unit, both are condensed again.
      oor.writeFile("/work/condensation.oos", text);
      const deck = oor.readModel("/work/condensation.oos", { strict: true });
      const faceted = solver.modelFromReader(oor, deck, { condensation: true,
        elementFormulation: "MixedHybridFormulation", formulationGeometry: { rawElements: [1] } });
      try {
        solver.run(faceted, "statics", settings);
        assert.equal(cache.statistics().misses, 6, JSON.stringify(cache.statistics()));
      } finally {
        faceted.delete();
        deck.delete();
      }
    } finally {
      cache.delete();
    }
  });
});

// The eigenvalues of the first subcase of two runs, against the largest.
function eigenvalueDifference(full, condensed) {
  const roots = (run) => run.eigenvalues[0].rows.map((row) => row.eigenvalue);
  const [a, b] = [roots(full), roots(condensed)];
  assert.equal(b.length, a.length, "the same count of roots");
  const largest = Math.max(...a.map(Math.abs));
  return Math.max(...a.map((value, k) => Math.abs(value - b[k]))) / largest;
}

// Craig-Bampton keeps the fixed-interface modes of each unit beside its boundary: with more modes than a unit has
// interior unknowns, every one is kept and the roots are those of the full path to the accuracy of the units' modes
// (3e-8 here; fewer modes leave a part of the root: 3e-5 with 40 modes on plates of 2 × 2 elements, whose edges carry
// many unknowns).
const CRAIG_BAMPTON_MODES = 1000;
const CRAIG_BAMPTON_DIFFERENCE = 1e-6;
// The buckling roots of the mixed hybrid plates follow the rounding of the mass of their units, which the full path
// does not read: the vibration modes of a unit are the basis its differential stiffness is reduced on, and at degree
// 4 (the degree of these plates) the last of them are known less well than the first. Two masses equal to 1e-12 of
// each of their terms (the sums taken in another order) gave 4e-7 and 3e-6, the roots of the full path being the same
// to 12 digits; at degree 3 the difference is 1e-10.
const CRAIG_BAMPTON_MIXED_BUCKLING_DIFFERENCE = 1e-5;

// The plate pair of n × n ShellQuad4 each (one for the mixed hybrid formulation: its units small enough to keep every
// mode within the budget of a case), its subcases those of an eigenvalue analysis: two vibration subcases, or a compressive preload and its
// buckling.
function eigenPlatePair(analysis, n = 1) {
  const text = platePair("springs", n).replace("SinglePointConstrSelection;3", "SinglePointConstrSelection;1");
  if (analysis === "modes")
    return text.replace("SolutionSequence;101", "SolutionSequence;103")
      .replace("StaticLoadSelection;2", "EigenMethodSelection;3").replace("StaticLoadSelection;4", "EigenMethodSelection;3")
      + "LanczosEigenMethod;3;;;3\n";
  return text.replace("SolutionSequence;101", "SolutionSequence;105")
    .replace(/PointForceLoad;4;(\d+);;10\./g, "PointForceLoad;4;$1;;-10.")
    .replace("StaticLoadSelection;4", "StaticLoadSelection;4\nSubcaseStart;3\nSinglePointConstrSelection;1\n" +
      "EigenMethodSelection;3\nStaticSubcaseSelection;2") + "LanczosEigenMethod;3;;;2\n";
}

for (const analysis of ["modes", "buckling"])
  test(`Craig-Bampton ${analysis} of mixed hybrid plates are those of the full path`, () => {
    withMixedComponents(eigenPlatePair(analysis), (model) => {
      const full = solver.run(model, analysis);
      const condensed = solver.run(model, analysis,
        { condensation: { units: "all", modeCount: CRAIG_BAMPTON_MODES } });
      assert.ok(!condensed.diagnostics.some((d) => d.severity === "error"), JSON.stringify(condensed.diagnostics));
      assert.deepEqual(condensed.condensation.condensedUnits, [1, 2]);
      const difference = eigenvalueDifference(full, condensed);
      const limit = analysis === "buckling" ? CRAIG_BAMPTON_MIXED_BUCKLING_DIFFERENCE : CRAIG_BAMPTON_DIFFERENCE;
      assert.ok(difference < limit, `roots ${difference}`);
    });
  });

// A wing of two mixed hybrid plates (root and tip, each 2 × 2 ShellQuad4), joined across a gap by springs, trimmed on
// one lifting panel: the condensed path keeps the spline's grid points on the boundaries of their units. `extra`: the
// cards a case adds.
function twoPlateWing(extra = []) {
  const n = 2;
  const id = (plate, i, j) => plate * 100 + j * (n + 1) + i + 1;
  const bulk = [];
  const ids = [];
  for (const plate of [0, 1])
    for (let j = 0; j <= n; ++j)
      for (let i = 0; i <= n; ++i) {
        ids.push(id(plate, i, j));
        bulk.push(`Node;${id(plate, i, j)};;${real(i / n)};${real(plate * 1.2 + j / n)};0.`);
      }
  let element = 0;
  for (const plate of [0, 1])
    for (let j = 0; j < n; ++j)
      for (let i = 0; i < n; ++i)
        bulk.push(`ShellQuad4;${++element};1;${id(plate, i, j)};${id(plate, i + 1, j)};${id(plate, i + 1, j + 1)};` +
          `${id(plate, i, j + 1)}`);
  let spring = 500;
  for (let i = 0; i <= n; ++i)
    for (let c = 1; c <= 5; ++c)
      bulk.push(`SpringDofInline;${spring++};1.e4;${id(0, i, n)};${c};${id(1, i, 0)};${c}`);
  bulk.push(`SinglePointConstrList;1;123456;${Array.from({ length: n + 1 }, (_, i) => id(0, i, 0)).join(";")}`,
    "ShellProp;1;1;0.1;1;;1", "IsoMat;1;1.e6;;0.3;1.", "AeroStaticParams;0;0;1.;2.2;2.2",
    "AeroLiftingPanelProp;10", "AeroLiftingPanel;100;10;0;2;2;0;0;1;0.;0.;0.;1.;0.;2.2;0.;1.",
    `IdList;50;${ids.join(";")}`, "AeroSurfaceSpline;60;100;100;103;50", "AeroRigidTrimVariable;70;AngleOfAttack",
    "AeroTrim;5;0.1;10.;AngleOfAttack;0.05", ...extra);
  return ["[executive]", "SolutionSequence;144", "[case]", "DisplacementOutput;All", "SinglePointConstrForceOutput;All",
    "StressOutput;All", "SubcaseStart;1", "SinglePointConstrSelection;1", "TrimSelection;5", "[model]", ...bulk,
    ""].join("\n");
}

test("a condensed trim of a wing of two mixed hybrid plates is the full path's", () => {
  withMixedComponents(twoPlateWing(), (model) => {
    const full = solver.run(model, "aeroelastic");
    assert.ok(!full.diagnostics.some((d) => d.severity === "error"), JSON.stringify(full.diagnostics));
    const condensed = solver.run(model, "aeroelastic", { condensation: "all" });
    assert.ok(!condensed.diagnostics.some((d) => d.severity === "error"), JSON.stringify(condensed.diagnostics));
    assert.deepEqual(condensed.condensation.condensedUnits, [1, 2]);
    for (const kind of ["displacements", "singlePointConstrForces"])
      assert.ok(relativeDifference(full, condensed, kind) < MIXED_SAME_RESULT, kind);
    assert.ok(relativeDifference(full, condensed, "stress", "elementTables") < MIXED_SAME_RESULT, "stress");
  });
});

test("a condensed trim with a weighting of the forces and given pressures is the full path's", () => {
  // The pressures given beside the lattice's load the structure as loads of their own, at the grid points of the
  // spline: the boundaries of the units, as the loads of the boxes.
  const BOXES = 4;
  const cards = [`DirectMatrix;AeroPressureMatrix;0;2;1;0;${BOXES};1`,
    `DirectMatrix;AeroPressureMatrix;1;1;0.05;Through;${BOXES}`,
    `DirectMatrix;AeroWeightingMatrix;0;1;1;0;${2 * BOXES};${2 * BOXES}`,
    ...Array.from({ length: 2 * BOXES }, (_, k) => `DirectMatrix;AeroWeightingMatrix;${k + 1};${k + 1};1.2`)];
  withMixedComponents(twoPlateWing(cards), (model) => {
    const full = solver.run(model, "aeroelastic");
    assert.ok(!full.diagnostics.some((d) => d.severity === "error"), JSON.stringify(full.diagnostics));
    const condensed = solver.run(model, "aeroelastic", { condensation: "all" });
    assert.ok(!condensed.diagnostics.some((d) => d.severity === "error"), JSON.stringify(condensed.diagnostics));
    assert.deepEqual(condensed.condensation.condensedUnits, [1, 2]);
    for (const kind of ["displacements", "singlePointConstrForces"])
      assert.ok(relativeDifference(full, condensed, kind) < MIXED_SAME_RESULT, kind);
  });
  // And the given pressures do load the wing: without them the displacements differ.
  const tipOf = (text) => withMixedComponents(text, (model) => {
    const table = solver.run(model, "aeroelastic").nodalTables.find((candidate) => candidate.kind === "displacements");
    return Math.max(...Array.from(table.values, Math.abs));
  });
  assert.ok(Math.abs(tipOf(twoPlateWing(cards)) / tipOf(twoPlateWing(cards.slice(2))) - 1) > 1e-2);
});

test("the estimate of a trim gives its full path, names the path its condensation takes and what it leaves out", () => {
  withMixedComponents(twoPlateWing(), (model) => {
    const estimate = solver.estimate(model, "aeroelastic");
    assert.equal(estimate.path, "full");
    assert.equal(estimate.fits, true);
    assert.match(estimate.full.note, /aerodynamic matrices .* are not counted/);
    assert.equal(estimate.condensed.estimated, false);
    assert.ok(solver.run(model, "aeroelastic", { memoryBytes: estimate.full.memoryBytes }).report.peakBudgetBytes > 0);
    // With a condensation the run takes the condensed path: its memory plan, which the run enforces.
    const condensed = solver.estimate(model, "aeroelastic", { condensation: "all" });
    assert.equal(condensed.path, "condensed");
    assert.equal(condensed.condensed.estimated, true);
    assert.equal(condensed.condensed.lowerBound, false);
    assert.equal(condensed.fits, true);
    assert.match(condensed.condensed.note, /aerodynamic matrices .* are not counted/);
    const least = condensed.condensed.memoryBytes;
    const within = solver.run(model, "aeroelastic", { condensation: "all", memoryBytes: least });
    assert.ok(within.report.peakBudgetBytes > 0 && within.report.peakBudgetBytes <= least);
    assert.throws(() => solver.run(model, "aeroelastic", { condensation: "all", memoryBytes: least - 1 }),
      /memory budget/);
  });
});

// The grid point forces of a model of the mixed hybrid formulation (docs/mixed-hybrid-formulation-spec.md section
// 10.1) on the condensed path: the table of the full path, row by row. `connection` joins the plates: springs (on the
// rotations: observer relations, the formulation's rows) or a fastener (a relation of a card on the shells' unknowns).
// The second case is a combination of the two subcases, whose constraint sets differ: its balance is closed by the
// formulation's row.
function forceRowsOf(run) {
  return run.gridPointForces.flatMap((table) => Array.from(table.nodeIds, (node, r) => ({
    key: `${table.subcase}/${node}/${table.elementIds[r]}/${table.names[table.nameIndices[r]]}`,
    name: table.names[table.nameIndices[r]], values: Array.from(table.values.slice(6 * r, 6 * r + 6)) })));
}

for (const connection of ["rotationSprings", "fastener"])
  test(`the grid point forces of condensed mixed hybrid plates are the full path's connection=${connection}`, () => {
    const text = overlappingPlates(connection).replace("DisplacementOutput;All", "DisplacementOutput;All\nNodeForceOutput;All")
      .replace("[model]", "SubcaseCombination;5\nSubcaseCombinationFactors;1.5,-0.5\n[model]");
    withMixedComponents(text, (model) => {
      const full = solver.run(model, "statics");
      const condensed = solver.run(model, "statics", { condensation: "all" });
      assert.ok(!condensed.diagnostics.some((d) => d.severity === "error"), JSON.stringify(condensed.diagnostics));
      const [a, b] = [forceRowsOf(full), forceRowsOf(condensed)];
      assert.equal(full.gridPointForces.length, 3, "a table per subcase and one of the combination");
      const scale = Math.max(...a.flatMap((row) => row.values.map(Math.abs)));
      // The balance closes on the full path, at every grid point of every case.
      for (const row of a.filter((entry) => entry.name === "total"))
        for (const value of row.values) assert.ok(Math.abs(value) < 1e-8 * scale, `${row.key}: total ${value}`);
      const other = new Map(b.map((row) => [row.key, row.values]));
      assert.equal(b.length, a.length, "the same rows");
      for (const row of a) {
        const values = other.get(row.key);
        assert.ok(values, `the condensed path gives the row ${row.key}`);
        for (let c = 0; c < 6; ++c)
          assert.ok(Math.abs(values[c] - row.values[c]) < MIXED_SAME_RESULT * scale,
            `${row.key} component ${c + 1}: ${values[c]}, the full path's ${row.values[c]}`);
      }
    });
  });

// ---------------------------------------------------------------------------------------------------------------------
// The automatic units: the solver cuts the model along the elimination tree of its stiffness matrix
// (modelFromReader's condensation: "automatic"), and the reader gives each unit what it holds beside its elements, its
// boundary and its revision stamp. A model of one component is then condensed too.

// A square plate of n × n ShellQuad4 in one component, clamped along x = 0, loaded along x = 1 out of its plane and in
// it; `analysis`: "statics", or "modes" (its first six modes).
const ONE_PLATE_DIVISIONS = 16;
export function onePlate(n = ONE_PLATE_DIVISIONS, analysis = "statics") {
  const id = (i, j) => i * (n + 1) + j + 1;
  const bulk = [];
  for (let i = 0; i <= n; ++i)
    for (let j = 0; j <= n; ++j) bulk.push(`Node;${id(i, j)};;${real(i / n)};${real(j / n)};0.`);
  let element = 1;
  for (let i = 0; i < n; ++i)
    for (let j = 0; j < n; ++j)
      bulk.push(`ShellQuad4;${element++};1;${id(i, j)};${id(i + 1, j)};${id(i + 1, j + 1)};${id(i, j + 1)}`);
  bulk.push("ShellProp;1;1;0.01;1;;1", "IsoMat;1;7.e10;;0.3;2700.");
  for (let j = 0; j <= n; ++j) bulk.push(`SinglePointConstrList;1;123456;${id(0, j)}`);
  for (let j = 0; j <= n; ++j) bulk.push(`PointForceLoad;2;${id(n, j)};;1.;0.;0.3;1.`);
  const control = analysis === "statics"
    ? ["SinglePointConstrSelection;1", "DisplacementOutput;All", "SinglePointConstrForceOutput;All",
      "StressOutput;All", "SubcaseStart;1", "StaticLoadSelection;2"]
    : ["SinglePointConstrSelection;1", "DisplacementOutput;All", "EigenMethodSelection;5"];
  if (analysis !== "statics") bulk.push("LanczosEigenMethod;5;;;6");
  return ["[executive]", `SolutionSequence;${analysis === "statics" ? 101 : 103}`, "[case]", ...control, "[model]",
    ...bulk, "Parameter;AutoSingularityConstr;Yes", ""].join("\n");
}

// Runs `action(model)` on a model read with automatic units of at most `maxUnitBytes` (undefined: the solver's bound).
function withAutomaticUnits(text, maxUnitBytes, action, options = {}) {
  oor.writeFile("/work/condensation.oos", text);
  const deck = oor.readModel("/work/condensation.oos", { strict: true });
  let model;
  try {
    model = solver.modelFromReader(oor, deck, { ...options,
      condensation: maxUnitBytes === undefined ? "automatic" : { units: "automatic", maxUnitBytes } });
    return action(model);
  } finally {
    model?.delete();
    deck.delete();
  }
}

// The bounds that cut the plate of ONE_PLATE_DIVISIONS into a few units and into many (4 and 23 on this plate).
const FEW_UNITS_BYTES = 1e6;
const MANY_UNITS_BYTES = 1e5;

for (const maxUnitBytes of [FEW_UNITS_BYTES, MANY_UNITS_BYTES])
  test(`the automatic units of a plate of one component give the statics of the full path maxUnitBytes=${maxUnitBytes}`,
    () => {
      withAutomaticUnits(onePlate(), maxUnitBytes, (model) => {
        const units = model.condensationUnits();
        assert.ok(units.unitCount > 1, `the plate is cut: ${JSON.stringify(units)}`);
        assert.equal(units.maxUnitBytes, maxUnitBytes);
        assert.ok(units.largestUnitBytes <= maxUnitBytes, "every unit within the bound");
        assert.ok(units.interfaceDofs > 0 && units.interfaceDofs < units.dofs, "an interface above the units");
        const full = solver.run(model, "statics");
        assert.equal(full.condensation, null, "a run without condensation is the full path");
        const condensed = solver.run(model, "statics", { condensation: "all" });
        assert.equal(condensed.condensation.condensedUnits.length, units.unitCount, "every unit condensed");
        assert.deepEqual(condensed.condensation.fullUnits, []);
        assertSameResults(full, condensed);
        // The units are those of the model: one of them listed, the others kept full.
        const [first] = condensed.condensation.condensedUnits;
        const listed = solver.run(model, "statics", { condensation: [first] });
        assert.deepEqual(listed.condensation.condensedUnits, [first]);
        assert.equal(listed.condensation.fullUnits.length, units.unitCount - 1);
        assertSameResults(full, listed);
      });
    });

test("the recommended plan of automatic units keeps full the small ones and gives the statics of the full path", () => {
  withAutomaticUnits(onePlate(), MANY_UNITS_BYTES, (model) => {
    const full = solver.run(model, "statics");
    const condensed = solver.run(model, "statics", { condensation: "recommended" });
    const { condensedUnits, fullUnits } = condensed.condensation;
    assert.ok(condensedUnits.length > 0 && fullUnits.length > 0, JSON.stringify(condensed.condensation));
    assert.equal(condensedUnits.length + fullUnits.length, model.condensationUnits().unitCount);
    assertSameResults(full, condensed);
  });
});

test("automatic units give the same bits in every memory mode", () => {
  withAutomaticUnits(onePlate(), FEW_UNITS_BYTES, (model) => {
    const speed = solver.run(model, "statics", { condensation: { units: "all", memoryMode: "speed" } });
    const low = solver.run(model, "statics", { condensation: { units: "all", memoryMode: "low_memory" } });
    for (const kind of ["displacements", "singlePointConstrForces"]) assertSameBits(speed, low, kind);
    assertSameBits(speed, low, "stress", "elementTables");
  });
});

test("a model whose factor fits the bound of the automatic units is one unit, on the full path", () => {
  withAutomaticUnits(onePlate(), undefined, (model) => {
    assert.equal(model.condensationUnits().unitCount, 1);
    assert.equal(model.condensationUnits().interfaceDofs, 0);
    const run = solver.run(model, "statics", { condensation: "recommended" });
    assert.deepEqual(run.condensation.condensedUnits, []);
    assert.match(run.condensation.note, /one unit/);
  });
});

// Six divisions a plate and a bound of 30 kB cut each plate of the pair: the connections between the plates are then
// inside a unit or on the interface as the dissection puts their points.
const PAIR_DIVISIONS = 6;
const PAIR_UNIT_BYTES = 3e4;
for (const connection of CONNECTIONS)
  test(`the automatic units of two plates give the statics of the full path connection=${connection}`, () => {
    withAutomaticUnits(platePair(connection, PAIR_DIVISIONS), PAIR_UNIT_BYTES, (model) => {
      assert.ok(model.condensationUnits().unitCount > 2, "more units than plates");
      const full = solver.run(model, "statics");
      const condensed = solver.run(model, "statics", { condensation: "all" });
      assert.ok(condensed.condensation.condensedUnits.length > 2, JSON.stringify(condensed.condensation));
      assertSameResults(full, condensed);
    });
  });

// Craig-Bampton on the automatic units of the plate: each unit keeps its fixed-interface modes below the cut-off, and
// the first six roots are those of the full path within 3e-5 (measured: 5e-8 for the first, 2.6e-5 for the sixth).
const AUTOMATIC_MODES_DIFFERENCE = 1e-4;
test("Craig-Bampton modes on the automatic units of a plate are close to those of the full path", () => {
  withAutomaticUnits(onePlate(ONE_PLATE_DIVISIONS, "modes"), FEW_UNITS_BYTES, (model) => {
    const full = solver.run(model, "modes");
    const condensed = solver.run(model, "modes", { condensation: "all" });
    assert.ok(!condensed.diagnostics.some((d) => d.severity === "error"), JSON.stringify(condensed.diagnostics));
    assert.ok(condensed.condensation.condensedUnits.length > 1);
    const difference = eigenvalueDifference(full, condensed);
    assert.ok(difference < AUTOMATIC_MODES_DIFFERENCE, `roots ${difference}`);
  });
});

test("the automatic units of a model are taken from the condensation cache by their stamps", () => {
  withAutomaticUnits(onePlate(), FEW_UNITS_BYTES, (model) => {
    const cache = solver.condensationCache();
    try {
      const settings = { condensation: { units: "all", cache } };
      const first = solver.run(model, "statics", settings);
      const count = first.condensation.condensedUnits.length;
      assert.equal(cache.statistics().misses, count, "the first run condenses every unit");
      const second = solver.run(model, "statics", settings);
      assert.equal(cache.statistics().memoryHits, count, JSON.stringify(cache.statistics()));
      for (const kind of ["displacements", "singlePointConstrForces"]) assertSameBits(first, second, kind);
      assertSameBits(first, second, "stress", "elementTables");
    } finally {
      cache.delete();
    }
  });
});

test("the units of a model are named components or automatic, and a bound no part fits is refused", () => {
  oor.writeFile("/work/condensation.oos", onePlate());
  const deck = oor.readModel("/work/condensation.oos", { strict: true });
  try {
    assert.throws(() => solver.modelFromReader(oor, deck, { condensation: "all" }), TypeError);
    assert.throws(() => solver.modelFromReader(oor, deck, { condensation: { units: "automatic", bound: 1 } }),
      TypeError);
    assert.throws(() => solver.modelFromReader(oor, deck, { condensation: { units: "automatic", maxUnitBytes: 1 } }),
      /no part of the model fits/);
    for (const condensation of [true, "components", { units: "components" }]) {
      const model = solver.modelFromReader(oor, deck, { condensation });
      try {
        assert.equal(model.condensationUnits(), null, "the units are the components of the reader");
        assert.match(solver.run(model, "statics", { condensation: "all" }).condensation.note, /one unit/);
      } finally {
        model.delete();
      }
    }
  } finally {
    deck.delete();
  }
});

// The mixed hybrid formulation has unknowns on the edges, the faces and the interiors of its elements: its entity
// nodes are nodes of the graph the dissection cuts, and go to the units of their elements or to the interface. A plate
// of 6 × 6 ShellQuad4 cut into 11 units, and two plates joined by fasteners.
const MIXED_PLATE_DIVISIONS = 6;
const MIXED_PLATE_UNIT_BYTES = 1e6;
const MIXED_PAIR_UNIT_BYTES = 2e5;
const MIXED_FORMULATION = { elementFormulation: "MixedHybridFormulation", formulationGeometry: {} };
for (const [name, text, maxUnitBytes] of [
  ["a plate of one component", onePlate(MIXED_PLATE_DIVISIONS), MIXED_PLATE_UNIT_BYTES],
  ["two plates joined by fasteners", overlappingPlates("fastener"), MIXED_PAIR_UNIT_BYTES]])
  test(`the automatic units of mixed hybrid shells give the statics of the full path: ${name}`, () => {
    withAutomaticUnits(text, maxUnitBytes, (model) => {
      assert.ok(model.condensationUnits().unitCount > 2, JSON.stringify(model.condensationUnits()));
      const full = solver.run(model, "statics");
      const condensed = solver.run(model, "statics", { condensation: "all" });
      assert.ok(!condensed.diagnostics.some((d) => d.severity === "error"), JSON.stringify(condensed.diagnostics));
      assert.equal(condensed.condensation.condensedUnits.length, model.condensationUnits().unitCount);
      assert.ok(relativeDifference(full, condensed, "displacements") < MIXED_SAME_RESULT, "displacements");
      assert.ok(relativeDifference(full, condensed, "stress", "elementTables") < MIXED_SAME_RESULT, "stress");
    }, MIXED_FORMULATION);
  });

// The first condensed static analysis of a model plans with the planner its automatic units were made with, and, in
// an element formulation, takes the model of the formulation that planner built and runs in its memory budget. The
// analyses after it, and one that names another memory, build their own: the same results.
const OWN_MEMORY_BYTES = 2 ** 30;
for (const firstRun of ["in the memory of the units", "in a memory of its own"])
  test(`the first condensed analysis of mixed hybrid shells cut by the solver gives the results of the next, ${firstRun}`,
    () => {
      withAutomaticUnits(onePlate(MIXED_PLATE_DIVISIONS), MIXED_PLATE_UNIT_BYTES, (model) => {
        const settings = firstRun === "in a memory of its own"
          ? { condensation: "all", memoryBytes: OWN_MEMORY_BYTES } : { condensation: "all" };
        const first = solver.run(model, "statics", settings);
        const next = solver.run(model, "statics", { condensation: "all" });
        const full = solver.run(model, "statics");
        for (const run of [first, next]) {
          assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
          assert.equal(run.condensation.condensedUnits.length, model.condensationUnits().unitCount);
          assert.ok(relativeDifference(full, run, "displacements") < MIXED_SAME_RESULT, "displacements");
          assert.ok(relativeDifference(full, run, "stress", "elementTables") < MIXED_SAME_RESULT, "stress");
        }
        assert.deepEqual(first.diagnostics.map((d) => d.code).sort(), next.diagnostics.map((d) => d.code).sort(),
          "the first analysis reports what the next ones report");
      }, MIXED_FORMULATION);
    });

// The path left to the solver (run's condensation: "automatic"): it plans every unit, estimates the memory and the
// time of both paths and takes one, which the summary names with its reason.
test("the solver left the choice takes the full path of a small plate, and says why", () => {
  withAutomaticUnits(onePlate(), FEW_UNITS_BYTES, (model) => {
    const full = solver.run(model, "statics");
    const chosen = solver.run(model, "statics", { condensation: "automatic" });
    assert.equal(chosen.condensation.pathChosen, true);
    assert.equal(chosen.condensation.path, "full");
    assert.match(chosen.condensation.pathChoice, /^the full path: .*fits the memory budget/);
    assert.deepEqual(chosen.condensation.condensedUnits, []);
    assert.equal(chosen.condensation.fullUnits.length, model.condensationUnits().unitCount);
    assert.equal(chosen.condensation.interfaceDofs, 0);
    for (const kind of ["displacements", "singlePointConstrForces"]) assertSameBits(full, chosen, kind);
    assertSameBits(full, chosen, "stress", "elementTables");
    // The units named by the caller: no choice of the solver.
    const named = solver.run(model, "statics", { condensation: "all" });
    assert.equal(named.condensation.pathChosen, false);
    assert.equal(named.condensation.path, "condensed");
    assert.equal(named.condensation.pathChoice, "");
  });
});

test("the solver left the choice of the path of normal modes reads the size of the model", () => {
  withAutomaticUnits(onePlate(ONE_PLATE_DIVISIONS, "modes"), FEW_UNITS_BYTES, (model) => {
    const chosen = solver.run(model, "modes", { condensation: "automatic" });
    assert.equal(chosen.condensation.path, "full");
    assert.match(chosen.condensation.pathChoice, /at most FULL_PATH_MAX_DOFS/);
    assert.equal(chosen.report.eigenSolver, "lanczos");
  });
});

test("the solver left the choice of the path of a model of one unit takes the full path", () => {
  withComponents(onePlate(), (model) => {
    const chosen = solver.run(model, "statics", { condensation: "automatic" });
    assert.equal(chosen.condensation.pathChosen, true);
    assert.equal(chosen.condensation.path, "full");
    assert.match(chosen.condensation.pathChoice, /^the full path: .*one unit/);
  });
});

// A plate of 32 × 32 ShellQuad4 whose full path is estimated at 15.5 MB by the choice of the path (it passes in
// 14.9 MB) and whose condensed path recovered in sequence is planned at 13.6 MB (its run holds 9.9 MB): within 14 MB
// the full path is refused, and the solver left the choice takes the condensed path, which gives the results of the
// full path with all the memory.
const TIGHT_PLATE_DIVISIONS = 32;
const TIGHT_MEMORY_BYTES = 14e6;
test("the solver left the choice takes the condensed path when the full factor does not fit the memory", () => {
  withAutomaticUnits(onePlate(TIGHT_PLATE_DIVISIONS), MANY_UNITS_BYTES, (model) => {
    assert.throws(() => solver.run(model, "statics", { memoryBytes: TIGHT_MEMORY_BYTES }), /memory budget exceeded/);
    const chosen = solver.run(model, "statics",
      { memoryBytes: TIGHT_MEMORY_BYTES, condensation: { units: "automatic", memoryMode: "auto" } });
    assert.equal(chosen.condensation.path, "condensed");
    assert.match(chosen.condensation.pathChoice, /^the condensed path: the full path's estimated memory/);
    assert.ok(chosen.condensation.condensedUnits.length > 1);
    assert.ok(chosen.report.peakBudgetBytes <= TIGHT_MEMORY_BYTES);
    assertSameResults(solver.run(model, "statics"), chosen);
  });
});

// The estimate of a run (solver.estimate): whether it fits the memory it may use, found without running it. The
// estimate of a path is the smallest budget it is estimated to pass in: a run given that budget passes, and a run
// given half of it does not, so the estimate bounds the need from above without being loose.
const sumOf = (terms) => terms.reduce((sum, term) => sum + term.bytes, 0);
test("the estimate of a static run bounds the smallest memory its full path passes in", () => {
  withModelOf(onePlate(TIGHT_PLATE_DIVISIONS), (model) => {
    const estimate = solver.estimate(model, "statics");
    assert.equal(estimate.path, "full");
    assert.equal(estimate.pathChoice, "");
    assert.equal(estimate.fits, true);
    assert.match(estimate.advice, /^the run fits: the full path needs about /);
    assert.ok(estimate.solvedDofs > 0 && estimate.solvedDofs < estimate.dofs);
    assert.ok(estimate.full.estimated && estimate.full.fits);
    assert.equal(sumOf(estimate.full.terms), estimate.full.memoryBytes);
    assert.deepEqual(estimate.full.terms.map((term) => term.bytes),
      estimate.full.terms.map((term) => term.bytes).sort((a, b) => b - a), "the terms largest first");
    assert.ok(estimate.full.terms.some((term) => term.name === "factor"));
    const within = solver.run(model, "statics", { memoryBytes: estimate.full.memoryBytes });
    assert.ok(within.report.peakBudgetBytes <= estimate.full.memoryBytes);
    assert.equal(estimate.dofs, within.report.dofs);
    assert.equal(estimate.solvedDofs, within.report.solvedDofs);
    assert.throws(() => solver.run(model, "statics", { memoryBytes: estimate.full.memoryBytes / 2 }),
      /memory budget exceeded/);
    // The same estimate on any number of threads: the smallest budget is that of one thread.
    assert.equal(solver.estimate(model, "statics", { threads: 1 }).full.memoryBytes, estimate.full.memoryBytes);
  });
});

// A grid point of solids alone has no stiffness on its rotations: a run holds them, and the estimate leaves them out
// of the equations it counts. Two SolidHexa of eight grid points each, four of them held: 3 × 12 equations.
const SOLID_PAIR_EQUATIONS = 36;
test("the estimate of a model of solids counts the equations its run factorises", () => {
  withModelOf(solidBlockPair().text, (model) => {
    const estimate = solver.estimate(model, "statics");
    assert.equal(estimate.solvedDofs, SOLID_PAIR_EQUATIONS);
    const run = solver.run(model, "statics", { memoryBytes: estimate.full.memoryBytes });
    assert.equal(run.report.solvedDofs, SOLID_PAIR_EQUATIONS);
  });
});

test("the estimate of a run that does not fit names the path that does, and a run agrees", () => {
  withAutomaticUnits(onePlate(TIGHT_PLATE_DIVISIONS), MANY_UNITS_BYTES, (model) => {
    // The full path within 14 MB: refused by the estimate as by the run; the condensed path of the memory mode
    // "auto" fits, which the advice says.
    const condensation = { units: "automatic", memoryMode: "auto" };
    const full = solver.estimate(model, "statics", { memoryBytes: TIGHT_MEMORY_BYTES });
    assert.equal(full.budgetBytes, TIGHT_MEMORY_BYTES);
    assert.equal(full.path, "full");
    assert.equal(full.fits, false);
    assert.equal(full.full.fits, false);
    assert.match(full.advice, /^the run does not fit: the full path needs about .* above the 14 MB it may use/);
    // The solver left the choice: the estimate names the path the run takes, with the reason the run gives.
    const chosen = solver.estimate(model, "statics", { memoryBytes: TIGHT_MEMORY_BYTES, condensation });
    assert.equal(chosen.path, "condensed");
    assert.equal(chosen.fits, true);
    assert.ok(chosen.condensed.estimated && chosen.condensed.fits);
    assert.ok(chosen.condensed.memoryBytes <= TIGHT_MEMORY_BYTES);
    assert.ok(chosen.condensed.terms.length > 0);
    assert.match(chosen.advice, /^the run fits: the condensed path needs about /);
    const run = solver.run(model, "statics", { memoryBytes: TIGHT_MEMORY_BYTES, condensation });
    assert.equal(run.condensation.path, chosen.path);
    assert.equal(run.condensation.pathChoice, chosen.pathChoice);
  });
});

test("the estimate of the condensed path is the memory its run requires before it condenses", () => {
  withAutomaticUnits(onePlate(TIGHT_PLATE_DIVISIONS), MANY_UNITS_BYTES, (model) => {
    // The memory mode "speed" keeps every recovery; "auto" comes down to the strategy that keeps the least.
    const speed = solver.estimate(model, "statics", { condensation: "all" });
    assert.equal(speed.path, "condensed");
    assert.match(speed.condensed.note, /the memory modes auto and low_memory need at least /);
    const auto = solver.estimate(model, "statics", { condensation: { units: "all", memoryMode: "auto" } });
    assert.ok(auto.condensed.memoryBytes < speed.condensed.memoryBytes);
    assert.ok(solver.run(model, "statics",
      { condensation: "all", memoryBytes: speed.condensed.memoryBytes }).report.peakBudgetBytes > 0);
    assert.throws(() => solver.run(model, "statics",
      { condensation: "all", memoryBytes: speed.condensed.memoryBytes - 1 }), /memory budget exceeded/);
  });
});

test("the estimate says what it has no figure for, and refuses what a run refuses", () => {
  // A model read without its units: no condensed path to estimate.
  withModelOf(onePlate(), (model) => {
    const estimate = solver.estimate(model);
    assert.equal(estimate.full.estimated, true);
    assert.equal(estimate.condensed.estimated, false);
    assert.equal(estimate.condensed.fits, null);
    assert.match(estimate.condensed.note, /read without its component tables/);
    // A budget below the model itself is an answer, not an error.
    const tiny = solver.estimate(model, "statics", { memoryBytes: 1000 });
    assert.equal(tiny.fits, false);
    assert.match(tiny.advice, /^the run does not fit: the model of the analysis alone needs more than /);
    assert.throws(() => solver.estimate(model, "statics", { memory: 1000 }),
      (error) => error instanceof TypeError && /unknown key 'memory'/.test(error.message));
    assert.throws(() => solver.estimate(model, "statics", { condensation: "all" }), /component tables/);
    assert.throws(() => solver.estimate(model, "statics", { eigenSolver: "substructuring" }),
      /chosen for normal modes and buckling only/);
  });
  // A model of one unit: nothing to condense.
  withComponents(onePlate(), (model) => {
    const estimate = solver.estimate(model, "statics", { condensation: "all" });
    assert.equal(estimate.path, "full");
    assert.equal(estimate.condensed.estimated, false);
    assert.match(estimate.condensed.note, /^no unit to condense: .*one unit/);
  });
});

// ---------------------------------------------------------------------------------------------------------------------
// What the units are made of, the cache in a folder, and the condensed path of a design.

test("the units of a model are listed with their elements and their boundary", () => {
  const n = PLATE_DIVISIONS;
  withComponents(platePair("springs"), (model) => {
    const table = model.condensationUnitTable();
    assert.deepEqual([...table.unitIds], [1, 2]);
    assert.deepEqual([...table.elementCounts], [n * n, n * n]);
    // The points of each plate that the springs across the gap use.
    assert.deepEqual([...table.boundaryCounts], [n + 1, n + 1]);
    assert.deepEqual([...table.elementUnits], [...Array(n * n).fill(1), ...Array(n * n).fill(2)]);
    assert.deepEqual([...table.elementIds], Array.from({ length: 2 * n * n }, (_, e) => e + 1));
    assert.equal(table.boundaryNodeIds.length, 2 * (n + 1));
    // A unit named from the table is the unit the run keeps full.
    const run = solver.run(model, "statics", { condensation: { units: "all", fullUnits: [table.unitIds[1]] } });
    assert.deepEqual(run.condensation.fullUnits, [2]);
  });
  withAutomaticUnits(onePlate(), FEW_UNITS_BYTES, (model) => {
    const table = model.condensationUnitTable();
    assert.equal(table.unitIds.length, model.condensationUnits().unitCount);
    assert.equal(table.elementIds.length, table.elementCounts.reduce((sum, count) => sum + count, 0));
    assert.equal(new Set(table.elementIds).size, table.elementIds.length, "an element in one unit at most");
    assert.ok(table.boundaryCounts.every((count) => count > 0), "every unit of a plate cut in pieces has a boundary");
  });
  // A model read without its component tables has no unit to list.
  oor.writeFile("/work/condensation.oos", platePair("springs"));
  const deck = oor.readModel("/work/condensation.oos", { strict: true });
  const model = solver.modelFromReader(oor, deck);
  try {
    assert.throws(() => model.condensationUnitTable(), /component tables/);
  } finally {
    model.delete();
    deck.delete();
  }
});

test("a condensation cache in a folder serves a cache made later on the same folder", () => {
  const folder = "/work/condensation-cache";
  withComponents(platePair("springs"), (model) => {
    const first = solver.condensationCache({ folder });
    let reference;
    try {
      assert.equal(first.folder(), folder);
      reference = solver.run(model, "statics", { condensation: { units: "all", cache: first } });
      const info = first.info();
      assert.equal(info.folder, folder);
      assert.equal(info.reductionEntries, 2, JSON.stringify(info));
      assert.equal(info.unitCount, 2);
      assert.ok(info.reductionBytes > 0 && info.maxBytes >= info.reductionBytes, JSON.stringify(info));
      assert.equal(first.statistics().stores, 2);
    } finally {
      first.delete();
    }
    // Another cache object, as another run of the program makes it: the units are read from the files.
    const second = solver.condensationCache({ folder, memoryBytes: 1 << 20 });
    try {
      const again = solver.run(model, "statics", { condensation: { units: "all", cache: second } });
      const statistics = second.statistics();
      assert.equal(statistics.diskHits, 2, JSON.stringify(statistics));
      assert.equal(statistics.misses, 0, JSON.stringify(statistics));
      assert.ok(statistics.bytesRead > 0);
      for (const kind of ["displacements", "singlePointConstrForces"]) assertSameBits(reference, again, kind);
      assert.deepEqual(second.verify(), []);
      // Nothing of another model to remove, then everything.
      assert.equal(second.clear({ modelTag: "another model" }).removedEntries, 0);
      const cleared = second.clear();
      assert.equal(cleared.removedEntries, 2, JSON.stringify(cleared));
      assert.equal(second.info().reductionEntries, 0);
      assert.throws(() => second.clear({ kind: "modes" }), /kind must be/);
    } finally {
      second.delete();
    }
  });
  const inMemory = solver.condensationCache();
  try {
    assert.equal(inMemory.folder(), null);
    assert.equal(inMemory.info().folder, null);
  } finally {
    inMemory.delete();
  }
  assert.throws(() => solver.condensationCache({ directory: folder }), /directory/);
  assert.throws(() => solver.condensationCache({ memoryBytes: -1 }), /memoryBytes must be a number from 0/);
  assert.throws(() => solver.condensationCache({ folder, maxBytes: 1000, recoveryMaxBytes: 2000 }), /recovery/i);
});

// The plate pair joined by springs with a design: the thickness of plate B (its own property, 2) is the variable, the
// transverse displacement of its far corner and of a point of plate A the responses. Plate B is unit 2.
function designedPlatePair(n = PLATE_DIVISIONS) {
  const lines = platePair("springs", n).trimEnd().split("\n").map((line) => {
    const fields = line.split(";");
    const isOfPlateB = fields[0] === "ShellQuad4" && Number(fields[1]) > n * n;
    return isOfPlateB ? ["ShellQuad4", fields[1], "2", ...fields.slice(3)].join(";") : line;
  });
  const corner = 1000 + n * (n + 1) + 1;
  const inside = (n - 1) * (n + 1) + 2;
  return [...lines, "ShellProp;2;1;0.1;1;;1", "DesignVar;1;THICK;0.1;0.02;1.",
    "DesignPropRelationLinear;1;ShellProp;2;thickness;;;;1;1.", `DesignRespStructural;10;TIP;Displacement;;;3;;${corner}`,
    `DesignRespStructural;11;ROOT;Displacement;;;3;;${inside}`, ""].join("\n");
}

// The responses and the gradients of a design point, by response ID.
function designValues(problem, x) {
  const point = problem.evaluate(x);
  try {
    const values = Object.fromEntries(point.values().responses.map((r) => [r.id, [...r.values]]));
    const gradients = Object.fromEntries(point.gradients().responses.map((r) => [r.id, [...r.values]]));
    return { values, gradients };
  } finally {
    point.delete();
  }
}

// The largest relative difference between two sets of values by response ID.
function designDifference(reference, other) {
  let difference = 0;
  for (const [id, values] of Object.entries(reference))
    values.forEach((value, k) => {
      difference = Math.max(difference, Math.abs(other[id][k] - value) / Math.max(Math.abs(value), Number.MIN_VALUE));
    });
  return difference;
}

// Runs `action(deck)` on the designed plate pair.
function withDesignedPlates(text, action) {
  oor.writeFile("/work/condensed-design.oos", text);
  const deck = oor.readModel("/work/condensed-design.oos", { strict: true });
  try {
    return action(deck);
  } finally {
    deck.delete();
  }
}

const DESIGN_ANALYSES = { statics: [1] };
// The design point of the comparisons: away from the initial thickness, so that the overlay of the point is read.
const DESIGN_POINT = [0.13];

for (const units of ["recommended", "all"])
  test(`a design on the condensed path gives the responses and the gradients of the full path units=${units}`, () => {
    withDesignedPlates(designedPlatePair(), (deck) => {
      const full = solver.optimizationFromReader(oor, deck, {}, { analyses: DESIGN_ANALYSES });
      const condensed = solver.optimizationFromReader(oor, deck, {},
        { analyses: DESIGN_ANALYSES, condensation: units });
      try {
        assert.equal(full.info.condensation, null, "a design without condensation reports none");
        const summary = condensed.info.condensation;
        // Plate B, which the variable drives, stays full where the solver is left the choice of the units.
        assert.deepEqual(summary.condensedUnits, units === "recommended" ? [1] : [1, 2]);
        assert.deepEqual(summary.fullUnits, units === "recommended" ? [2] : []);
        assert.equal(summary.path, "condensed");
        assert.deepEqual(summary.diagnostics, []);
        const reference = designValues(full, DESIGN_POINT);
        const found = designValues(condensed, DESIGN_POINT);
        assert.ok(Math.abs(reference.values[10][0]) > 0 && Math.abs(reference.gradients[10][0]) > 0);
        assert.ok(designDifference(reference.values, found.values) < SAME_RESULT, "responses");
        assert.ok(designDifference(reference.gradients, found.gradients) < 1e-7, "gradients");
      } finally {
        full.delete();
        condensed.delete();
      }
    });
  });

test("a design on the condensed path takes from the cache the units its variables do not drive", () => {
  withDesignedPlates(designedPlatePair(), (deck) => {
    const cache = solver.condensationCache();
    const problem = solver.optimizationFromReader(oor, deck, {},
      { analyses: DESIGN_ANALYSES, condensation: { units: "recommended", cache } });
    const every = solver.optimizationFromReader(oor, deck, {},
      { analyses: DESIGN_ANALYSES, condensation: { units: "all", cache } });
    try {
      const first = designValues(problem, DESIGN_POINT);
      assert.equal(cache.statistics().misses, 1, "plate A is condensed at the first point");
      const second = designValues(problem, [0.2]);
      let statistics = cache.statistics();
      assert.equal(statistics.memoryHits, 1, JSON.stringify(statistics));
      assert.equal(statistics.misses, 1, JSON.stringify(statistics));
      assert.ok(designDifference(first.values, second.values) > 1e-3, "another design point, other responses");
      // With every unit condensed, plate B is condensed again at each point: its design stamp is part of its key.
      designValues(every, DESIGN_POINT);
      designValues(every, [0.2]);
      statistics = cache.statistics();
      assert.equal(statistics.misses, 3, JSON.stringify(statistics));
      assert.equal(statistics.memoryHits, 3, JSON.stringify(statistics));
      // The same point again changes nothing: both units come from the cache.
      designValues(every, [0.2]);
      assert.equal(cache.statistics().misses, 3, JSON.stringify(cache.statistics()));
    } finally {
      problem.delete();
      every.delete();
      cache.delete();
    }
  });
});

test("a design left the choice of the path takes the full path of a small model, and says why", () => {
  withDesignedPlates(designedPlatePair(), (deck) => {
    const full = solver.optimizationFromReader(oor, deck, {}, { analyses: DESIGN_ANALYSES });
    const chosen = solver.optimizationFromReader(oor, deck, {},
      { analyses: DESIGN_ANALYSES, condensation: "automatic" });
    try {
      const summary = chosen.info.condensation;
      assert.equal(summary.pathChosen, true);
      assert.equal(summary.path, "full");
      assert.match(summary.pathChoice, /^the full path: /);
      assert.deepEqual(summary.condensedUnits, []);
      assert.deepEqual(designValues(chosen, DESIGN_POINT), designValues(full, DESIGN_POINT),
        "the bits of the full path");
    } finally {
      full.delete();
      chosen.delete();
    }
  });
});

test("the normal modes of a design on the condensed path are close to those of the full path", () => {
  // Three roots of the two plates beside the static responses; Craig-Bampton keeps the modes of each unit below its
  // cut-off, so the roots and their derivatives are approximate.
  const text = designedPlatePair().replace("[model]",
    "SubcaseStart;7\nSinglePointConstrSelection;1\nEigenMethodSelection;9\n[model]") +
    "LanczosEigenMethod;9;;;2\nDesignRespStructural;20;F1;Frequency;;;1\nDesignRespStructural;21;F2;Frequency;;;2\n";
  const analyses = { statics: [1], modes: [7] };
  withDesignedPlates(text, (deck) => {
    const full = solver.optimizationFromReader(oor, deck, {}, { analyses });
    const condensed = solver.optimizationFromReader(oor, deck, {}, { analyses, condensation: "recommended" });
    try {
      assert.deepEqual(condensed.info.condensation.condensedUnits, [1]);
      const reference = designValues(full, DESIGN_POINT);
      const found = designValues(condensed, DESIGN_POINT);
      assert.ok(reference.values[20][0] > 0 && reference.values[21][0] > reference.values[20][0]);
      const roots = designDifference({ 20: reference.values[20], 21: reference.values[21] }, found.values);
      const rates = designDifference({ 20: reference.gradients[20], 21: reference.gradients[21] }, found.gradients);
      assert.ok(roots < 1e-3, `frequencies ${roots}`);
      assert.ok(rates < 1e-2, `frequency gradients ${rates}`);
      // The static responses of the same design point stay those of the full path.
      assert.ok(designDifference({ 10: reference.values[10] }, found.values) < SAME_RESULT, "displacement");
      assert.ok(designDifference({ 10: reference.gradients[10] }, found.gradients) < 1e-7, "displacement gradient");
    } finally {
      full.delete();
      condensed.delete();
    }
  });
});

test("the prestressed modes and the buckling under a constant preload of a design on the condensed path", () => {
  // The in-plane load of subcase 2 stays; that of subcase 3 grows.
  const n = PLATE_DIVISIONS, far = Array.from({ length: n + 1 }, (_, j) => 1000 + n * (n + 1) + j + 1);
  const text = designedPlatePair().replaceAll(";;10.;1.;0.5;0.", ";;0.1;1.;0.5;0.")
    .replace("[model]", ["SubcaseStart;3", "SinglePointConstrSelection;3",
    "StaticLoadSelection;5", "SubcaseStart;7", "SinglePointConstrSelection;3", "EigenMethodSelection;9",
    "StaticSubcaseSelection;2", "SubcaseStart;8", "SinglePointConstrSelection;3", "EigenMethodSelection;9",
    "StaticSubcaseSelection;3", "StaticSubcaseSelection;2;Preload", "[model]"].join("\n")) +
    ["LanczosEigenMethod;9;;;2", ...far.map((node) => `PointForceLoad;5;${node};;0.1;-1.;0.2;0.`), ""].join("\n");
  const parts = { responses: [{ id: 20, type: "Eigenvalue", attributeA: 1, subcases: [7] },
    { id: 21, type: "BucklingFactor", attributeA: 1, subcases: [8] }] };
  const analyses = { statics: [1], modes: [7], buckling: [8] };
  withDesignedPlates(text, (deck) => {
    const full = solver.optimizationFromReader(oor, deck, parts, { analyses });
    const condensed = solver.optimizationFromReader(oor, deck, parts, { analyses, condensation: "recommended" });
    try {
      assert.deepEqual(condensed.info.condensation.condensedUnits, [1]);
      const reference = designValues(full, DESIGN_POINT), found = designValues(condensed, DESIGN_POINT);
      for (const id of [20, 21]) {
        const value = designDifference({ [id]: reference.values[id] }, found.values);
        const rate = designDifference({ [id]: reference.gradients[id] }, found.gradients);
        assert.ok(value < 2e-3, `value of ${id}: ${value}`);
        assert.ok(rate < 2e-2, `gradient of ${id}: ${rate}`);
      }
    } finally { full.delete(); condensed.delete(); }
  });
});

// The plate in one piece with a design: the thickness of the four elements of its clamped corner (their own property)
// and the transverse position of a grid point of its far side are the variables, the transverse displacement of its
// loaded corner the response.
const CORNER_ELEMENTS = [1, 2, ONE_PLATE_DIVISIONS + 1, ONE_PLATE_DIVISIONS + 2];
function designedOnePlate() {
  const n = ONE_PLATE_DIVISIONS;
  const lines = onePlate().trimEnd().split("\n").map((line) => {
    const fields = line.split(";");
    const isOfCorner = fields[0] === "ShellQuad4" && CORNER_ELEMENTS.includes(Number(fields[1]));
    return isOfCorner ? ["ShellQuad4", fields[1], "2", ...fields.slice(3)].join(";") : line;
  });
  const moved = (n - 2) * (n + 1) + n - 1;
  return [...lines, "ShellProp;2;1;0.01;1;;1", "DesignVar;1;THICK;0.01;0.002;0.1",
    "DesignPropRelationLinear;1;ShellProp;2;thickness;;;;1;1.", "DesignVar;2;MOVE;0.;-0.05;0.05",
    `DesignNodeMove;2;${moved};0;1.;0.;0.;1.`, `DesignRespStructural;10;TIP;Displacement;;;3;;${n * (n + 1) + 1}`, ""].join("\n");
}

test("a design on the automatic units of a plate in one piece gives the gradients of the full path", () => {
  const settings = { analyses: DESIGN_ANALYSES };
  const units = { condensation: { units: "automatic", maxUnitBytes: FEW_UNITS_BYTES } };
  withDesignedPlates(designedOnePlate(), (deck) => {
    const cache = solver.condensationCache();
    const full = solver.optimizationFromReader(oor, deck, {}, settings);
    const condensed = solver.optimizationFromReader(oor, deck, {},
      { ...settings, condensation: { units: "recommended", cache } }, units);
    const model = solver.modelFromReader(oor, deck, units);
    try {
      // The units a variable drives stay full: those that hold an element of the designed property, and those that
      // hold the moved grid point.
      const table = model.condensationUnitTable();
      const driven = new Set(CORNER_ELEMENTS.map((element) => table.elementUnits[table.elementIds.indexOf(element)]));
      const summary = condensed.info.condensation;
      assert.ok(summary.condensedUnits.length > 0, JSON.stringify(summary));
      assert.equal(summary.condensedUnits.length + summary.fullUnits.length, table.unitIds.length);
      for (const unit of driven) assert.ok(summary.fullUnits.includes(unit), `unit ${unit} is driven`);
      // Three design points: the thickness changes, then the grid point moves. The condensed units, which no variable
      // drives, are condensed at the first point and read from the cache at the two others.
      for (const [k, x] of [[0.013, 0.01], [0.02, 0.01], [0.02, 0.03]].entries()) {
        const reference = designValues(full, x);
        const found = designValues(condensed, x);
        assert.ok(Math.abs(reference.gradients[10][0]) > 0 && Math.abs(reference.gradients[10][1]) > 0);
        assert.ok(designDifference(reference.values, found.values) < SAME_RESULT, `responses at point ${k}`);
        assert.ok(designDifference(reference.gradients, found.gradients) < 1e-6, `gradients at point ${k}`);
        const statistics = cache.statistics();
        assert.equal(statistics.misses, summary.condensedUnits.length, JSON.stringify(statistics));
        assert.equal(statistics.memoryHits, k * summary.condensedUnits.length, JSON.stringify(statistics));
      }
    } finally {
      full.delete();
      condensed.delete();
      model.delete();
      cache.delete();
    }
  });
});

test("a design refuses a condensation of a model read without its components", () => {
  withDesignedPlates(designedPlatePair(), (deck) => {
    const model = solver.modelFromReader(oor, deck);
    try {
      assert.throws(() => solver.createOptimization(model, { tables: oor.optimizationTables(deck) },
        { analyses: DESIGN_ANALYSES, condensation: "all" }), /component tables/);
      assert.throws(() => solver.createOptimization(model, { tables: oor.optimizationTables(deck) },
        { analyses: DESIGN_ANALYSES, condensation: { units: "all", cached: true } }), /cached/);
    } finally {
      model.delete();
    }
  });
});

// A trim design on the condensed path: the wing of two plates with the thickness of the tip plate (its own property)
// as the variable, and the transverse displacement of a tip corner as the response.
function designedWing() {
  const lines = twoPlateWing().trimEnd().split("\n").map((line) => {
    const fields = line.split(";");
    const isOfTipPlate = fields[0] === "ShellQuad4" && Number(fields[1]) > 4;
    return isOfTipPlate ? ["ShellQuad4", fields[1], "2", ...fields.slice(3)].join(";") : line;
  });
  return [...lines, "ShellProp;2;1;0.1;1;;1", "DesignVar;1;THICK;0.1;0.02;1.",
    "DesignPropRelationLinear;1;ShellProp;2;thickness;;;;1;1.", "DesignRespStructural;10;TIP;Displacement;;;3;;109", ""].join("\n");
}

test("a trim design on the condensed path gives the responses and the gradients of the full path", () => {
  const analyses = { aeroelastic: [1] };
  withDesignedPlates(designedWing(), (deck) => {
    const full = solver.optimizationFromReader(oor, deck, {}, { analyses });
    const condensed = solver.optimizationFromReader(oor, deck, {}, { analyses, condensation: [1] });
    try {
      // The root plate is listed: every grid point of the wing is a point of the spline, kept on the boundary of its
      // unit, so the recommended plan would condense nothing. The tip plate, which the variable drives, stays full.
      assert.deepEqual(condensed.info.condensation.condensedUnits, [1]);
      const reference = designValues(full, DESIGN_POINT);
      const found = designValues(condensed, DESIGN_POINT);
      assert.ok(Math.abs(reference.values[10][0]) > 0 && Math.abs(reference.gradients[10][0]) > 0);
      assert.ok(designDifference(reference.values, found.values) < 1e-7, "responses");
      assert.ok(designDifference(reference.gradients, found.gradients) < 1e-6, "gradients");
    } finally {
      full.delete();
      condensed.delete();
    }
  });
});

// ---------------------------------------------------------------------------------------------------------------------
// Units of solids in ClassicFormulation: nothing acts on the rotations of their grid points, which are no equations
// of the units (their condensed stiffness has three rows a boundary grid point, not six), on every way a unit is
// built: with its mass, without it (a unit built again for its recovery), without its equations (a unit taken from
// the cache).

// Two blocks of n × n × n SolidHexa, the second 0.5 beyond the first along x, joined by springs between the grid
// points of their facing faces (which are then on the boundaries of the two components), the first held on its far
// face, the second loaded on its far face. For normal modes, a point mass with its inertia sits on a grid point of
// the facing face of the first block: its rotations have a mass and no stiffness.
function classicSolidBlocks(n, analysis = "statics") {
  const id = (block, i, j, k) => block * 10000 + (k * (n + 1) + j) * (n + 1) + i + 1;
  const corners = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
  const bulk = ["SolidProp;1;1", "IsoMat;1;1000.;;0.3;1.", "Parameter;AutoSingularityConstr;Yes"];
  for (const block of [0, 1]) {
    for (let k = 0; k <= n; ++k)
      for (let j = 0; j <= n; ++j)
        for (let i = 0; i <= n; ++i)
          bulk.push(`Node;${id(block, i, j, k)};;${real(1.5 * block + i / n)};${real(j / n)};${real(k / n)}`);
    for (let k = 0; k < n; ++k)
      for (let j = 0; j < n; ++j)
        for (let i = 0; i < n; ++i)
          bulk.push(`SolidHexa;${block * 1000 + (k * n + j) * n + i + 1};1;` +
            corners.map(([a, b, c]) => id(block, i + a, j + b, k + c)).join(";"));
  }
  let spring = 5000;
  const held = [];
  for (let j = 0; j <= n; ++j)
    for (let k = 0; k <= n; ++k) {
      held.push(id(0, 0, j, k));
      for (let c = 1; c <= 3; ++c)
        bulk.push(`SpringDofInline;${spring++};100.;${id(0, n, j, k)};${c};${id(1, 0, j, k)};${c}`);
      bulk.push(`PointForceLoad;2;${id(1, n, j, k)};;1.;1.;${real(0.3 + 0.1 * j)};${real(0.2 * (j - k))}`);
    }
  bulk.push(`SinglePointConstrList;1;123;${held.join(";")}`);
  if (analysis === "modes")
    bulk.push(`PointMassInertia;9000;${id(0, n, 1, 1)};;0.5;;;;0.01;0.;0.01;0.;0.;0.01`, "LanczosEigenMethod;3;;;3");
  const cases = analysis === "modes"
    ? ["DisplacementOutput;All", "SubcaseStart;1", "SinglePointConstrSelection;1", "EigenMethodSelection;3"]
    : ["DisplacementOutput;All", "SinglePointConstrForceOutput;All", "StressOutput;All", "SubcaseStart;1",
      "SinglePointConstrSelection;1", "StaticLoadSelection;2"];
  return ["[executive]", `SolutionSequence;${analysis === "modes" ? 103 : 101}`, "[case]", ...cases, "[model]",
    ...bulk, ""].join("\n");
}

const SOLID_BLOCK_DIVISIONS = 3;
// The boundary of a block: the grid points of its face joined to the other block by springs.
const SOLID_BLOCK_BOUNDARY_POINTS = (SOLID_BLOCK_DIVISIONS + 1) ** 2;

test("condensed statics of two blocks of solids is the full path's, with their equations released too", () => {
  withComponents(classicSolidBlocks(SOLID_BLOCK_DIVISIONS), (model) => {
    const full = solver.run(model, "statics");
    const condensed = solver.run(model, "statics", { condensation: "all" });
    assert.deepEqual(condensed.condensation.condensedUnits, [1, 2]);
    // A boundary grid point of solids brings its three translations to the condensed stiffness of its unit: no
    // element acts on its rotations.
    assert.deepEqual(condensed.condensation.boundaryDofs,
      [3 * SOLID_BLOCK_BOUNDARY_POINTS, 3 * SOLID_BLOCK_BOUNDARY_POINTS]);
    assertSameResults(full, condensed);
    // The units built again for their recovery, without their mass.
    const low = solver.run(model, "statics", { condensation: { units: "all", memoryMode: "low_memory" } });
    assertSameResults(full, low);
    // The run passes in its memory plan, which counts three equations a boundary grid point.
    const estimate = solver.estimate(model, "statics", { condensation: "all" });
    const within = solver.run(model, "statics", { condensation: "all", memoryBytes: estimate.condensed.memoryBytes });
    assertSameResults(full, within);
  });
});

test("condensed statics of two blocks of solids takes its units from the cache", () => {
  withComponents(classicSolidBlocks(SOLID_BLOCK_DIVISIONS), (model) => {
    const cache = solver.condensationCache();
    try {
      // The second run takes K* of both units from the cache (their rows are those of the units built again).
      const settings = { condensation: { units: "all", cache } };
      const first = solver.run(model, "statics", settings);
      assert.equal(cache.statistics().misses, 2, "the first run condenses both units");
      const second = solver.run(model, "statics", settings);
      const statistics = cache.statistics();
      assert.equal(statistics.memoryHits, 2, JSON.stringify(statistics));
      assert.equal(statistics.misses, 2, JSON.stringify(statistics));
      assert.ok(!second.diagnostics.some((d) => d.severity === "error" || /cache-key/.test(d.code)),
        JSON.stringify(second.diagnostics));
      for (const kind of ["displacements", "singlePointConstrForces"]) assertSameBits(first, second, kind);
      assertSameBits(first, second, "stress", "elementTables");
    } finally {
      cache.delete();
    }
  });
});

test("Craig-Bampton modes of two blocks of solids with a point inertia on a boundary are the full path's", () => {
  withComponents(classicSolidBlocks(SOLID_BLOCK_DIVISIONS, "modes"), (model) => {
    const full = solver.run(model, "modes");
    const condensed = solver.run(model, "modes", { condensation: { units: "all", modeCount: CRAIG_BAMPTON_MODES } });
    assert.ok(!condensed.diagnostics.some((d) => d.severity === "error"), JSON.stringify(condensed.diagnostics));
    assert.deepEqual(condensed.condensation.condensedUnits, [1, 2]);
    // The boundary grid point of the first block that carries the point inertia brings its three rotations too: its
    // mass acts on them.
    assert.deepEqual(condensed.condensation.boundaryDofs,
      [3 * SOLID_BLOCK_BOUNDARY_POINTS + 3, 3 * SOLID_BLOCK_BOUNDARY_POINTS]);
    const difference = eigenvalueDifference(full, condensed);
    assert.ok(difference < CRAIG_BAMPTON_DIFFERENCE, `roots ${difference}`);
  });
});
