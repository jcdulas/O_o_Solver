// Cases of the review of the solution sequences (src/solutions): each one states a rule a subcase, a path or a method
// range follows, on a model small enough to be checked by hand (rods of stiffness k = E A / L = 2000, a column under
// its own weight).
import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";
import { displacement, near, real } from "../helpers/static-models.mjs";
import { platePair } from "./condensation.mjs";

// Runs `action(model)` on the model of `text`, read with `options` (those of modelFromReader).
function withModel(text, action, options = {}, name = "review-solutions") {
  oor.writeFile(`/work/${name}.oos`, text);
  const deck = oor.readModel(`/work/${name}.oos`, { strict: true });
  let model;
  try {
    model = solver.modelFromReader(oor, deck, options);
    return action(model);
  } finally {
    model?.delete();
    deck.delete();
  }
}

const deckOf = (solution, control, bulk) =>
  ["[executive]", `SolutionSequence;${solution}`, "[case]", ...control, "[model]", ...bulk, ""].join("\n");

const hasNoError = (run) =>
  assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));

// --- 1. The enforced displacements of the subcases of a constraint set --------------------------------------------

// A chain of two rods 1-2-3 along x, node 1 held, node 3 held by the SPC set too. Load set 2 is a force of 10 on node
// 2: u2 = 10 / (2 k) = 0.0025. Load set 3 moves node 3 by 0.06 (an enforced displacement) and pulls node 2 by 4:
// u2 = (k · 0.06 + 4) / (2 k) = 0.031.
function enforcedChain(loadSets) {
  const control = ["DisplacementOutput;All"];
  loadSets.forEach((set, k) =>
    control.push(`SubcaseStart;${k + 1}`, "SinglePointConstrSelection;1", `StaticLoadSelection;${set}`));
  return deckOf(101, control, ["Node;1;;0.;0.;0.", "Node;2;;1.;0.;0.", "Node;3;;2.;0.;0.", "Rod2;1;1;1;2",
    "Rod2;2;1;2;3", "RodProp;1;1;2.", "IsoMat;1;1000.;;0.3;1.", "SinglePointConstrList;1;123456;1;3",
    "SinglePointConstrList;1;23456;2", "PointForceLoad;2;2;;10.;1.;0.;0.", "PointForceLoad;3;2;;4.;1.;0.;0.",
    "EnforcedMotionConstr;3;3;1;0.06"]);
}

test("the full path gives each subcase of a constraint set its own enforced displacement", () => {
  withModel(enforcedChain([2, 3]), (model) => {
    const run = solver.run(model, "statics");
    hasNoError(run);
    near(displacement(run, 2, 0, 1), 0.0025, "node 2 under the force");
    near(displacement(run, 3, 0, 1), 0, "node 3 held in the subcase without the enforced displacement");
    near(displacement(run, 3, 0, 2), 0.06, "node 3 at its enforced displacement");
    near(displacement(run, 2, 0, 2), 0.031, "node 2 between the support and the moved end");
  });
});

// --- 2. The constraint sets of the residual structure of a superelement run ---------------------------------------

// The residual structure is the chain 1-5-2 (node 1 held), the part the rod 2-3, joined at node 2. Subcase 1: 10 on
// node 5 and the part's 5 on node 3, so u5 = 15 / k, u2 = u5 + 5 / k, u3 = u2 + 5 / k. Subcase 2 selects the same SPC
// set, but its load set moves node 2 by 0.06 (an enforced displacement on a DOF the SPC set does not hold) beside 2 on
// node 5 and the part's 4 on node 3: u5 = (k · 0.06 + 2) / (2 k), u3 = 0.06 + 4 / k. The two subcases hold different
// DOFs: two constraint sets, though they select one SPC set.
function superelementChain() {
  const control = ["DisplacementOutput;All", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2", "SubcaseStart;2", "SinglePointConstrSelection;1", "StaticLoadSelection;3"];
  const common = ["RodProp;1;1;2.", "IsoMat;1;1000.;;0.3;1."];
  return {
    residual: deckOf(101, control, ["Node;1;;0.;0.;0.", "Node;5;;1.;0.;0.", "Node;2;;2.;0.;0.", "Rod2;1;1;1;5",
      "Rod2;2;1;5;2", ...common, "SinglePointConstrList;1;123456;1", "SinglePointConstrList;1;23456;5;2",
      "PointForceLoad;2;5;;10.;1.;0.;0.", "PointForceLoad;3;5;;2.;1.;0.;0.", "EnforcedMotionConstr;3;2;1;0.06"]),
    part: deckOf(101, control, ["Node;2;;2.;0.;0.", "Node;3;;3.;0.;0.", "Rod2;11;1;2;3", ...common,
      "SinglePointConstrList;1;23456;2;3", "PointForceLoad;2;3;;5.;1.;0.;0.", "PointForceLoad;3;3;;4.;1.;0.;0."]),
  };
}

test("the residual structure of a superelement run solves subcases that hold different DOFs apart", () => {
  const decks = superelementChain();
  const read = (text, name) => {
    oor.writeFile(`/work/${name}.oos`, text);
    return oor.readModel(`/work/${name}.oos`);
  };
  const residualDeck = read(decks.residual, "review-superelement-residual");
  const partDeck = read(decks.part, "review-superelement-part");
  let residual;
  let part;
  try {
    residual = solver.modelFromReader(oor, residualDeck);
    part = solver.modelFromReader(oor, partDeck);
    const run = solver.runSuperelements(residual, [{ id: 1, model: part, boundary: [[2, 2]] }], "statics");
    hasNoError(run);
    const of = (id) => run.superelements.find((entry) => entry.id === id);
    const k = 2000;
    near(displacement(of(0), 5, 0, 1), 15 / k, "subcase 1, node 5");
    near(displacement(of(0), 2, 0, 1), 20 / k, "subcase 1, node 2");
    near(displacement(of(1), 3, 0, 1), 25 / k, "subcase 1, node 3 of the part");
    near(displacement(of(0), 2, 0, 2), 0.06, "subcase 2, node 2 at its enforced displacement");
    near(displacement(of(0), 5, 0, 2), (k * 0.06 + 2) / (2 * k), "subcase 2, node 5 follows the moved node");
    near(displacement(of(1), 3, 0, 2), 0.06 + 4 / k, "subcase 2, node 3 of the part");
  } finally {
    part?.delete();
    residual?.delete();
    partDeck.delete();
    residualDeck.delete();
  }
});

// --- 2b. The normals of a curved surface cut between the models of a superelement run ------------------------------

// A warped plate of 6 × 4 cells, clamped at x = 0 and loaded at x = 3, whole (`keeps` every cell) or a part of it. The
// cells of the last row are cut into triangles. `cards`: ShellNormal cards to add; `isLoaded(j)`: whether the grid
// point of row j of the edge x = 3 has its force.
const WARPED = { nx: 6, ny: 4 };
const warpedNode = (i, j) => 1 + i + 10 * j;
function warpedPlate(keeps, cards = [], isLoaded = () => true) {
  const bulk = ["IsoMat;1;70000.;;0.3", "ShellProp;1;1;0.05;1;;1", ...cards];
  const used = new Set();
  let id = 0;
  for (let j = 0; j < WARPED.ny; ++j)
    for (let i = 0; i < WARPED.nx; ++i) {
      id += 2;
      if (!keeps(i, j)) continue;
      const [a, b, c, d] = [[i, j], [i + 1, j], [i + 1, j + 1], [i, j + 1]].map(([p, q]) => warpedNode(p, q));
      for (const node of [a, b, c, d]) used.add(node);
      if (j === WARPED.ny - 1) bulk.push(`ShellTria3;${id};1;${a};${b};${c}`, `ShellTria3;${id + 1};1;${a};${c};${d}`);
      else bulk.push(`ShellQuad4;${id};1;${a};${b};${c};${d}`);
    }
  for (let j = 0; j <= WARPED.ny; ++j)
    for (let i = 0; i <= WARPED.nx; ++i) {
      if (!used.has(warpedNode(i, j))) continue;
      const [x, y] = [0.5 * i, 0.5 * j];
      bulk.push(`Node;${warpedNode(i, j)};;${real(x)};${real(y)};${real(0.3 * Math.sin(0.9 * x) * Math.cos(0.6 * y))}`);
      if (i === 0) bulk.push(`SinglePointConstrList;1;123456;${warpedNode(i, j)}`);
      if (i === WARPED.nx && isLoaded(j)) bulk.push(`PointForceLoad;2;${warpedNode(i, j)};;1.;0.3;0.2;1.`);
    }
  // Every model has the two sets the subcase selects.
  bulk.push("Node;900;;9.;9.;9.", "SinglePointConstrList;1;123456;900", "PointForceLoad;2;900;;1.;0.;0.;1.");
  return deckOf(101, ["DisplacementOutput;All", "ElemForceOutput;All", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2"], bulk);
}

// The largest difference of the displacements of `run` from those of `whole`, relative to the largest of `whole`, over
// the grid points of the plate in each table of each superelement.
function differenceFrom(whole, run) {
  const expected = whole.nodalTables.find((table) => table.kind === "displacements");
  const largest = [0, 3].map((first) => Math.max(...Array.from(expected.values)
    .filter((_, k) => Math.floor((k % 6) / 3) * 3 === first).map(Math.abs)));
  let difference = 0;
  for (const part of run.superelements) {
    const table = part.nodalTables.find((candidate) => candidate.kind === "displacements");
    Array.from(table.ids).forEach((id, row) => {
      if (id >= 900) return;
      for (let c = 0; c < 6; ++c)
        difference = Math.max(difference, Math.abs(table.values[6 * row + c]
          - expected.values[6 * expected.ids.indexOf(id) + c]) / largest[c < 3 ? 0 : 1]);
    });
  }
  return difference;
}

// The residual structure is the half x < 1.5; the other half is one part, or two that meet it and each other at one
// grid point. The grid points between the two parts are points of the residual structure too, and boundary points of
// both.
function runCutPlate(cards = [], isInTwo = false) {
  const middle = 3;
  const halves = isInTwo ? [(j) => j < 2, (j) => j >= 2] : [() => true];
  // Each force in one model: that of the grid point the two parts share is in the first.
  const loaded = isInTwo ? [(j) => j <= 2, (j) => j > 2] : [() => true];
  const boundary = (rows) => rows.map((j) => [warpedNode(middle, j), warpedNode(middle, j)]);
  const between = [4, 5, 6].map((i) => [warpedNode(i, 2), warpedNode(i, 2)]);
  const boundaries = isInTwo ? [[...boundary([0, 1, 2]), ...between], [...boundary([2, 3, 4]), ...between]]
    : [boundary([0, 1, 2, 3, 4])];
  // The points between the parts, given to the residual structure, which has no element there.
  const shared = isInTwo ? between.map(([node]) => {
    const [x, y] = [0.5 * ((node - 1) % 10), 1];
    return `Node;${node};;${real(x)};${real(y)};${real(0.3 * Math.sin(0.9 * x) * Math.cos(0.6 * y))}`;
  }) : [];
  return withModel(warpedPlate((i) => i < middle, [...shared, ...cards]), (residual) => {
    const runWith = (parts) => {
      const p = parts.length;
      if (p === halves.length) return solver.runSuperelements(residual, parts, "statics");
      return withModel(warpedPlate((i, j) => i >= middle && halves[p](j), [], loaded[p]),
        (model) => runWith([...parts, { id: p + 1, model, boundary: boundaries[p] }]), {}, `review-part-${p}`);
    };
    return runWith([]);
  }, {}, "review-cut-plate");
}

test("a curved surface cut into superelements keeps the normals it has uncut", () => {
  const whole = withModel(warpedPlate(() => true), (model) => solver.run(model, "statics"));
  const run = runCutPlate();
  hasNoError(run);
  assert.ok(differenceFrom(whole, run) < 1e-10, `one part: ${differenceFrom(whole, run)}`);
});

test("a normal given in the residual structure alone is that of the parts too", () => {
  const cards = [`ShellNormal;${warpedNode(3, 2)};0;0.1;0.;1.`, `ShellNormal;${warpedNode(3, 1)};0;0.;0.1;1.`];
  const whole = withModel(warpedPlate(() => true, cards), (model) => solver.run(model, "statics"));
  const plain = withModel(warpedPlate(() => true), (model) => solver.run(model, "statics"));
  const run = runCutPlate(cards);
  hasNoError(run);
  assert.ok(differenceFrom(whole, run) < 1e-10, `${differenceFrom(whole, run)}`);
  assert.ok(differenceFrom(plain, run) > 1e-5, "the cards change the result");
});

test("two superelements that meet the residual structure at one grid point share its normal", () => {
  const whole = withModel(warpedPlate(() => true), (model) => solver.run(model, "statics"));
  const run = runCutPlate([], true);
  hasNoError(run);
  assert.ok(differenceFrom(whole, run) < 1e-10, `${differenceFrom(whole, run)}`);
});

// The zone of an external unit: the cells of the free end of the plate, whose matrix (none here: zero) comes from
// elsewhere. The solver says where the shells of the zone alone have other normals, unless cards give them.
test("an external unit cut across a curved surface is warned of its normals", () => {
  const [zone, nodes] = [{ id: 1, name: "tip", elements: [] }, []];
  for (let j = 0; j < WARPED.ny; ++j)
    for (const id of j === WARPED.ny - 1 ? [12 * j + 12, 12 * j + 13] : [12 * j + 12]) zone.elements.push(id);
  for (let j = 0; j <= WARPED.ny; ++j) nodes.push(warpedNode(5, j));
  zone.boundary = nodes.map((grid) => ({ grid, components: "123456" }));
  const labels = nodes.flatMap((node) => [1, 2, 3, 4, 5, 6].map((c) => [node, c]));
  const unit = { zone, labels, stiffness: new Array(labels.length ** 2).fill(0) };
  const warnings = (cards) => withModel(warpedPlate(() => true, cards, () => false), (model) =>
    solver.run(model, "statics", { externalUnits: [unit] }).diagnostics
      .filter((d) => d.code === "external-unit-boundary-normals"));
  const said = warnings([]);
  assert.equal(said.length, 1);
  assert.match(said[0].text, /at 5 grid points/);
  const given = nodes.map((node) => {
    const [x, y] = [0.5 * ((node - 1) % 10), 0.5 * Math.floor(node / 10)];
    return `ShellNormal;${node};0;${real(-0.27 * Math.cos(0.9 * x) * Math.cos(0.6 * y))};` +
      `${real(0.18 * Math.sin(0.9 * x) * Math.sin(0.6 * y))};1.`;
  });
  assert.equal(warnings(given).length, 0);
});

// --- 3 and 4. The preload and the range of a buckling subcase ------------------------------------------------------

// A column clamped at its foot under its own weight along its axis (the model of static-inputs.mjs): load set 2 is
// the weight, load set 3 twice the weight (half the load factor), load set 4 the weight reversed (a tension: the load
// factors change sign).
const COLUMN = ["Node;1;;0.;0.;0.", "Node;2;;3.;0.;0.", "Bar2;1;1;1;2;0.;;1.;0.", "BarProp;1;1;2.;0.1;0.1;0.05",
  "IsoMat;1;1000.;;0.3;1.", "SinglePointConstrList;1;123456;1", "GravityLoad;2;;10.;-1.;0.;0.",
  "GravityLoad;3;;20.;-1.;0.;0.", "GravityLoad;4;;10.;1.;0.;0.", "LanczosEigenMethod;5;;;1"];
const STATIC = (subcase, load) => [`SubcaseStart;${subcase}`, "SinglePointConstrSelection;1",
  `StaticLoadSelection;${load}`];
const BUCKLING = (subcase, ...more) => [`SubcaseStart;${subcase}`, "SinglePointConstrSelection;1",
  "EigenMethodSelection;5", ...more];

// The load factors of buckling subcase `subcase` of the column with the Case Control `control`.
function loadFactors(control, subcase, bulk = COLUMN) {
  return withModel(deckOf(105, control, bulk), (model) => {
    const run = solver.run(model, "buckling");
    hasNoError(run);
    return run.eigenvalues.find((table) => table.subcase === subcase).rows.map((row) => row.eigenvalue);
  });
}

const sameFactor = (actual, expected, what) =>
  assert.ok(Math.abs(actual / expected - 1) < 1e-9, `${what}: ${actual} differs from ${expected}`);

// The load factor under the weight, its preload named (StaticSubcaseSelection).
const weightFactor = () => loadFactors([...STATIC(1, 2), ...BUCKLING(2, "StaticSubcaseSelection;1")], 2)[0];

test("a buckling subcase without StaticSubcaseSelection takes the first static subcase of the deck", () => {
  const named = weightFactor();
  assert.ok(named > 0, `load factor ${named}`);
  // Two static subcases before it: the first one (the weight), not the one just before (twice the weight).
  sameFactor(loadFactors([...STATIC(1, 2), ...STATIC(2, 3), ...BUCKLING(3)], 3)[0], named, "after two static subcases");
  // The static subcases after it: still the first of them.
  sameFactor(loadFactors([...BUCKLING(1), ...STATIC(2, 2), ...STATIC(3, 3)], 1)[0], named, "before the static subcases");
  // A named preload is kept.
  sameFactor(loadFactors([...STATIC(1, 2), ...STATIC(2, 3), ...BUCKLING(3, "StaticSubcaseSelection;2")], 3)[0],
    named / 2, "the named static subcase");
});

test("a load of the global section does not make a buckling subcase its own preload", () => {
  // The global section selects twice the weight, which the buckling subcase inherits; static subcase 1 selects the
  // weight: the preload is subcase 1.
  const control = ["SinglePointConstrSelection;1", "StaticLoadSelection;3", "SubcaseStart;1", "StaticLoadSelection;2",
    "SubcaseStart;2", "EigenMethodSelection;5"];
  sameFactor(loadFactors(control, 2)[0], weightFactor(), "the first static subcase");
});

test("a deck of one subcase with the load and the method is its own preload", () => {
  const control = ["SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2", "EigenMethodSelection;5"];
  sameFactor(loadFactors(control, 1)[0], weightFactor(), "the subcase itself");
});

test("a buckling method range wholly below zero gives the negative load factors", () => {
  const critical = weightFactor();
  // Under the reversed weight the column buckles at the load factor -critical: asked by a range around it.
  const [lower, upper] = [-1.5 * critical, -0.5 * critical];
  const bulk = [...COLUMN, `LanczosEigenMethod;6;${real(lower)};${real(upper)}`];
  const control = [...STATIC(1, 4), "SubcaseStart;2", "SinglePointConstrSelection;1", "EigenMethodSelection;6",
    "StaticSubcaseSelection;1"];
  const factors = loadFactors(control, 2, bulk);
  assert.ok(factors.length >= 1, "a load factor in the range");
  for (const factor of factors) assert.ok(factor > lower && factor < upper, `load factor ${factor} in the range`);
  assert.ok(Math.abs(factors[0] / -critical - 1) < 1e-7, `load factor ${factors[0]}, expected ${-critical}`);
});

// --- 5. A trim subcase and the enforced displacements of its load set ---------------------------------------------

// A wing of two plates of 2 × 2 ShellQuad4 joined by springs, held at its root and trimmed on one lifting panel (the
// wing of condensation.mjs). Subcase 2 selects a load set that pulls the tip and moves a root grid point.
function trimmedWing() {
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
    "AeroTrim;5;0.1;10.;AngleOfAttack;0.05", `PointForceLoad;9;${id(1, n, n)};;1.;0.;0.;1.`,
    `EnforcedMotionConstr;9;${id(0, 0, 0)};3;0.01`, "Parameter;AutoSingularityConstr;Yes");
  return deckOf(144, ["DisplacementOutput;All", "SubcaseStart;1", "SinglePointConstrSelection;1", "TrimSelection;5",
    "SubcaseStart;2", "SinglePointConstrSelection;1", "TrimSelection;5", "StaticLoadSelection;9"], bulk);
}

// The displacement along z of grid point `node` in `subcase` of a run.
function heaveOf(run, subcase, node) {
  const table = run.nodalTables.find((t) => t.kind === "displacements" && t.subcase === subcase);
  return table.values[table.components.length * Array.from(table.ids).indexOf(node) + 2];
}

test("a trim subcase whose load set brings an enforced displacement applies it, in that subcase alone", () => {
  withModel(trimmedWing(), (model) => {
    const run = solver.run(model, "aeroelastic");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    // The root grid point 1 moves along z by the enforced value in subcase 2, and stays where it is held in subcase 1.
    assert.equal(heaveOf(run, 1, 1), 0);
    assert.equal(heaveOf(run, 2, 1), 0.01);
  });
});

test("the load set of a trim subcase acts on the condensed path as on the full path, in that subcase alone", () => {
  withModel(trimmedWing(), (model) => {
    const full = solver.run(model, "aeroelastic");
    const condensed = solver.run(model, "aeroelastic", { condensation: "all" });
    assert.ok(!condensed.diagnostics.some((d) => d.severity === "error"), JSON.stringify(condensed.diagnostics));
    assert.ok(condensed.condensation.condensedUnits.length > 0, JSON.stringify(condensed.condensation));
    assert.equal(heaveOf(condensed, 1, 1), 0);
    assert.equal(heaveOf(condensed, 2, 1), 0.01);
    for (const subcase of [1, 2]) {
      const [a, b] = [full, condensed].map((run) =>
        run.nodalTables.find((t) => t.kind === "displacements" && t.subcase === subcase).values);
      const scale = Math.max(...Array.from(a, Math.abs));
      assert.ok(Array.from(a).every((value, k) => Math.abs(value - b[k]) < 1e-9 * scale), `subcase ${subcase}`);
    }
  }, { condensation: true });
});

// --- 7. The outputs only the full path makes -----------------------------------------------------------------------

// The grid point weight generator (Parameter WeightReferenceNode) and the UserDofSet table (Parameter DofSetPrint)
// come from the mass and the DOF sets of the full path: the condensed path says that they are not made.
const isNoteOf = (parameter) => (d) =>
  d.code === "output-not-produced" && d.severity === "information" && d.message.includes(parameter);

// (The condensed path needs the component tables of the reader: the model option `condensation`.)
for (const [path, settings, modelOptions] of [["condensed", { condensation: "all" }, { condensation: true }]])
  test(`statics on the ${path} path says that the grid point weight and the DOF set table are not produced`, () => {
    const text = platePair("springs") + "Parameter;WeightReferenceNode;0\nParameter;DofSetPrint;0\n";
    withModel(text, (model) => {
      const full = solver.run(model, "statics");
      hasNoError(full);
      for (const parameter of ["WeightReferenceNode", "DofSetPrint"])
        assert.equal(full.diagnostics.filter(isNoteOf(parameter)).length, 0, `${parameter} on the full path`);
      const run = solver.run(model, "statics", settings);
      hasNoError(run);
      assert.equal(run.diagnostics.filter(isNoteOf("WeightReferenceNode")).length, 1, "the weight, once per run");
      assert.ok(run.diagnostics.filter(isNoteOf("DofSetPrint")).length >= 1, "the DOF set table");
    }, modelOptions);
  });

// --- The element stiffness matrices of normal modes ------------------------------------------------------------------

// A plate of nx × ny cells, each of them `layers` ShellQuad4 on the same grid points, with two constraint sets: set 1
// clamps the edge x = 0, set 4 both ends. The stacked shells make the element matrices outweigh every other array of
// the run.
function stackedPlate({ nx = 16, ny = 4, layers = 16 } = {}) {
  const id = (i, j) => j * (nx + 1) + i + 1;
  const bulk = [];
  for (let j = 0; j <= ny; ++j)
    for (let i = 0; i <= nx; ++i) bulk.push(`Node;${id(i, j)};;${real(i * 0.1)};${real(j * 0.1)};0.`);
  let element = 0;
  for (let layer = 0; layer < layers; ++layer)
    for (let j = 0; j < ny; ++j)
      for (let i = 0; i < nx; ++i)
        bulk.push(`ShellQuad4;${++element};1;${id(i, j)};${id(i + 1, j)};${id(i + 1, j + 1)};${id(i, j + 1)}`);
  bulk.push("ShellProp;1;1;0.02;1;;1", "IsoMat;1;7.E10;;0.3;2700.", "LanczosEigenMethod;3;;;3");
  for (let j = 0; j <= ny; ++j)
    bulk.push(`SinglePointConstrList;1;123456;${id(0, j)}`, `SinglePointConstrList;4;123456;${id(0, j)};${id(nx, j)}`);
  return deckOf(103, ["DisplacementOutput;All", "StressOutput;All",
    "SubcaseStart;1", "SinglePointConstrSelection;1", "EigenMethodSelection;3",
    "SubcaseStart;2", "SinglePointConstrSelection;4", "EigenMethodSelection;3"], bulk);
}

// Normal modes keep the element stiffness matrices that their connectivity pass computes for the first assembly of
// Kgg, within a quarter of the memory of the run; beyond it, and for the constraint sets after the first, the
// assembly computes them again. With all the memory the matrices of the stacked plate are kept (the peak of the
// budget counts them while they are held); with 8 MB they are not. The results are the same to the bit.
test("normal modes are the same to the bit whether their element stiffness matrices are kept or computed again", () => {
  const text = stackedPlate();
  const runWith = (settings) => withModel(text, (model) => {
    const run = solver.run(model, "modes", settings);
    hasNoError(run);
    return run;
  }, {}, "review-kept-stiffness");
  const kept = runWith({});
  const computedAgain = runWith({ memoryBytes: 8 * 2 ** 20 });
  assert.equal(kept.eigenvalues.length, 2, "one eigenvalue table per constraint set");
  assert.ok(kept.eigenvalues[1].rows[0].eigenvalue > kept.eigenvalues[0].rows[0].eigenvalue, "two constraint sets");
  assert.deepEqual(computedAgain.eigenvalues, kept.eigenvalues);
  assert.deepEqual(computedAgain.nodalTables, kept.nodalTables);
  assert.deepEqual(computedAgain.elementTables, kept.elementTables);
  assert.ok(kept.report.peakBudgetBytes > 1.5 * computedAgain.report.peakBudgetBytes,
    `peaks of ${kept.report.peakBudgetBytes} and ${computedAgain.report.peakBudgetBytes} bytes`);
});

// --- 8. Energies under a thermal load, the volume of a bushing, the mass of a bar, the axes of the weight, modes -----

// |actual − expected| within `relative` of |expected|, or within `relative` itself of a zero.
const within = (actual, expected, relative, what) =>
  assert.ok(Number.isFinite(actual) &&
    Math.abs(actual - expected) <= relative * (expected === 0 ? 1 : Math.abs(expected)),
  `${what}: ${actual}, expected ${expected}`);

// Two rods of 100 (area 10, E 70000, α 1e-5) heated by 100 from 0: rod 1 is free to expand, rod 2 held at both ends.
// Under a thermal load the energy of an element is its share of the potential energy, ½uᵀKu − uᵀf_T: −½ E (αΔT)² V =
// −35 for the free rod (it moves by 0.1 without stress), 0 for the held one (under −70 without moving).
test("a heated rod free to expand holds a negative strain energy, one held at both ends none", () => {
  const text = deckOf(101, ["ElemStrainEnergyOutput;All", "TemperatureSelection;20;TemperatureLoadPart",
    "SubcaseStart;1", "SinglePointConstrSelection;1"],
  ["IsoMat;1;70000.;;0.3;;1.E-5", "Node;1;;0.;0.;0.", "Node;2;;100.;0.;0.", "Node;11;;0.;10.;0.",
    "Node;12;;100.;10.;0.", "Rod2;1;1;1;2", "Rod2;2;1;11;12", "RodProp;1;1;10.",
    "SinglePointConstrList;1;123456;1;11;12", "SinglePointConstrList;1;23456;2", "DefaultTemperatureLoad;20;100."]);
  withModel(text, (model) => {
    const run = solver.run(model, "statics");
    hasNoError(run);
    const energies = run.elementTables.find((t) => t.kind === "strainEnergy");
    within(energies.values[0], -35, 1e-9, "the free rod");
    within(energies.values[3], 0, 1e-9, "the held rod");
  }, {}, "review-thermal-energy");
});

// Two bushings of one axis of length 10, stiffness 1000, pulled by 100: energy 5 each. The stress coefficient SA = 0.5
// of the first gives it an area of 1/SA = 2, a volume of 20 and an energy density of 0.25; the second has none.
test("the volume of a bushing of one axis is its length over its stress coefficient", () => {
  const text = deckOf(101, ["ElemStrainEnergyOutput;All", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2"],
  ["Node;1;;0.;0.;0.", "Node;2;;10.;0.;0.", "Node;3;;0.;10.;0.", "Node;4;;10.;10.;0.", "Bushing1D;1;1;1;2",
    "Bushing1D;2;2;3;4", "Bushing1DProp;1;1000.;;;0.5;4.", "Bushing1DProp;2;1000.;;;;4.",
    "SinglePointConstrList;1;123456;1;3", "SinglePointConstrList;1;23456;2;4", "PointForceLoad;2;2;;100.;1.;0.;0.",
    "PointForceLoad;2;4;;100.;1.;0.;0."]);
  withModel(text, (model) => {
    const run = solver.run(model, "statics");
    hasNoError(run);
    const energies = run.elementTables.find((t) => t.kind === "strainEnergy");
    within(energies.values[0], 5, 1e-9, "the energy of the first");
    within(energies.values[2], 0.25, 1e-9, "its density");
    assert.ok(Number.isNaN(energies.values[5]), "no density without a stress coefficient");
  }, {}, "review-bushing-volume");
});

// A bar of 10 along x from the origin (area 10, I1 = I2 = 100, J = 200, density 2.7e-9): mass 2.7e-7. Its lumped mass
// is two point masses of 1.35e-7 at its ends, without rotary inertia: about the origin, a rotation about y or z sees
// 1.35e-7 · 10² = 1.35e-5 and a rotation about x nothing. Its coupled mass has the rotary inertia of the section
// beside the exact second moment: m L² / 3 + ρ I L = 9e-6 + 2.7e-6. A beam of the same section has in its lumped mass
// the polar inertia of the section alone, ρ (I1 + I2) L = 5.4e-6 about x, and no rotary inertia of bending.
test("the lumped mass of a bar or a beam has no rotary inertia of bending, its coupled mass has it", () => {
  const MO = (row, column) => row * 6 + column;
  const weightOf = (coupled, card = "Bar2") => {
    const property = card === "Bar2" ? "BarProp;1;1;10.;100.;100.;200." : "BeamProp;1;1;10.;100.;100.;;200.";
    const text = deckOf(101, ["SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2"],
      ["Parameter;WeightReferenceNode;0", ...(coupled ? ["Parameter;CoupledMass;1"] : []),
        "IsoMat;1;70000.;;0.3;2.7E-9", "Node;1;;0.;0.;0.", "Node;2;;10.;0.;0.", `${card};1;1;1;2;0.;;0.;1.`,
        property, "SinglePointConstrList;1;123456;1", "PointForceLoad;2;2;;1.;1.;0.;0."]);
    return withModel(text, (model) => {
      const run = solver.run(model, "statics");
      hasNoError(run);
      return run.gridPointWeight.rigidBodyMass;
    }, {}, "review-bar-mass");
  };
  const lumped = weightOf(false);
  within(lumped[MO(4, 4)], 1.35e-5, 1e-9, "lumped, about y");
  within(lumped[MO(5, 5)], 1.35e-5, 1e-9, "lumped, about z");
  assert.equal(lumped[MO(3, 3)], 0, "lumped, about x");
  const coupled = weightOf(true);
  within(coupled[MO(4, 4)], 9e-6 + 2.7e-6, 1e-9, "coupled, about y");
  const beam = weightOf(false, "Beam2");
  within(beam[MO(3, 3)], 5.4e-6, 1e-9, "lumped beam, about its axis");
  within(beam[MO(4, 4)], 1.35e-5, 1e-9, "lumped beam, about y");
  within(beam[MO(5, 5)], 1.35e-5, 1e-9, "lumped beam, about z");
});

// A point mass at the origin with the inertia tensor [[4, −1, 0.01], [−1, 3, −0.02], [0.01, −0.02, 6]] (I21 = 1,
// I31 = −0.01, I32 = 0.02 on the card). One sweep of rotations of positive tangent: the pair (1,2) turns by 31.7°,
// (1,3) by 0.8°, then (2,3), whose θ is negative, by more than 45°: the axes 2 and 3 change places, and the axis of
// the largest moment is the second. The values are those of the sweep, computed apart.
test("the principal axes of the grid point weight are those of one sweep of rotations of positive tangent", () => {
  const text = deckOf(101, ["SubcaseStart;1", "SinglePointConstrSelection;1", "StaticLoadSelection;2"],
    ["Parameter;WeightReferenceNode;0", "IsoMat;1;70000.;;0.3", "Node;1;;0.;0.;0.", "Node;2;;10.;0.;0.",
      "Rod2;1;1;1;2", "RodProp;1;1;10.", "PointMassInertia;2;1;;1.;;;;4.;1.;3.;-0.01;0.02;6.",
      "SinglePointConstrList;1;123456;2", "SinglePointConstrList;1;23456;1", "PointForceLoad;2;1;;1.;1.;0.;0."]);
  withModel(text, (model) => {
    const run = solver.run(model, "statics");
    hasNoError(run);
    const weight = run.gridPointWeight;
    [4.617772234928983, 6.000299940024387, 2.381927825046627].forEach((moment, k) =>
      within(weight.principalInertia[k], moment, 1e-12, `I(Q) ${k + 1}`));
    const Q = [0.850570275502896, -0.009996925131509, 0.525766362483225,
      -0.525681340081152, 0.00999740126114, 0.850622819267452,
      -0.013759909934724, -0.999900051733141, 0.003248295345178];
    Q.forEach((term, i) => assert.ok(Math.abs(weight.principalAxes[i] - term) <= 1e-12,
      `Q term ${i}: ${weight.principalAxes[i]}, expected ${term}`));
    // I(S) keeps the products with the opposite sign of the tensor
    within(weight.inertia[1], 1, 1e-12, "I(S)(1,2)");
  }, {}, "review-principal-axes");
});

// Two masses of 2.5 on a chain of two springs of 1000 along x, two modes, and two subcases on the same supports: they
// share the modes of their one solve in turn, subcase 1 the first and subcase 2 the second; the eigenvalue table is
// subcase 1's alone. Each mode has its grid point forces, whose total at a grid point is its mass times its
// acceleration, −λ m φ.
test("the subcases of one solve of normal modes share its modes in turn, each with its grid point forces", () => {
  const text = deckOf(103, ["DisplacementOutput;All", "NodeForceOutput;All", "EigenMethodSelection;10",
    "SubcaseStart;1", "SubcaseStart;2"],
  ["LanczosEigenMethod;10;;;2", "Node;1;;0.;0.;0.;;23456", "Node;2;;1.;0.;0.;;23456",
    "SpringDofInline;1;1000.;1;1", "SpringDofInline;2;1000.;1;1;2;1", "PointMassInertia;3;1;;2.5",
    "PointMassInertia;4;2;;2.5"]);
  withModel(text, (model) => {
    const run = solver.run(model, "modes");
    hasNoError(run);
    assert.equal(run.eigenvalues.length, 1);
    assert.equal(run.eigenvalues[0].subcase, 1);
    assert.equal(run.eigenvalues[0].rows.length, 2);
    const shapes = run.nodalTables.filter((t) => t.kind === "eigenvectors");
    assert.deepEqual(shapes.map((t) => [t.subcase, t.step]), [[1, 1], [2, 2]]);
    assert.equal(run.gridPointForces.length, 2);
    run.gridPointForces.forEach((forces, mode) => {
      const shape = shapes[mode];
      assert.equal(forces.analysis, "modes");
      assert.equal(forces.step, mode + 1);
      assert.equal(forces.eigenvalue, shape.eigenvalue);
      const total = forces.names.indexOf("total");
      const row = Array.from(forces.nodeIds).findLastIndex((node, r) => node === 2 && forces.nameIndices[r] === total);
      const phi = shape.values[shape.ids.indexOf(2) * 6];
      within(forces.values[row * 6], -shape.eigenvalue * 2.5 * phi, 1e-6,
        `the total of grid point 2, mode ${mode + 1}`);
    });
  }, {}, "review-shared-modes");
});

// Three masses on a chain of three springs, three modes, two subcases on the same supports: ModeRepetition = 2 gives
// subcase 1 the first two modes, and subcase 2, the last, the third.
test("a subcase of normal modes with ModeRepetition takes that many modes of its solve", () => {
  const text = deckOf(103, ["DisplacementOutput;All", "EigenMethodSelection;10", "SubcaseStart;1",
    "ModeRepetition;2", "SubcaseStart;2"],
  ["LanczosEigenMethod;10;;;3", "Node;1;;0.;0.;0.;;23456", "Node;2;;1.;0.;0.;;23456", "Node;3;;2.;0.;0.;;23456",
    "SpringDofInline;1;1000.;1;1", "SpringDofInline;2;1000.;1;1;2;1", "SpringDofInline;5;1000.;2;1;3;1",
    "PointMassInertia;3;1;;2.5", "PointMassInertia;4;2;;2.5", "PointMassInertia;6;3;;2.5"]);
  withModel(text, (model) => {
    const run = solver.run(model, "modes");
    hasNoError(run);
    assert.equal(run.eigenvalues.length, 1);
    assert.equal(run.eigenvalues[0].rows.length, 3);
    const shapes = run.nodalTables.filter((t) => t.kind === "eigenvectors");
    assert.deepEqual(shapes.map((t) => [t.subcase, t.step]), [[1, 1], [1, 2], [2, 3]]);
  }, {}, "review-mode-repetition");
});
