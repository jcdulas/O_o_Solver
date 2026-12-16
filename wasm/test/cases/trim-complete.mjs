// What a static aeroelastic trim takes beside its variables and the applied loads: a control surface of two
// components, thermal loads and enforced displacements. Each case is a model whose answer another model gives: the
// same trim written another way.
import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";

const CHORD = 1;
const SPAN = 2;
const CHORD_CELLS = 2;
const SPAN_CELLS = 4;
const BOXES_A_STRIP = 4;
const SAME = 1e-9; // two writings of one model: the same numbers but for the order of a few sums

const nodeOf = (i, j) => 1 + i + (CHORD_CELLS + 1) * j;
const TIP_NODE = nodeOf(CHORD_CELLS, SPAN_CELLS); // the trailing edge at the tip
// The box of strip s (from the root) and chordwise position c (from the leading edge) of panel 100.
const boxOf = (strip, c) => 100 + BOXES_A_STRIP * strip + c;
const TRAILING = [0, 1, 2, 3].map((strip) => boxOf(strip, BOXES_A_STRIP - 1));

// Runs the trim of `text` and gives body(run, model); `modelOptions` read the model (by default its components as
// units when `options` ask for a condensation).
function withRun(text, body, options, modelOptions = options?.condensation ? { condensation: true } : undefined) {
  const name = `/work/trim-complete-${withRun.count = (withRun.count ?? 0) + 1}.oos`;
  oor.writeFile(name, text);
  const deck = oor.readModel(name);
  let model;
  try {
    model = solver.modelFromReader(oor, deck, modelOptions);
    const run = solver.run(model, "aeroelastic", options);
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    return body(run, model);
  } finally { model?.delete(); deck.delete(); }
}

// The variable fields of an AeroTrim card: the angle of attack then the pairs of `trim`, the field after the second
// pair (the equivalent aspect ratio) left blank.
function trimFields(trim) {
  const pairs = ["AngleOfAttack", 0.03, ...trim];
  return [...pairs.slice(0, 4), ...(pairs.length > 4 ? ["", ...pairs.slice(4)] : [])].join(";");
}

// A plate of the planform clamped at its root, every grid point a point of the spline, under an angle of attack and
// the settings of `trim` (label and value pairs); `caseLines` its subcase, `extra` the cards a case adds.
function plateWing({ caseLines = [], extra = [], trim = [] } = {}) {
  const bulk = [];
  const nodes = [];
  for (let j = 0; j <= SPAN_CELLS; ++j)
    for (let i = 0; i <= CHORD_CELLS; ++i) {
      nodes.push(nodeOf(i, j));
      bulk.push(`Node;${nodeOf(i, j)};;${i * CHORD / CHORD_CELLS};${j * SPAN / SPAN_CELLS};0.`);
    }
  for (let j = 0; j < SPAN_CELLS; ++j)
    for (let i = 0; i < CHORD_CELLS; ++i)
      bulk.push(`ShellQuad4;${1 + i + CHORD_CELLS * j};1;${nodeOf(i, j)};${nodeOf(i + 1, j)};${nodeOf(i + 1, j + 1)};` +
        `${nodeOf(i, j + 1)}`);
  bulk.push("ShellProp;1;1;0.02;1;;1", "IsoMat;1;1.e6;;0.3;1.",
    `SinglePointConstrList;1;123456;${Array.from({ length: CHORD_CELLS + 1 }, (_, i) => nodeOf(i, 0)).join(";")}`,
    "Parameter;AutoSingularityConstr;Yes", `AeroStaticParams;;;${CHORD}.;${SPAN}.;${CHORD * SPAN}.`,
    "AeroLiftingPanelProp1;10", `AeroLiftingPanel1;100;10;;4;${BOXES_A_STRIP};;;1;0.;0.;0.;${CHORD}.;0.;${SPAN}.;0.;` +
      `${CHORD}.`, `IdListSet1;50;${nodes.join(";")}`, "AeroSurfaceSpline1;60;100;100;115;50",
    "AeroRigidTrimVariable;70;AngleOfAttack", `AeroTrim;5;0.3;10.;${trimFields(trim)}`, ...extra);
  return ["[executive]", "SolutionSequence;144", "[case]", "DisplacementOutput;All",
    "SinglePointConstrForceOutput;All", "SubcaseStart;1", "SinglePointConstrSelection;1", "TrimSelection;5",
    ...caseLines, "[model]", ...bulk, ""].join("\n");
}

function largestDifference(a, b) {
  assert.equal(a.length, b.length);
  let difference = 0;
  let scale = 0;
  for (let k = 0; k < a.length; ++k) {
    difference = Math.max(difference, Math.abs(a[k] - b[k]));
    scale = Math.max(scale, Math.abs(b[k]));
  }
  assert.ok(scale > 0, "the reference is not zero");
  return difference / scale;
}

// The values of a nodal table of a run at the grid points of `nodes`, six a point.
function nodalValues(run, kind, nodes) {
  const table = run.nodalTables.find((candidate) => candidate.kind === kind);
  assert.ok(table, `the run gives ${kind}`);
  const ids = Array.from(table.ids);
  const width = table.components.length;
  return nodes.flatMap((node) => {
    const row = ids.indexOf(node);
    assert.ok(row >= 0, `${kind} of grid point ${node}`);
    return Array.from(table.values.subarray(width * row, width * (row + 1)));
  });
}

const WING_NODES = Array.from({ length: (CHORD_CELLS + 1) * (SPAN_CELLS + 1) }, (_, k) => k + 1);

// --- 1. A control surface of two components ------------------------------------------------------------------------

// The hinge line at three quarters of the chord, along the span: the y axis of system 7; that of system 8 is turned
// the other way, so that a positive rotation about it is a negative one about the first.
const HINGES = ["RectFrame2;7;;0.75;0.;0.;0.75;0.;1.;1.75;0.;0.", "RectFrame2;8;;0.75;0.;0.;0.75;0.;1.;-0.25;0.;0."];
const INBOARD = `AeroBoxList;24;${TRAILING[0]};${TRAILING[1]}`;
const OUTBOARD = `AeroBoxList;25;${TRAILING[2]};${TRAILING[3]}`;
const DEFLECTION = 0.1;

test("a control surface of two components on one hinge line is the surface of all their boxes", () => {
  const two = withRun(plateWing({ trim: ["Flap", DEFLECTION],
    extra: [...HINGES, INBOARD, OUTBOARD, "AeroControlSurface;80;Flap;7;24;7;25"] }), (run) => run);
  const one = withRun(plateWing({ trim: ["Flap", DEFLECTION],
    extra: [...HINGES, `AeroBoxList;26;${TRAILING.join(";")}`, "AeroControlSurface;80;Flap;7;26"] }), (run) => run);
  const [a] = two.aeroelastic.subcases;
  const [b] = one.aeroelastic.subcases;
  assert.ok(largestDifference(a.pressures, b.pressures) < SAME);
  assert.ok(Math.abs(b.hingeMoments[0]) > 0);
  assert.ok(Math.abs(a.hingeMoments[0] - b.hingeMoments[0]) < SAME * Math.abs(b.hingeMoments[0]));
  // Each component has its hinge moment point of its boxes, both named after the surface, told apart by their
  // component.
  const points = two.aeroelastic.monitorPoints.filter((point) => point.pointClass === "hingeMoment")
    .map((point) => [point.name, point.component, point.surfaceComponent, point.isAerodynamic]);
  assert.deepEqual(points, [["Flap", "24", 1, true], ["Flap", "25", 2, true]]);
});

test("a second component whose hinge system is turned over deflects the other way, as two surfaces would", () => {
  const combined = withRun(plateWing({ trim: ["Aileron", DEFLECTION],
    extra: [...HINGES, INBOARD, OUTBOARD, "AeroControlSurface;80;Aileron;7;24;8;25"] }),
  (run) => run.aeroelastic.subcases[0]);
  const separate = withRun(plateWing({ trim: ["In", DEFLECTION, "Out", -DEFLECTION],
    extra: [...HINGES, INBOARD, OUTBOARD, "AeroControlSurface;80;In;7;24", "AeroControlSurface;81;Out;7;25"] }),
  (run) => run.aeroelastic.subcases[0]);
  assert.ok(largestDifference(combined.pressures, separate.pressures) < SAME);
  // The hinge moment of the surface: each component about its own hinge line, the second one's turned over.
  const expected = separate.hingeMoments[0] - separate.hingeMoments[1];
  assert.ok(Math.abs(expected) > 0);
  assert.ok(Math.abs(combined.hingeMoments[0] - expected) < SAME * Math.abs(expected));
});

test("a box in the lists of both components of a control surface is refused, naming it", () => {
  const text = plateWing({ trim: ["Flap", DEFLECTION], extra: [...HINGES, INBOARD,
    `AeroBoxList;25;${TRAILING[1]};${TRAILING[2]}`, "AeroControlSurface;80;Flap;7;24;8;25"] });
  assert.throws(() => withRun(text, () => null), new RegExp(`Flap: box ${TRAILING[1]} is in the lists of both`));
});

// --- 2. Thermal loads and enforced displacements ---------------------------------------------------------------------

// A strut under the tip, from the grid point 900 on the ground to the trailing edge: a rod of stiffness k = EA / L.
const STRUT_AREA = 0.01;
const STRUT_MODULUS = 1.0e6;
const STRUT_LENGTH = 1;
const EXPANSION = 1.0e-5;
const STRUT = [`Node;900;;${CHORD}.;${SPAN}.;-${STRUT_LENGTH}.`, `Rod2;500;5;900;${TIP_NODE}`,
  `RodProp;5;2;${STRUT_AREA}`, `IsoMat;2;${STRUT_MODULUS};;0.3;0.;${EXPANSION};0.`];
const GROUNDED = "SinglePointConstrList;1;123456;900";

test("a heated strut loads a trimmed wing as the pair of forces E A alpha T at its ends", () => {
  const RISE = 100;
  const force = STRUT_MODULUS * STRUT_AREA * EXPANSION * RISE;
  const heated = withRun(plateWing({ caseLines: ["TemperatureSelection;7;TemperatureLoadPart"], extra: [...STRUT,
    GROUNDED, "DefaultTemperatureLoad;7;0.", `NodeTemperatureLoad;7;900;${RISE}.;${TIP_NODE};${RISE}.`] }),
  (run) => run);
  const pushed = withRun(plateWing({ caseLines: ["StaticLoadSelection;9"], extra: [...STRUT, GROUNDED,
    `PointForceLoad;9;${TIP_NODE};;${force};0.;0.;1.`, `PointForceLoad;9;900;;${force};0.;0.;-1.`] }), (run) => run);
  const plain = withRun(plateWing({ extra: [...STRUT, GROUNDED] }), (run) => run);
  const nodes = [...WING_NODES, 900];
  assert.ok(largestDifference(nodalValues(heated, "displacements", nodes),
    nodalValues(pushed, "displacements", nodes)) < SAME);
  assert.ok(largestDifference(heated.aeroelastic.subcases[0].pressures, pushed.aeroelastic.subcases[0].pressures) <
    SAME);
  assert.ok(largestDifference(nodalValues(heated, "singlePointConstrForces", nodes),
    nodalValues(pushed, "singlePointConstrForces", nodes)) < SAME);
  // The strut matters: the pressures are not those of the wing without its load.
  assert.ok(largestDifference(heated.aeroelastic.subcases[0].pressures, plain.aeroelastic.subcases[0].pressures) >
    1e-3);
});

test("an enforced displacement of the foot of a strut loads a trimmed wing as the force k d at its head", () => {
  const RAISE = 0.01;
  const force = STRUT_MODULUS * STRUT_AREA / STRUT_LENGTH * RAISE;
  const pushed = withRun(plateWing({ caseLines: ["StaticLoadSelection;9"], extra: [...STRUT, GROUNDED,
    `PointForceLoad;9;${TIP_NODE};;${force};0.;0.;1.`] }), (run) => run);
  // The foot raised by an EnforcedMotionConstr of the load set, then by the enforced value of an SPC card.
  const byLoadSet = withRun(plateWing({ caseLines: ["StaticLoadSelection;9"], extra: [...STRUT,
    "SinglePointConstrList;1;12456;900", `EnforcedMotionConstr;9;900;3;${RAISE}`] }), (run) => run);
  const byConstraint = withRun(plateWing({ extra: [...STRUT, "SinglePointConstrList;1;12456;900",
    `SinglePointConstr;1;900;3;${RAISE}`] }), (run) => run);
  for (const enforced of [byLoadSet, byConstraint]) {
    assert.ok(largestDifference(nodalValues(enforced, "displacements", WING_NODES),
      nodalValues(pushed, "displacements", WING_NODES)) < SAME);
    assert.ok(largestDifference(enforced.aeroelastic.subcases[0].pressures, pushed.aeroelastic.subcases[0].pressures) <
      SAME);
    // The foot is where it was put.
    assert.equal(nodalValues(enforced, "displacements", [900])[2], RAISE);
  }
});


// --- 3. Scheduled control surfaces -----------------------------------------------------------------------------------

const FLAP = [...HINGES, `AeroBoxList;26;${TRAILING.join(";")}`, "AeroControlSurface;80;Flap;7;26"];
const ANGLE = 0.03; // the angle of attack of the trim card

test("a control surface scheduled on the angle of attack and the Mach number takes the deflection of its table", () => {
  // Over the angle alone: 0 at 0 and 0.2 at 0.1 radian, so 0.06 at the angle of the trim.
  const byAngle = withRun(plateWing({ caseLines: ["ControlScheduleSelection;40"], extra: [...FLAP,
    "AeroFactorList;31;0.;0.1", "AeroFactorList;32;0.;0.2", "AeroControlSchedule;40;80;31;;32"] }), (run) => run);
  const [scheduled] = byAngle.aeroelastic.subcases;
  const flap = scheduled.variables.find((variable) => variable.label === "Flap");
  assert.equal(flap.state, "scheduled");
  assert.ok(Math.abs(flap.value - 0.2 * ANGLE / 0.1) < 1e-15, `${flap.value}`);
  const fixed = withRun(plateWing({ trim: ["Flap", flap.value], extra: FLAP }), (run) => run.aeroelastic.subcases[0]);
  assert.ok(largestDifference(scheduled.pressures, fixed.pressures) < SAME);
  // Over both: the table at Mach 0 then at Mach 0.6, the angles varying fastest; at Mach 0.3 the mean of the two.
  const byBoth = withRun(plateWing({ caseLines: ["ControlScheduleSelection;40"], extra: [...FLAP,
    "AeroFactorList;31;0.;0.1", "AeroFactorList;33;0.;0.6", "AeroFactorList;32;0.;0.2;0.;0.4",
    "AeroControlSchedule;40;80;31;33;32"] }), (run) => run.aeroelastic.subcases[0]);
  const both = byBoth.variables.find((variable) => variable.label === "Flap");
  assert.ok(Math.abs(both.value - 0.3 * ANGLE / 0.1) < 1e-15, `${both.value}`);
});

test("a trim answers the request of the monitor points with its own loads, and says nothing of it", () => {
  const run = withRun(plateWing({ caseLines: ["MonitorPointOutput;All"] }), (r) => r);
  assert.ok(!run.diagnostics.some((d) => d.code === "output-not-produced" && /MonitorPointOutput/.test(d.message)),
    JSON.stringify(run.diagnostics));
  assert.ok(run.aeroelastic.subcases[0].monitorLoads.length > 0);
});

test("a trim gives the loads of its trimmed state when asked for, those of a SET alone, the applied loads again", () => {
  const run = withRun(plateWing({ caseLines: ["AppliedLoadOutput;All", "TrimLoadOutput;All"] }), (r) => r);
  assert.ok(!run.diagnostics.some((d) => d.code === "output-not-produced" && /TrimLoadOutput/.test(d.message)),
    JSON.stringify(run.diagnostics));
  const [applied, trimmed] = ["appliedLoads", "trimLoads"].map((kind) =>
    run.nodalTables.find((candidate) => candidate.kind === kind));
  assert.deepEqual(Array.from(trimmed.ids), Array.from(applied.ids));
  assert.deepEqual(Array.from(trimmed.values), Array.from(applied.values));
  assert.ok(Array.from(trimmed.values).some((value) => value !== 0)); // the lift of the panel
  const [first, last] = [trimmed.ids[0], trimmed.ids[trimmed.ids.length - 1]];
  const some = withRun(plateWing({ caseLines: [`SetDefinition;5;${first};${last}`, "TrimLoadOutput;5"] }), (r) => r);
  assert.deepEqual(Array.from(some.nodalTables.find((candidate) => candidate.kind === "trimLoads").ids),
    [first, last]);
  const none = withRun(plateWing(), (r) => r);
  assert.ok(!none.nodalTables.some((candidate) => candidate.kind === "trimLoads"));
});

test("a dynamic table no control surface names is ignored by a trim, with or without control surfaces", () => {
  const table = "TableDynamic1;10;;;0.;0.3;100.;0.3;EndTable";
  for (const extra of [[table], [...FLAP, table]]) {
    const ignored = withRun(plateWing({ extra }), (run) => run);
    const warning = ignored.diagnostics.find((d) => d.code === "ignored-card" && d.card === "TableDynamic1");
    assert.ok(warning, JSON.stringify(ignored.diagnostics));
  }
});

test("a schedule whose table is not one deflection per angle and Mach number is refused, naming its list", () => {
  const text = plateWing({ caseLines: ["ControlScheduleSelection;40"], extra: [...FLAP, "AeroFactorList;31;0.;0.1",
    "AeroFactorList;32;0.;0.2;0.3", "AeroControlSchedule;40;80;31;;32"] });
  assert.throws(() => withRun(text, () => null), /schedule-list[^\n]*expected 2 deflections in the AeroFactorList 32/);
});

// --- 4. Redundant control surfaces -----------------------------------------------------------------------------------

// The wing on a vertical slide: its root moves along z alone, held at the grid point 1 by the support of the trim. The
// angle of attack and the acceleration are given, so that the two flaps must cancel the lift: one equation for two
// free control surfaces.
function slidingWing(surfaces) {
  return plateWing({ trim: ["RigidAccelZ", 0], extra: [...HINGES, INBOARD, OUTBOARD, ...surfaces,
    "AeroRigidTrimVariable;71;RigidAccelZ", "FreeBodySupport;1;3"] })
    .replace(/SinglePointConstrList;1;123456;/, "SinglePointConstrList;1;12456;");
}

const LIFT = 2; // the index of CZ in the coefficients of a variable

test("two free flaps for one equation share the lift in proportion to what each one gives", () => {
  const run = withRun(slidingWing(["AeroControlSurface;80;In;7;24", "AeroControlSurface;81;Out;7;25"]), (r) => r);
  const [trim] = run.aeroelastic.subcases;
  assert.equal(trim.isRedundant, true);
  assert.deepEqual(trim.limitsReached, []);
  assert.ok(run.diagnostics.some((d) => d.code === "trim-redundant"), JSON.stringify(run.diagnostics));
  const valueOf = (label) => trim.variables.find((variable) => variable.label === label).value;
  const liftOf = (label) => trim.derivatives.find((row) => row.label === label).elasticRestrained[LIFT];
  // The same limits, so the same weights: the smallest sum of squares on the line of the equation is along its
  // normal, each deflection proportional to its lift slope.
  assert.ok(Math.abs(valueOf("In")) > 1e-3);
  assert.ok(Math.abs(valueOf("In") / valueOf("Out") - liftOf("In") / liftOf("Out")) < 1e-8);
  // And the lift is cancelled.
  const lift = liftOf("AngleOfAttack") * ANGLE + liftOf("In") * valueOf("In") + liftOf("Out") * valueOf("Out");
  assert.ok(Math.abs(lift) < 1e-10 * Math.abs(liftOf("AngleOfAttack") * ANGLE), `${lift}`);
});

test("a hinge moment limit of a redundant trim stops its flap, and the other one gives the rest", () => {
  const free = withRun(slidingWing(["AeroControlSurface;80;In;7;24", "AeroControlSurface;81;Out;7;25"]),
    (run) => run.aeroelastic.subcases[0]);
  const hingeOf = (trim, label) => trim.hingeMoments[["In", "Out"].indexOf(label)];
  // Half of the hinge moment the inboard flap takes when nothing stops it.
  const allowed = 0.5 * Math.abs(hingeOf(free, "In"));
  const limited = withRun(slidingWing([`AeroControlSurface;80;In;7;24;;;;;;;;;${-allowed};${allowed}`,
    "AeroControlSurface;81;Out;7;25"]), (run) => run.aeroelastic.subcases[0]);
  assert.deepEqual(limited.limitsReached, ["the hinge moment of In"]);
  assert.ok(Math.abs(Math.abs(hingeOf(limited, "In")) - allowed) < 1e-8 * allowed);
  const valueOf = (trim, label) => trim.variables.find((variable) => variable.label === label).value;
  assert.ok(Math.abs(valueOf(limited, "Out")) > Math.abs(valueOf(free, "Out")));
  const liftOf = (label) => limited.derivatives.find((row) => row.label === label).elasticRestrained[LIFT];
  const lift = liftOf("AngleOfAttack") * ANGLE + liftOf("In") * valueOf(limited, "In") +
    liftOf("Out") * valueOf(limited, "Out");
  assert.ok(Math.abs(lift) < 1e-10 * Math.abs(liftOf("AngleOfAttack") * ANGLE), `${lift}`);
});

// The rule of the model parameter TrimRedundantRule RollMoment: each free flap along the square of its largest
// deflection times its roll moment coefficient (restrained elastic), the one factor from the equation. The outboard
// flap may deflect half as far as the inboard one.
const ROLL = 3; // the index of CMX in the coefficients of a variable
const rollMomentWing = (surfaces) => slidingWing(surfaces).replace("FreeBodySupport;1;3",
  "FreeBodySupport;1;3\nParameter;TrimRedundantRule;RollMoment");
const LIMITED_FLAPS = ["AeroControlSurface;80;In;7;24;;;;;;;-0.4;0.4", "AeroControlSurface;81;Out;7;25;;;;;;;-0.2;0.2"];

// Limits in the same ratio as LIMITED_FLAPS, wide enough that the flaps stay within them.
const WIDE_FLAPS = ["AeroControlSurface;80;In;7;24;;;;;;;-4;4", "AeroControlSurface;81;Out;7;25;;;;;;;-2;2"];

test("with TrimRedundantRule RollMoment the free flaps share the lift along their roll moment and their limits", () => {
  const run = withRun(rollMomentWing(WIDE_FLAPS), (r) => r);
  const [trim] = run.aeroelastic.subcases;
  assert.equal(trim.isRedundant, true);
  assert.ok(run.diagnostics.some((d) => d.code === "trim-redundant" && /RollMoment/.test(d.message)),
    JSON.stringify(run.diagnostics));
  const valueOf = (label) => trim.variables.find((variable) => variable.label === label).value;
  const rowOf = (label) => trim.derivatives.find((row) => row.label === label).elasticRestrained;
  // In / Out = (4² · CMX_In) / (2² · CMX_Out), nothing at a limit
  assert.deepEqual(trim.limitsReached, []);
  const expected = (4 * 4 * rowOf("In")[ROLL]) / (2 * 2 * rowOf("Out")[ROLL]);
  assert.ok(Math.abs(valueOf("In")) > 1e-3);
  assert.ok(Math.abs(valueOf("In") / valueOf("Out") / expected - 1) < 1e-10, `${valueOf("In") / valueOf("Out")}`);
  // The lift is cancelled all the same.
  const lift = rowOf("AngleOfAttack")[LIFT] * ANGLE + rowOf("In")[LIFT] * valueOf("In") +
    rowOf("Out")[LIFT] * valueOf("Out");
  assert.ok(Math.abs(lift) < 1e-10 * Math.abs(rowOf("AngleOfAttack")[LIFT] * ANGLE), `${lift}`);
  // Not the least deflection trim, whose ratio is that of the lift slopes over the weights.
  const least = withRun(slidingWing(WIDE_FLAPS), (r) => r.aeroelastic.subcases[0]);
  const leastIn = least.variables.find((variable) => variable.label === "In").value;
  assert.ok(Math.abs(leastIn - valueOf("In")) > 1e-3 * Math.abs(leastIn));
});

test("the position limits of a flap may be tables against the dynamic pressure, taken at that of the trim", () => {
  // At the dynamic pressure of the trim, 10, the tables of the inboard flap give -0.4 and 0.4, halfway between their
  // points: the trim of the constant limits -0.4 and 0.4.
  const tables = ["TableDynamic1;20;;;0.;-0.6;20.;-0.2;EndTable", "TableDynamic1;21;;;0.;0.6;20.;0.2;EndTable"];
  const fromTables = ["AeroControlSurface;80;In;7;24;;;;;;;;;;;20;21", LIMITED_FLAPS[1], ...tables];
  const run = withRun(rollMomentWing(fromTables), (r) => r);
  assert.ok(!run.diagnostics.some((d) => d.card === "TableDynamic1"), JSON.stringify(run.diagnostics));
  const [trim] = run.aeroelastic.subcases;
  assert.deepEqual(Array.from(trim.positionLimits), [-0.4, 0.4, -0.2, 0.2]);
  const constant = withRun(rollMomentWing(LIMITED_FLAPS), (r) => r.aeroelastic.subcases[0]);
  const valueOf = (subcase, label) => subcase.variables.find((variable) => variable.label === label).value;
  for (const label of ["In", "Out"])
    assert.ok(Math.abs(valueOf(trim, label) - valueOf(constant, label)) < 1e-12 * Math.abs(valueOf(constant, label)),
      `${label}: ${valueOf(trim, label)} against ${valueOf(constant, label)}`);
});

// The flaps of the rule with the same limits, ±limit: their deflections do not depend on it (each along limit² · CMX,
// one factor).
const sameLimits = (limit, hinge = "") => [`AeroControlSurface;80;In;7;24;;;;;;;${-limit};${limit};${hinge}`,
  `AeroControlSurface;81;Out;7;25;;;;;;;${-limit};${limit}`];

test("with TrimRedundantRule RollMoment a flap beyond its position limit is held there, and the other gives the rest", () => {
  const free = withRun(rollMomentWing(sameLimits(1)), (r) => r.aeroelastic.subcases[0]);
  const valueOf = (trim, label) => trim.variables.find((variable) => variable.label === label).value;
  // The flap that deflects the most, a little beyond a limit the other is well within.
  const [large, small] = Math.abs(valueOf(free, "In")) > Math.abs(valueOf(free, "Out")) ? ["In", "Out"] : ["Out", "In"];
  const limit = 0.9 * Math.abs(valueOf(free, large));
  const run = withRun(rollMomentWing(sameLimits(limit)), (r) => r);
  const [held] = run.aeroelastic.subcases;
  assert.deepEqual(held.limitsReached, [large]);
  assert.ok(Math.abs(Math.abs(valueOf(held, large)) - limit) < 1e-12 * limit, `${valueOf(held, large)}`);
  // The other one moves to keep the lift balanced (below), within its limit.
  assert.ok(Math.abs(valueOf(held, small) - valueOf(free, small)) > 1e-3 * Math.abs(valueOf(free, small)));
  assert.ok(Math.abs(valueOf(held, small)) < limit, `${valueOf(held, small)}`);
  assert.ok(run.diagnostics.some((d) => d.code === "trim-redundant" && new RegExp(`held at a limit: ${large}`).test(d.message)),
    JSON.stringify(run.diagnostics));
  const liftOf = (label) => held.derivatives.find((row) => row.label === label).elasticRestrained[LIFT];
  const lift = liftOf("AngleOfAttack") * ANGLE + liftOf("In") * valueOf(held, "In") + liftOf("Out") * valueOf(held, "Out");
  assert.ok(Math.abs(lift) < 1e-10 * Math.abs(liftOf("AngleOfAttack") * ANGLE), `${lift}`);
});

test("with TrimRedundantRule RollMoment a hinge moment beyond its limit is held there, the lift balanced", () => {
  const free = withRun(rollMomentWing(sameLimits(1)), (r) => r.aeroelastic.subcases[0]);
  const allowed = 0.5 * Math.abs(free.hingeMoments[0]);
  const held = withRun(rollMomentWing(sameLimits(1, `${-allowed};${allowed}`)), (r) => r.aeroelastic.subcases[0]);
  assert.deepEqual(held.limitsReached, ["the hinge moment of In"]);
  assert.ok(Math.abs(Math.abs(held.hingeMoments[0]) - allowed) < 1e-8 * allowed, `${held.hingeMoments[0]}`);
  const valueOf = (label) => held.variables.find((variable) => variable.label === label).value;
  const liftOf = (label) => held.derivatives.find((row) => row.label === label).elasticRestrained[LIFT];
  const lift = liftOf("AngleOfAttack") * ANGLE + liftOf("In") * valueOf("In") + liftOf("Out") * valueOf("Out");
  assert.ok(Math.abs(lift) < 1e-10 * Math.abs(liftOf("AngleOfAttack") * ANGLE), `${lift}`);
});

test("with TrimRedundantRule RollMoment limits that leave no flap to balance the lift are refused", () => {
  // Limits far below the deflections the lift needs: both flaps held, nothing left.
  assert.throws(() => withRun(rollMomentWing(sameLimits(1e-4)), () => null), /within the limits/);
});

test("with TrimRedundantRule RollMoment a free variable that takes the one equation leaves the flaps none: refused", () => {
  // The angle of attack free too: it balances the lift alone, and nothing is left to move the flaps.
  const free = rollMomentWing(LIMITED_FLAPS).replace(/(AeroTrim;\d+;[^;]*;[^;]*;)AngleOfAttack;[^;]*;/, "$1");
  assert.throws(() => withRun(free, () => null), /TrimRedundantRule RollMoment[^\n]*expected 0 free variable/);
});

test("a TrimRedundantRule that is neither LeastDeflection nor RollMoment is refused", () => {
  const text = slidingWing(LIMITED_FLAPS).replace("FreeBodySupport;1;3",
    "FreeBodySupport;1;3\nParameter;TrimRedundantRule;Sometimes");
  oor.writeFile("/work/trim-redundant-rule.oos", text);
  const deck = oor.readModel("/work/trim-redundant-rule.oos");
  const model = solver.modelFromReader(oor, deck);
  try {
    const refusals = model.checkSupport("aeroelastic").refusals.filter((d) => d.code === "invalid-parameter");
    assert.equal(refusals.length, 1, JSON.stringify(model.checkSupport("aeroelastic").refusals));
    assert.equal(refusals[0].field, "TrimRedundantRule");
    assert.match(refusals[0].text, /LeastDeflection/);
    assert.match(refusals[0].text, /RollMoment/);
    assert.match(refusals[0].text, /found Sometimes/);
  } finally { model.delete(); deck.delete(); }
});

// --- 5. Trim variables with user-defined aerodynamics ----------------------------------------------------------------

const BOX_COUNT = 4 * BOXES_A_STRIP;
// A controller, and the control vector that gives it the magnitude 2: a vector of that control vector is the effect of
// the controller at 2, so half of it is the effect of a unit.
const CONTROLLER = ["AeroController;90;Camber", "AeroControlVector;95;Camber;2."];
const SETTING = 0.5; // the value of the controller on the trim card
// A matrix of one column on the boxes of the j set, the same value on each.
const uniformMatrix = (name, value) => [`DirectMatrix;${name};0;2;1;0;${BOX_COUNT};1`,
  `DirectMatrix;${name};1;1;${value};Through;${BOX_COUNT}`];

test("a downwash vector of a controller acts as the angle of attack it is", () => {
  // A downwash of 0.1 radian on every box at the magnitude 2: 0.05 a unit, 0.025 at the setting.
  const user = withRun(plateWing({ trim: ["Camber", SETTING], extra: [...CONTROLLER, ...uniformMatrix("WCAMB", 0.1),
    "AeroDownwash;0.3;Asymmetric;Asymmetric;95;WCAMB"] }), (run) => run.aeroelastic.subcases[0]);
  const text = plateWing({}).replace(`AngleOfAttack;${ANGLE}`, `AngleOfAttack;${ANGLE + 0.5 * 0.1 * SETTING}`);
  const angle = withRun(text, (run) => run.aeroelastic.subcases[0]);
  assert.ok(largestDifference(user.pressures, angle.pressures) < SAME);
  // The derivative of the controller is that of the angle of attack times its downwash a unit.
  const liftOf = (trim, label) => trim.derivatives.find((row) => row.label === label).elasticRestrained[LIFT];
  assert.ok(Math.abs(liftOf(user, "Camber") / liftOf(user, "AngleOfAttack") - 0.05) < 1e-9);
  // A control vector written as a perturbation, the intercept at zero beside the controller: the same vector.
  const perturbation = withRun(plateWing({ trim: ["Camber", SETTING], extra: ["AeroController;90;Camber",
    "AeroControlVector;95;Camber;2.;Intercept;0.", ...uniformMatrix("WCAMB", 0.1),
    "AeroDownwash;0.3;Asymmetric;Asymmetric;95;WCAMB"] }), (run) => run.aeroelastic.subcases[0]);
  assert.deepEqual(Array.from(perturbation.pressures), Array.from(user.pressures));
});

test("a pressure vector of a controller adds its pressures as the pressure matrix of the model does", () => {
  // 0.2 on every box at the magnitude 2: 0.05 at the setting, the pressures of an AeroPressureMatrix of 0.05.
  const user = withRun(plateWing({ trim: ["Camber", SETTING], extra: [...CONTROLLER, ...uniformMatrix("PCAMB", 0.2),
    "AeroPressureVector;0.3;Asymmetric;Asymmetric;95;PCAMB"] }), (run) => run);
  const matrix = withRun(plateWing({ extra: uniformMatrix("AeroPressureMatrix", 0.05) }), (run) => run);
  assert.ok(largestDifference(user.aeroelastic.subcases[0].pressures, matrix.aeroelastic.subcases[0].pressures) <
    SAME);
  assert.ok(largestDifference(nodalValues(user, "displacements", WING_NODES),
    nodalValues(matrix, "displacements", WING_NODES)) < SAME);
});

test("a force vector of a controller on the structure loads the wing as the applied load it is", () => {
  // A force of 4 at the tip at the magnitude 2: 1 at the setting; per unit dynamic pressure (10), ten times that.
  const forceCards = (word) => [...CONTROLLER, `PointForceLoad;9;${TIP_NODE};;4.;0.;0.;1.`,
    `AeroForceVector;0.3;Asymmetric;Asymmetric;95;Structure;9;;${word}`];
  for (const [word, force] of [["", 1], ["PerDynamicPressure", 10]]) {
    const user = withRun(plateWing({ trim: ["Camber", SETTING], extra: forceCards(word) }), (run) => run);
    const applied = withRun(plateWing({ caseLines: ["StaticLoadSelection;8"],
      extra: [`PointForceLoad;8;${TIP_NODE};;${force}.;0.;0.;1.`] }), (run) => run);
    assert.ok(largestDifference(user.aeroelastic.subcases[0].pressures, applied.aeroelastic.subcases[0].pressures) <
      SAME, word);
    assert.ok(largestDifference(nodalValues(user, "displacements", WING_NODES),
      nodalValues(applied, "displacements", WING_NODES)) < SAME, word);
  }
});

test("a user vector whose control vector is not one variable with a magnitude is refused, naming it", () => {
  const text = plateWing({ trim: ["Camber", SETTING], extra: ["AeroController;90;Camber",
    "AeroControlVector;95;Camber;2.;AngleOfAttack;1.", ...uniformMatrix("WCAMB", 0.1),
    "AeroDownwash;0.3;Asymmetric;Asymmetric;95;WCAMB"] });
  assert.throws(() => withRun(text, () => null), /user-vector-control[^\n]*AeroDownwash of AeroControlVector 95/);
  // A controller no vector names has no effect: free, it is refused.
  const idle = plateWing({ extra: ["AeroController;90;Camber", "FreeBodySupport;1;3",
    "AeroRigidTrimVariable;71;RigidAccelZ"] })
    .replace(/SinglePointConstrList;1;123456;/, "SinglePointConstrList;1;12456;");
  assert.throws(() => withRun(idle, () => null), /trim-user-variable[^\n]*Camber/);
});

// --- 6. A weighting of the theoretical forces ------------------------------------------------------------------------

const K_SET = 2 * BOX_COUNT; // two rows a box: its force, then its moment
const PRESSURE = 10; // the dynamic pressure of the trim card
// A weighting matrix of the k set by position, from the terms of each column: the values of its rows from the
// diagonal down (a column is one record; a value is written as a real, an integer there being a row number).
function weighting(valuesOfColumn, name = "AeroWeightingMatrix") {
  const real = (value) => Number.isInteger(value) ? `${value}.` : `${value}`;
  const cards = [`DirectMatrix;${name};0;1;1;0;${K_SET};${K_SET}`];
  for (let column = 1; column <= K_SET; ++column)
    cards.push(`DirectMatrix;${name};${column};${column};${valuesOfColumn(column).map(real).join(";")}`);
  return cards;
}
const DIVERGENCE = ["AeroDivergence;7;1;0.3"];
const WITH_DIVERGENCE = ["DivergenceSelection;7"];
const firstRoot = (run) => run.aeroelastic.divergence[0].machs[0].dynamicPressures[0];

test("the identity as a weighting matrix changes no bit of a trim", () => {
  const plain = withRun(plateWing({}), (run) => run.aeroelastic.subcases[0]);
  const weighted = withRun(plateWing({ extra: weighting(() => [1]) }),
    (run) => run.aeroelastic.subcases[0]);
  assert.deepEqual(Array.from(weighted.pressures), Array.from(plain.pressures));
  assert.deepEqual(Array.from(weighted.boxForces), Array.from(plain.boxForces));
});

test("a uniform weighting of the forces is the dynamic pressure multiplied by it", () => {
  const FACTOR = 1.2;
  const weighted = withRun(plateWing({ caseLines: WITH_DIVERGENCE,
    extra: [...DIVERGENCE, ...weighting(() => [FACTOR])] }), (run) => run);
  const faster = withRun(plateWing({ caseLines: WITH_DIVERGENCE, extra: DIVERGENCE })
    .replace(`AeroTrim;5;0.3;${PRESSURE}.`, `AeroTrim;5;0.3;${PRESSURE * FACTOR}.`), (run) => run);
  const [a] = weighted.aeroelastic.subcases;
  const [b] = faster.aeroelastic.subcases;
  // The same pressure coefficients (the structure deforms the same), the same forces and displacements.
  assert.ok(largestDifference(a.pressures, b.pressures) < SAME);
  assert.ok(largestDifference(a.boxForces, b.boxForces) < SAME);
  assert.ok(largestDifference(a.boxMoments, b.boxMoments) < SAME);
  assert.ok(largestDifference(nodalValues(weighted, "displacements", WING_NODES),
    nodalValues(faster, "displacements", WING_NODES)) < SAME);
  // And the wing diverges at a dynamic pressure lower by the factor.
  assert.ok(Math.abs(firstRoot(weighted) * FACTOR / firstRoot(faster) - 1) < 1e-8);
});

test("a weighting that adds to the moment of each box a length times its force moves the pitching moment", () => {
  // The moment row of each box takes SHIFT times its force: the force of the box acts SHIFT further along the flow.
  const SHIFT = 0.1;
  const shifted = (column) => column % 2 === 1 ? [1, SHIFT] : [1];
  const rigidOf = (text) => withRun(text, (run) =>
    run.aeroelastic.subcases[0].derivatives.find((row) => row.label === "AngleOfAttack").rigidUnsplined);
  const plain = rigidOf(plateWing({}));
  const weighted = rigidOf(plateWing({ extra: weighting(shifted) }));
  const [, , lift, , pitch] = plain;
  assert.ok(Math.abs(weighted[2] - lift) < SAME * Math.abs(lift));
  // The moment that works in the slope of a box is minus its moment about the span: CMY falls by SHIFT·CZ / c.
  const expected = pitch - SHIFT * lift / CHORD;
  assert.ok(Math.abs(weighted[4] - expected) < SAME * Math.abs(expected), `${weighted[4]} for ${expected}`);
});

// A weighting leaves the pressures given beside the lattice's as they are. With a uniform weighting FACTOR, the forces
// of the lattice are those of a dynamic pressure FACTOR times higher; at that pressure, pressures FACTOR times lower
// give the same forces q Δcp_e A: the two models carry the same loads everywhere.
const FACTOR = 1.2;
const GIVEN = 0.05; // the pressure coefficient given on every box
const atHigherPressure = (text) =>
  text.replace(`AeroTrim;5;0.3;${PRESSURE}.`, `AeroTrim;5;0.3;${PRESSURE * FACTOR}.`);

// The two runs carry the same loads: displacements, box forces and moments, hinge moments and monitor points; their
// pressures are the same but for the given ones, `given` in the first and `given` / FACTOR in the second.
function assertSameLoads(weighted, faster, given) {
  const [a] = weighted.aeroelastic.subcases;
  const [b] = faster.aeroelastic.subcases;
  assert.ok(largestDifference(a.boxForces, b.boxForces) < SAME);
  assert.ok(largestDifference(a.boxMoments, b.boxMoments) < SAME);
  assert.ok(largestDifference(a.hingeMoments, b.hingeMoments) < SAME);
  assert.ok(largestDifference(nodalValues(weighted, "displacements", WING_NODES),
    nodalValues(faster, "displacements", WING_NODES)) < SAME);
  assert.equal(a.monitorLoads.length, b.monitorLoads.length);
  for (let point = 0; point < a.monitorLoads.length; ++point)
    assert.ok(largestDifference(a.monitorLoads[point].loads, b.monitorLoads[point].loads) < SAME, `point ${point}`);
  const lattice = (trim, value) => Array.from(trim.pressures, (pressure) => pressure - value);
  assert.ok(largestDifference(lattice(a, given), lattice(b, given / FACTOR)) < SAME);
}

test("a weighting weights the forces of the lattice and leaves a pressure matrix as it is", () => {
  const cards = (given) => [...FLAP, ...uniformMatrix("AeroPressureMatrix", given)];
  const weighted = withRun(plateWing({ trim: ["Flap", DEFLECTION],
    extra: [...cards(GIVEN), ...weighting(() => [FACTOR])] }), (run) => run);
  const faster = withRun(atHigherPressure(plateWing({ trim: ["Flap", DEFLECTION], extra: cards(GIVEN / FACTOR) })),
    (run) => run);
  assertSameLoads(weighted, faster, GIVEN);
  // The given pressures are in the results as they were given: their part of the box forces is q Δcp_e A.
  const alone = withRun(plateWing({ trim: ["Flap", DEFLECTION], extra: [...FLAP, ...weighting(() => [FACTOR])] })
    .replace(/IsoMat;1;1.e6;/, "IsoMat;1;1.e12;"), (run) => run.aeroelastic.subcases[0]);
  const stiff = withRun(plateWing({ trim: ["Flap", DEFLECTION],
    extra: [...cards(GIVEN), ...weighting(() => [FACTOR])] }).replace(/IsoMat;1;1.e6;/, "IsoMat;1;1.e12;"),
  (run) => run.aeroelastic.subcases[0]);
  const boxArea = CHORD * SPAN / BOX_COUNT;
  for (let box = 0; box < BOX_COUNT; ++box) {
    const added = stiff.boxForces[box] - alone.boxForces[box];
    assert.ok(Math.abs(added - PRESSURE * GIVEN * boxArea) < 1e-5 * PRESSURE * GIVEN * boxArea, `box ${box}: ${added}`);
  }
});

test("a weighting leaves a pressure matrix as it is in a free trim, which finds the same flap", () => {
  const cards = (given) => [`AeroBoxList;26;${TRAILING.join(";")}`, "AeroControlSurface;80;Flap;7;26",
    ...uniformMatrix("AeroPressureMatrix", given)];
  const weighted = withRun(slidingWing([...cards(GIVEN), ...weighting(() => [FACTOR])]), (run) => run);
  const faster = withRun(atHigherPressure(slidingWing(cards(GIVEN / FACTOR))), (run) => run);
  assertSameLoads(weighted, faster, GIVEN);
  const flapOf = (run) => run.aeroelastic.subcases[0].variables.find((variable) => variable.label === "Flap");
  assert.equal(flapOf(weighted).state, "free");
  assert.ok(Math.abs(flapOf(weighted).value) > 1e-3);
  assert.ok(Math.abs(flapOf(weighted).value / flapOf(faster).value - 1) < SAME);
});

test("a weighting leaves the pressure vector of a controller as it is", () => {
  // The vector at the magnitude 2 of the controller: twice the pressures of a unit of it.
  const cards = (given) => [...FLAP, ...CONTROLLER, ...uniformMatrix("PCAMB", 2 * given / SETTING),
    "AeroPressureVector;0.3;Asymmetric;Asymmetric;95;PCAMB"];
  const trim = ["Flap", DEFLECTION, "Camber", SETTING];
  const weighted = withRun(plateWing({ trim, extra: [...cards(GIVEN), ...weighting(() => [FACTOR])] }), (run) => run);
  const faster = withRun(atHigherPressure(plateWing({ trim, extra: cards(GIVEN / FACTOR) })), (run) => run);
  assertSameLoads(weighted, faster, GIVEN);
});

test("a weighting that moves the forces of the lattice along the flow does not move the given pressures", () => {
  // The intercept of a model with a pressure matrix alone carries the given pressures and nothing of the lattice on
  // the rigid shape: its coefficients are those of the forces Δcp_e A at the quarter chords, with or without the
  // weighting that shifts the lattice's forces by SHIFT.
  const SHIFT = 0.1;
  const shifted = (column) => column % 2 === 1 ? [1, SHIFT] : [1];
  const referenceOf = (extra) => withRun(plateWing({ extra: [...FLAP, ...uniformMatrix("AeroPressureMatrix", GIVEN),
    ...extra] }), (run) => run.aeroelastic.subcases[0]);
  const plain = referenceOf([]);
  const weighted = referenceOf(weighting(shifted));
  // The reference area is that of the wing: CZ is the pressure coefficient itself.
  assert.ok(Math.abs(Math.abs(plain.reference.rigidUnsplined[2]) - GIVEN) < SAME * GIVEN);
  assert.ok(largestDifference(weighted.reference.rigidUnsplined, plain.reference.rigidUnsplined) < SAME);
  assert.ok(largestDifference(weighted.reference.rigidSplined, plain.reference.rigidSplined) < SAME);
  const [hinge] = plain.hingeMomentDerivatives;
  assert.ok(Math.abs(hinge.atReference[0]) > 0);
  assert.ok(Math.abs(weighted.hingeMomentDerivatives[0].atReference[0] / hinge.atReference[0] - 1) < SAME);
  // While the lattice's own forces do move: the pitching moment of the angle of attack changes.
  const pitchOf = (trim) => trim.derivatives.find((row) => row.label === "AngleOfAttack").rigidUnsplined[4];
  assert.ok(Math.abs(pitchOf(weighted) - pitchOf(plain)) > 1e-3 * Math.abs(pitchOf(plain)));
});

// --- 7. The monitor points a model declares --------------------------------------------------------------------------

const ROOT_NODES = Array.from({ length: CHORD_CELLS + 1 }, (_, i) => nodeOf(i, 0));
const ROOT_ELEMENTS = Array.from({ length: CHORD_CELLS }, (_, i) => 1 + i);
// The components: every box of the panel, the trailing boxes and the others (their union is the panel again), and
// every grid point of the wing; a point on each at the origin, in the basic system.
const LEADING = Array.from({ length: BOX_COUNT }, (_, k) => 100 + k).filter((box) => !TRAILING.includes(box));
const COMPONENTS = ["AeroComponent;PANEL;AeroPanels;100", `AeroBoxList;26;${TRAILING.join(";")}`,
  `AeroBoxList;27;${LEADING.join(";")}`, "AeroComponent;AFT;AeroBoxList;26", "AeroComponent;FORE;AeroBoxList;27",
  "AeroComponentUnion;BOTH;AFT;FORE", `IdListSet1;51;${WING_NODES.join(";")}`, "AeroComponent;WING;IdListSet1;51"];
const pointOn = (name, component) =>
  `MonitorIntegratedLoad1;${name};the loads of ${component};123456;${component};0;0.;0.;0.`;
const POINTS = ["PANEL", "AFT", "FORE", "BOTH", "WING"].map((component) => pointOn(`M${component}`, component));
const ELASTIC = 1; // the contribution of the trimmed elastic configuration among those of a monitor point

test("the monitor points of a model sum the loads of their components, unions and panels included", () => {
  const run = withRun(plateWing({ extra: [...COMPONENTS, ...POINTS] }), (r) => r);
  const [trim] = run.aeroelastic.subcases;
  const points = run.aeroelastic.monitorPoints;
  // The contribution `ELASTIC` of the point `name`, among the points of that name of its kind.
  const loadsOf = (name, isAerodynamic) => {
    const index = points.findIndex((point) => point.name === name && point.isAerodynamic === isAerodynamic);
    assert.ok(index >= 0, `the monitor point ${name}`);
    return Array.from(trim.monitorLoads[index].loads.subarray(6 * ELASTIC, 6 * ELASTIC + 6));
  };
  // The points the trim adds itself for the whole vehicle, on the boxes and on the structure, at the same origin.
  const vehicle = points.find((point) => point.pointClass === "vehicleCoefficients").name;
  const onBoxes = loadsOf(vehicle, true);
  assert.ok(Math.abs(onBoxes[2]) > 0);
  assert.ok(largestDifference(loadsOf("MPANEL", true), onBoxes) < SAME);
  assert.ok(largestDifference(loadsOf("MBOTH", true), onBoxes) < SAME);
  const parts = loadsOf("MAFT", true).map((load, k) => load + loadsOf("MFORE", true)[k]);
  assert.ok(largestDifference(parts, onBoxes) < SAME);
  assert.ok(largestDifference(loadsOf("MWING", false), loadsOf(vehicle, false)) < SAME);
});

test("a node force monitor point at the root of a clamped wing carries the lift of the wing", () => {
  const run = withRun(plateWing({ extra: [`IdListSet1;61;${ROOT_NODES.join(";")}`,
    `IdListSet1;62;${ROOT_ELEMENTS.join(";")}`,
    "MonitorNodeForceSum3;ROOT;the root section;123456;61;62;0;0.;0.;0.;S"] }), (r) => r);
  const [trim] = run.aeroelastic.subcases;
  assert.deepEqual(run.aeroelastic.monitorPoints3.map((point) => point.name), ["ROOT"]);
  // Without the forces of the clamp (the letter S), the forces of the root elements on the root grid points are the
  // load the section carries: the whole lift, which the clamp takes.
  const lift = trim.boxForces.reduce((sum, force) => sum + force, 0);
  const [, , shear] = trim.monitor3Loads[0].loads;
  assert.ok(Math.abs(lift) > 0);
  assert.ok(Math.abs(Math.abs(shear) - Math.abs(lift)) < 1e-8 * Math.abs(lift), `${shear} for ${lift}`);
});

const CONTRIBUTIONS = { rigidAir: 0, elastic: 1, inertial: 2, rigidApplied: 3, restrainedApplied: 4 };
const sumOf = (values) => values.reduce((sum, value) => sum + value, 0);
function near(actual, expected, tolerance, what) {
  assert.ok(Math.abs(actual - expected) <= tolerance * Math.abs(expected), `${what}: ${actual} differs from ${expected}`);
}
// The loads of contribution `contribution` of the point the trim adds for the whole vehicle, on the boxes or on the
// structure.
function vehicleLoads(run, isAerodynamic, contribution) {
  const points = run.aeroelastic.monitorPoints;
  const index = points.findIndex((point) => point.pointClass === "vehicleCoefficients" &&
    point.isAerodynamic === isAerodynamic);
  assert.ok(index >= 0);
  return Array.from(run.aeroelastic.subcases[0].monitorLoads[index].loads.subarray(6 * contribution,
    6 * contribution + 6));
}

test("the air loads the spline puts on the held grid points of a clamped root are no load of the structure", () => {
  const run = withRun(plateWing({ caseLines: ["TrimLoadOutput;All"] }), (r) => r);
  // The lift on the root grid points (component 3 of each), which goes straight into the clamp.
  const rootLift = sumOf(nodalValues(run, "trimLoads", ROOT_NODES).filter((_, k) => k % 6 === 2));
  const onBoxes = vehicleLoads(run, true, CONTRIBUTIONS.elastic)[2];
  const onStructure = vehicleLoads(run, false, CONTRIBUTIONS.elastic)[2];
  assert.ok(Math.abs(rootLift) > 1e-3 * Math.abs(onBoxes), `${rootLift} of ${onBoxes}`);
  assert.ok(Math.abs(onStructure - (onBoxes - rootLift)) < SAME * Math.abs(onBoxes), `${onStructure}`);
  // The stability derivatives on the structure lose it too: the splined lift below the unsplined one, and the elastic
  // restrained lift of the angle of attack (q = 10, S = 2, 0.03 rad) that of the structural monitor point.
  const alpha = run.aeroelastic.subcases[0].derivatives.find((row) => row.label === "AngleOfAttack");
  assert.ok(alpha.rigidSplined[2] < alpha.rigidUnsplined[2]);
  near(alpha.elasticRestrained[2] * 10 * CHORD * SPAN * ANGLE, onStructure, SAME, "the elastic lift on the structure");
});

test("the air of the deformation of an applied load is its restrained increment, apart from the air of the variables",
  () => {
    const force = 5;
    const plain = withRun(plateWing(), (r) => r);
    const loaded = withRun(plateWing({ caseLines: ["StaticLoadSelection;8"],
      extra: [`PointForceLoad;8;${TIP_NODE};;${force}.;0.;0.;1.`] }), (r) => r);
    // The angle of attack is given: the air of the variable is the same with and without the load.
    const elastic = (run, isAerodynamic) => vehicleLoads(run, isAerodynamic, CONTRIBUTIONS.elastic);
    assert.ok(largestDifference(elastic(loaded, true), elastic(plain, true)) < SAME);
    assert.ok(largestDifference(elastic(loaded, false), elastic(plain, false)) < SAME);
    // On the boxes, the restrained applied is the rest of the lift: the air the deformation of the load brings.
    const lift = sumOf(Array.from(loaded.aeroelastic.subcases[0].boxForces));
    const increment = vehicleLoads(loaded, true, CONTRIBUTIONS.restrainedApplied)[2];
    assert.ok(Math.abs(increment) > 1e-6 * Math.abs(lift));
    near(elastic(loaded, true)[2] + increment, lift, SAME, "the lift of the boxes");
    assert.deepEqual(vehicleLoads(loaded, true, CONTRIBUTIONS.rigidApplied), [0, 0, 0, 0, 0, 0]);
    // On the structure, the applied force alone (rigid applied), and with the air it brings (restrained applied).
    near(vehicleLoads(loaded, false, CONTRIBUTIONS.rigidApplied)[2], force, SAME, "the rigid applied lift");
    const restrained = vehicleLoads(loaded, false, CONTRIBUTIONS.restrainedApplied)[2];
    assert.ok(Math.abs(restrained - force) > 0 && Math.abs(restrained - force) <= Math.abs(increment) * (1 + SAME));
  });

test("a free body of a cut gives each part of the trimmed loads apart: what each one brings across the cut", () => {
  const force = 2;
  // The wing on a vertical slide, its acceleration free: the inertia balances the lift.
  const cut = [`IdListSet1;63;${Array.from({ length: CHORD_CELLS + 1 }, (_, i) => nodeOf(i, 1)).join(";")}`,
    `IdListSet1;64;${Array.from({ length: CHORD_CELLS }, (_, i) => 1 + i).join(";")}`,
    "MonitorNodeForceSum3;CUT;the section above the root;123456;63;64;0;0.5;0.5;0.",
    `PointForceLoad;8;${TIP_NODE};;${force}.;0.;0.;1.`, "AeroRigidTrimVariable;71;RigidAccelZ", "FreeBodySupport;1;3"];
  const run = withRun(plateWing({ caseLines: ["StaticLoadSelection;8"], extra: cut })
    .replace(/SinglePointConstrList;1;123456;/, "SinglePointConstrList;1;12456;"), (r) => r);
  const [trim] = run.aeroelastic.subcases;
  const [point] = trim.monitor3Loads;
  assert.equal(point.contributions.length, 30);
  const part = (contribution) => Array.from(point.contributions.subarray(6 * contribution, 6 * contribution + 6));
  // The trimmed state is their sum: the elastic air, less the inertia (as a load: the mass times the acceleration),
  // plus the restrained applied.
  const sum = part(CONTRIBUTIONS.elastic).map((load, k) =>
    load - part(CONTRIBUTIONS.inertial)[k] + part(CONTRIBUTIONS.restrainedApplied)[k]);
  assert.ok(largestDifference(sum, Array.from(point.loads)) < SAME);
  // Across the cut, each part brings minus what it puts beyond it: the tip force, and the inertia of the grid points
  // of the rows beyond the first (the plate of mass 0.04 lumped at the corners of its elements: 0.025 there).
  near(part(CONTRIBUTIONS.rigidApplied)[2], -force, SAME, "the applied force beyond the cut");
  near(part(CONTRIBUTIONS.inertial)[2], -0.025 * trim.supportAccelerations[0], 1e-9, "the inertia beyond the cut");
  assert.ok(Math.abs(part(CONTRIBUTIONS.rigidAir)[2]) > 0);
});

test("a monitor point whose component does not exist is left out with a warning, and the trim runs", () => {
  const run = withRun(plateWing({ extra: [pointOn("LOST", "NOWHERE")] }), (r) => r);
  assert.ok(run.diagnostics.some((d) => d.code === "monitor-unresolved" && /LOST/.test(d.message)),
    JSON.stringify(run.diagnostics));
  assert.ok(!run.aeroelastic.monitorPoints.some((point) => point.name === "LOST"));
});

// --- 8. The displacement of a monitor point, the strips of a panel, the inertia of a control surface ---------------

// A MonitorDisplacement on `component` at `point` (basic system), reporting `axes`, sampling `sampled` (blank: 123).
const displacementPoint = (name, axes, component, [x, y, z], sampled = "") =>
  `MonitorDisplacement;${name};the motion of ${component};${axes};${component};0;${x};${y};${z};;${sampled}`;
const meanOf = (values) => values.reduce((sum, value) => sum + value, 0) / values.length;
const largestOf = (values) => values.reduce((largest, value) => Math.max(largest, Math.abs(value)), 0);
const FIT = 1e-10; // a least-squares fit of a few points, against the largest motion
// The grid points of the tip row (along the chord, on a line) and of the row before it.
const rowNodes = (j) => Array.from({ length: CHORD_CELLS + 1 }, (_, i) => nodeOf(i, j));
const TIP_ROW = rowNodes(SPAN_CELLS);
const OUTER_ROWS = [...rowNodes(SPAN_CELLS - 1), ...TIP_ROW];

test("a displacement point at the middle of its grid points moves as their mean, one on a grid point as it", () => {
  // At the centroid of the points, Σ r_i = 0, and the fit Σ_i (t + θ × r_i − u_i) = 0 gives t the mean of the u_i.
  const centre = [CHORD / 2, SPAN * (SPAN_CELLS - 0.5) / SPAN_CELLS, 0];
  const run = withRun(plateWing({ extra: [`IdListSet1;63;${OUTER_ROWS.join(";")}`, "AeroComponent;OUTER;IdListSet1;63",
    displacementPoint("DOUTER", 123456, "OUTER", centre), `IdListSet1;64;${TIP_NODE}`,
    "AeroComponent;CORNER;IdListSet1;64", displacementPoint("DCORNER", 123456, "CORNER", [CHORD, SPAN, 0], 123456)] }),
  (r) => r);
  assert.ok(!run.diagnostics.some((d) => d.code === "monitor-displacement-undetermined"),
    JSON.stringify(run.diagnostics));
  assert.deepEqual(run.aeroelastic.monitorDisplacements.map((point) => point.name), ["DOUTER", "DCORNER"]);
  const [outer, corner] = run.aeroelastic.subcases[0].monitorDisplacements
    .map((point) => Array.from(point.displacements));
  const grid = nodalValues(run, "displacements", OUTER_ROWS);
  const scale = largestOf(grid);
  assert.ok(scale > 0);
  for (let c = 0; c < 3; ++c) {
    const mean = meanOf(OUTER_ROWS.map((_, k) => grid[6 * k + c]));
    assert.ok(Math.abs(outer[c] - mean) <= FIT * scale, `T${c + 1}: ${outer[c]} for ${mean}`);
  }
  assert.ok(outer.every(Number.isFinite));
  // On its one grid point, sampling its six components: that point's motion.
  const tip = nodalValues(run, "displacements", [TIP_NODE]);
  assert.ok(largestDifference(corner, tip) < FIT);
});

test("a displacement point on the line of its grid points leaves the rotation about that line undetermined", () => {
  const run = withRun(plateWing({ extra: [`IdListSet1;63;${TIP_ROW.join(";")}`, "AeroComponent;EDGE;IdListSet1;63",
    displacementPoint("DEDGE", 123456, "EDGE", [CHORD / 2, SPAN, 0])] }), (r) => r);
  const warning = run.diagnostics.find((d) => d.code === "monitor-displacement-undetermined");
  assert.ok(warning && /components 4 of the MonitorDisplacement DEDGE/.test(warning.message),
    JSON.stringify(run.diagnostics));
  const [edge] = run.aeroelastic.subcases[0].monitorDisplacements.map((point) => Array.from(point.displacements));
  // The tip row runs along x: a rotation about x moves none of its points.
  assert.ok(Number.isNaN(edge[3]));
  assert.ok([0, 1, 2, 4, 5].every((c) => Number.isFinite(edge[c])), `${edge}`);
  const grid = nodalValues(run, "displacements", TIP_ROW);
  const mean = meanOf(TIP_ROW.map((_, k) => grid[6 * k + 2]));
  assert.ok(Math.abs(edge[2] - mean) <= FIT * largestOf(grid));
});

// The plate cut between its second and third rows of elements into two components joined by stiff springs: the grid
// points of the cut repeated (TWIN more) for the outer elements, the springs on their five stiff components.
const CUT_ROW = 2;
const TWIN = 100;
function cutWing(text) {
  let cut = text;
  for (let i = 0; i < CHORD_CELLS; ++i) {
    const element = 1 + i + CHORD_CELLS * CUT_ROW;
    cut = cut.replace(`ShellQuad4;${element};1;${nodeOf(i, CUT_ROW)};${nodeOf(i + 1, CUT_ROW)};`,
      `ShellQuad4;${element};1;${TWIN + nodeOf(i, CUT_ROW)};${TWIN + nodeOf(i + 1, CUT_ROW)};`);
  }
  const added = rowNodes(CUT_ROW).flatMap((node, i) => [
    `Node;${TWIN + node};;${i * CHORD / CHORD_CELLS};${CUT_ROW * SPAN / SPAN_CELLS};0.`,
    ...[1, 2, 3, 4, 5].map((c) => `SpringDofInline;${500 + 5 * i + c};1.e4;${node};${c};${TWIN + node};${c}`)]);
  return cut.replace("[model]\n", `[model]\n${added.join("\n")}\n`);
}

test("a displacement point on interior grid points of a condensed unit moves as on the full path", () => {
  // The spline on the leading and trailing edges alone: the middle grid points are interior to the units of the two
  // components, and no output asks for them. They lie on a line along y: the rotation about y is left free (NaN on
  // both paths).
  const isMiddle = (node) => (node - 1) % (CHORD_CELLS + 1) === 1;
  const middle = WING_NODES.filter(isMiddle);
  const text = cutWing(plateWing({ extra: [`IdListSet1;63;${middle.join(";")}`, "AeroComponent;MIDDLE;IdListSet1;63",
    displacementPoint("DMIDDLE", 123456, "MIDDLE", [CHORD / 2, SPAN / 2, 0])] })
    .replace(`IdListSet1;50;${WING_NODES.join(";")}`,
      `IdListSet1;50;${WING_NODES.filter((n) => !isMiddle(n)).join(";")}`)
    .replace("DisplacementOutput;All\nSinglePointConstrForceOutput;All\n", ""));
  const motionOf = (run) => Array.from(run.aeroelastic.subcases[0].monitorDisplacements[0].displacements);
  const full = withRun(text, motionOf);
  const condensed = withRun(text, (run) => {
    assert.deepEqual(run.condensation.condensedUnits, [1, 2], JSON.stringify(run.condensation));
    return motionOf(run);
  }, { condensation: "all" });
  const FREE = 4; // R2
  assert.ok(Number.isNaN(full[FREE]) && Number.isNaN(condensed[FREE]));
  const fixed = (motion) => motion.filter((_, c) => c !== FREE);
  assert.ok(largestDifference(fixed(condensed), fixed(full)) < 1e-9, `${condensed} for ${full}`);
});

test("a displacement point on boxes moves as the mean plunge of their centres, and leaves the rest free", () => {
  // Every box of the panel; the point at the middle of their centres. A box only plunges along its normal (z): the
  // translations in the plane and the turn about z stay free.
  const text = plateWing({ extra: ["AeroComponent;PANEL;AeroPanels;100",
    displacementPoint("DPANEL", 345, "PANEL", [CHORD / 2, SPAN / 2, 0])] });
  const { displacements, plunge } = withRun(text, (run, model) => {
    const transfer = model.aeroTransfer();
    try {
      const motion = transfer.boxMotion(nodalValues(run, "displacements", Array.from(transfer.nodeIds)));
      assert.deepEqual(Array.from(transfer.boxIds), Array.from(run.aeroelastic.boxIds));
      return { displacements: Array.from(run.aeroelastic.subcases[0].monitorDisplacements[0].displacements),
        plunge: Array.from(motion.plunge) };
    } finally { transfer.delete(); }
  });
  assert.ok(largestOf(plunge) > 0);
  assert.ok(Math.abs(displacements[2] - meanOf(plunge)) <= FIT * largestOf(plunge), `${displacements[2]}`);
  assert.ok([0, 1, 5].every((c) => Number.isNaN(displacements[c])), `${displacements}`);
  assert.ok([3, 4].every((c) => Number.isFinite(displacements[c])), `${displacements}`);
});

const INERTIAL = 2; // the inertial contribution among those of a monitor point
const ABOUT_HINGE = 4; // the moment about the y axis of the hinge system

test("the structure of a control surface has a hinge moment point of its own with its inertia, which the hinge moment takes away", () => {
  // The wing on its vertical slide, the flap deflected: the acceleration that balances the lift is free. The trailing
  // edge grid points are the structure of the flap; a monitor point on them at the hinge, in the hinge system.
  const flapNodes = Array.from({ length: SPAN_CELLS + 1 }, (_, j) => nodeOf(CHORD_CELLS, j));
  const sliding = (extra) => plateWing({ trim: ["Flap", DEFLECTION], extra: [...HINGES,
    `AeroBoxList;26;${TRAILING.join(";")}`, "AeroControlSurface;80;Flap;7;26", "AeroRigidTrimVariable;71;RigidAccelZ",
    "FreeBodySupport;1;3", `IdListSet1;61;${flapNodes.join(";")}`, "AeroComponent;FLAPS;IdListSet1;61",
    "MonitorIntegratedLoad1;MFLAP;the flap structure;5;FLAPS;7;0.;0.;0.", ...extra] })
    .replace(/SinglePointConstrList;1;123456;/, "SinglePointConstrList;1;12456;");
  const loadsOf = (run, name, isAerodynamic = false) => {
    const index = run.aeroelastic.monitorPoints.findIndex((point) => point.name === name &&
      point.isAerodynamic === isAerodynamic);
    assert.ok(index >= 0, `the monitor point ${name}`);
    return Array.from(run.aeroelastic.subcases[0].monitorLoads[index].loads);
  };
  const withNodes = withRun(sliding(["AeroControlSurfaceNodes;5;Flap;61"]), (r) => r);
  const without = withRun(sliding([]), (r) => r);
  assert.ok(Math.abs(withNodes.aeroelastic.subcases[0].supportAccelerations[0]) > 0);
  // The point of the structure, named after the surface, its component the list: the loads of a point on its grid
  // points at the hinge, inertia included.
  const point = withNodes.aeroelastic.monitorPoints.find((p) => p.name === "Flap" && !p.isAerodynamic);
  assert.equal(point.component, "61");
  assert.equal(point.surfaceComponent, 1);
  const structure = loadsOf(withNodes, "Flap");
  const inertia = structure[6 * INERTIAL + ABOUT_HINGE];
  assert.ok(Math.abs(inertia) > 0);
  assert.ok(largestDifference(structure, loadsOf(withNodes, "MFLAP")) <= 1e-12 * Math.abs(inertia));
  // The point of the boxes has no inertia, with the card or without; the air on the flap is the same.
  const boxes = loadsOf(withNodes, "Flap", true);
  assert.ok(boxes.slice(6 * INERTIAL, 6 * INERTIAL + 6).every((value) => value === 0));
  assert.ok(largestDifference(boxes, loadsOf(without, "Flap", true)) < SAME);
  assert.ok(!without.aeroelastic.monitorPoints.some((p) => p.name === "Flap" && !p.isAerodynamic));
  // The hinge moment of the flap is the air's on its boxes less the inertia's.
  const air = boxes[6 + ABOUT_HINGE];
  assert.ok(Math.abs(withNodes.aeroelastic.subcases[0].hingeMoments[0] - (air - inertia)) <= 1e-9 * Math.abs(inertia));
  assert.ok(Math.abs(without.aeroelastic.subcases[0].hingeMoments[0] - air) <= 1e-9 * Math.abs(air));
  // Its inertial hinge moment derivatives (the fourth and fifth of five per variable, over q·CREFC·CREFS, here q):
  // restrained, that of a unit acceleration for the acceleration alone; unrestrained, that of the acceleration the
  // loads of the flap give the free body for the flap, none for the acceleration.
  const trim = withNodes.aeroelastic.subcases[0];
  const [hinge] = trim.hingeMomentDerivatives;
  const columnsOf = (label) => {
    const x = trim.variables.findIndex((variable) => variable.label === label);
    return Array.from(hinge.perVariable).slice(5 * x, 5 * x + 5);
  };
  const acceleration = columnsOf("RigidAccelZ");
  assert.ok(Math.abs(acceleration[3] * trim.dynamicPressure * trim.supportAccelerations[0] - inertia) <=
    1e-9 * Math.abs(inertia), `${acceleration}`);
  assert.equal(acceleration[4], 0);
  const flap = columnsOf("Flap");
  assert.equal(flap[3], 0);
  assert.ok(Math.abs(flap[4]) > 0, `${flap}`);
  const [plainHinge] = without.aeroelastic.subcases[0].hingeMomentDerivatives;
  assert.ok(Array.from(plainHinge.perVariable).every((value, i) => i % 5 < 3 || value === 0));
});

// Cn and Cm of strip s of a MonitorChordNormalCoeffs: Σ F/(q·A) and Σ (F·(x_m − x_c) + M)/(q·A·c) of the box loads of
// the results at the centres of the boxes (the boxes of the plate are flat, along the flow).
function stripCoefficients(run, strip, fraction) {
  const trim = run.aeroelastic.subcases[0];
  const boxIds = Array.from(run.aeroelastic.boxIds);
  const leading = strip.leadingEdge[0];
  const momentPoint = leading + fraction * strip.chord;
  let force = 0;
  let moment = 0;
  for (const id of strip.boxIds) {
    const j = boxIds.indexOf(id);
    const position = j % BOXES_A_STRIP; // its place along the chord, in the single panel
    const centre = leading + (position + 0.5) * strip.chord / BOXES_A_STRIP;
    force += trim.boxForces[j];
    moment += trim.boxForces[j] * (momentPoint - centre) + trim.boxMoments[j];
  }
  const scale = trim.dynamicPressure * strip.area;
  return [force / scale, moment / (scale * strip.chord)];
}

test("the strip coefficients of a panel are those of its box loads, and their lift is the panel's", () => {
  const run = withRun(plateWing({ extra: ["MonitorChordNormalCoeffs;QUARTER;at a quarter of the chord;;100",
    "MonitorChordNormalCoeffs;HALF;at half the chord;0.5;All"] }), (r) => r);
  const [trim] = run.aeroelastic.subcases;
  const [quarter, half] = run.aeroelastic.chordStrips;
  assert.deepEqual([quarter.name, quarter.momentChordFraction, half.momentChordFraction], ["QUARTER", 0.25, 0.5]);
  // A strip of the panel at each of its four span stations, its boxes from the leading edge.
  assert.deepEqual(quarter.strips.map((strip) => Array.from(strip.boxIds)),
    [0, 1, 2, 3].map((s) => [0, 1, 2, 3].map((c) => boxOf(s, c))));
  for (const strip of quarter.strips) {
    assert.ok(Math.abs(strip.chord - CHORD) < 1e-12 && Math.abs(strip.area - CHORD * SPAN / 4) < 1e-12);
    assert.ok(Math.abs(strip.leadingEdge[0]) < 1e-12);
  }
  const [quarterValues, halfValues] = trim.chordCoefficients;
  quarter.strips.forEach((strip, s) => {
    const [cn, cm] = stripCoefficients(run, strip, 0.25);
    const computed = quarterValues.elasticRestrained.subarray(2 * s, 2 * s + 2);
    assert.ok(Math.abs(computed[0] - cn) < 1e-12 * Math.abs(cn) && Math.abs(computed[1] - cm) < 1e-12 * Math.abs(cn),
      `strip ${s}: ${computed} for ${[cn, cm]}`);
    // A quarter of the chord further aft, the moment grows by a quarter of the normal force.
    const atHalf = halfValues.elasticRestrained.subarray(2 * s, 2 * s + 2);
    assert.ok(Math.abs(atHalf[0] - cn) < 1e-12 * Math.abs(cn));
    assert.ok(Math.abs(atHalf[1] - (computed[1] + 0.25 * cn)) < 1e-12 * Math.abs(cn));
  });
  // The strips carry the lift of the panel: the trimmed one, and the rigid one of the vehicle point on the boxes.
  const liftOf = (values) => quarter.strips.reduce((sum, strip, s) => sum + values[2 * s] * trim.dynamicPressure *
    strip.area, 0);
  const lift = trim.boxForces.reduce((sum, force) => sum + force, 0);
  assert.ok(Math.abs(liftOf(quarterValues.elasticRestrained) - lift) < 1e-12 * Math.abs(lift));
  const vehicle = run.aeroelastic.monitorPoints.findIndex((point) => point.pointClass === "vehicleCoefficients" &&
    point.isAerodynamic);
  const rigidLift = trim.monitorLoads[vehicle].loads[2];
  assert.ok(Math.abs(rigidLift) > 0 && Math.abs(rigidLift - lift) > 1e-6 * Math.abs(lift), "the wing is elastic");
  assert.ok(Math.abs(liftOf(quarterValues.rigid) - rigidLift) < 1e-12 * Math.abs(rigidLift));
});

test("a strip of a panel continues in the panel behind it", () => {
  // The panel cut at three quarters of its chord into two panels: the boxes are the same, and so are the strips.
  const whole = withRun(plateWing({ extra: ["MonitorChordNormalCoeffs;STRIPS;every strip;;All"] }), (r) => r);
  const split = withRun(plateWing({ extra: ["MonitorChordNormalCoeffs;STRIPS;every strip;;All"] })
    .replace(/AeroLiftingPanel1;100;[^\n]*/, `AeroLiftingPanel1;100;10;;4;3;;;1;0.;0.;0.;0.75;0.;${SPAN}.;0.;0.75\n` +
      `AeroLiftingPanel1;200;10;;4;1;;;1;0.75;0.;0.;0.25;0.75;${SPAN}.;0.;0.25`)
    .replace("AeroSurfaceSpline1;60;100;100;115;50",
      "AeroSurfaceSpline1;60;100;100;111;50\nAeroSurfaceSpline1;61;200;200;203;50"), (r) => r);
  const [strips] = split.aeroelastic.chordStrips;
  assert.deepEqual(strips.strips.map((strip) => Array.from(strip.boxIds)),
    [0, 1, 2, 3].map((s) => [100 + 3 * s, 101 + 3 * s, 102 + 3 * s, 200 + s]));
  for (const strip of strips.strips)
    assert.ok(Math.abs(strip.chord - CHORD) < 1e-12);
  const [a] = split.aeroelastic.subcases[0].chordCoefficients;
  const [b] = whole.aeroelastic.subcases[0].chordCoefficients;
  assert.ok(largestDifference(a.elasticRestrained, b.elasticRestrained) < SAME);
  assert.ok(largestDifference(a.rigid, b.rigid) < SAME);
});

// --- 9. The loads of a trim on the condensed path --------------------------------------------------------------------

// The cut wing with the spline on its leading and trailing edges alone: the middle grid points are interior to the
// units of its two components. INTERIOR and OTHER_INTERIOR are in the outer one; CUT_SUPPORT is a grid point of the
// cut, on the interface.
const MIDDLE_NODES = WING_NODES.filter((node) => (node - 1) % (CHORD_CELLS + 1) === 1);
const INTERIOR = nodeOf(1, SPAN_CELLS - 1);
const OTHER_INTERIOR = nodeOf(1, SPAN_CELLS);
const CUT_SUPPORT = TWIN + nodeOf(CHORD_CELLS, CUT_ROW);
const onEdgeSpline = (text) => text.replace(`IdListSet1;50;${WING_NODES.join(";")}`,
  `IdListSet1;50;${WING_NODES.filter((node) => !MIDDLE_NODES.includes(node)).join(";")}`);
const edgeSplineWing = (options) => cutWing(onEdgeSpline(plateWing(options)));

// What `read` takes of the run of `text` on the full path and on the condensed path (which condenses units).
function onBothPaths(text, read) {
  const full = withRun(text, read);
  const condensed = withRun(text, (run) => {
    assert.ok(run.condensation.condensedUnits.length > 0, JSON.stringify(run.condensation));
    return read(run);
  }, { condensation: "all" });
  return { full, condensed };
}

const CONDENSED = 1e-9; // the same structure solved as a whole or by its units: the same numbers but for round-off

// The pressures, the displacements and the SPC forces of `nodes` of both runs agree.
function assertSameTrim({ full, condensed }, nodes, label) {
  assert.ok(largestDifference(condensed.aeroelastic.subcases[0].pressures, full.aeroelastic.subcases[0].pressures) <
    CONDENSED, `${label}: pressures`);
  for (const kind of ["displacements", "singlePointConstrForces"])
    assert.ok(largestDifference(nodalValues(condensed, kind, nodes), nodalValues(full, kind, nodes)) < CONDENSED,
      `${label}: ${kind}`);
}

// Applied loads of the subcase (a point load and the weight) and the force vector of a controller, on interior points.
const INTERIOR_LOADS = {
  trim: ["Camber", SETTING], caseLines: ["StaticLoadSelection;9"], extra: [...CONTROLLER,
    `PointForceLoad;9;${INTERIOR};;2.;0.;0.;1.`, "GravityLoad;9;;0.5;0.;0.;-1.",
    `PointForceLoad;8;${OTHER_INTERIOR};;4.;0.;0.;1.`,
    "AeroForceVector;0.3;Asymmetric;Asymmetric;95;Structure;8;;PerDynamicPressure"] };

test("applied loads and force vectors of a trim inside condensed units act as on the full path", () => {
  const runs = onBothPaths(edgeSplineWing(INTERIOR_LOADS), (run) => run);
  assertSameTrim(runs, WING_NODES, "interior loads");
  // The loads move the wing: its pressures are not those of the wing without them.
  const plain = withRun(edgeSplineWing({ trim: ["Camber", SETTING], extra: CONTROLLER }), (run) => run);
  assert.ok(largestDifference(runs.full.aeroelastic.subcases[0].pressures, plain.aeroelastic.subcases[0].pressures) >
    1e-3);
  // The derivatives of the controller hold its force vector.
  const camberOf = (run) => run.aeroelastic.subcases[0].derivatives.find((row) => row.label === "Camber");
  const [full, condensed] = [camberOf(runs.full), camberOf(runs.condensed)];
  assert.ok(largestDifference(condensed.elasticRestrained, full.elasticRestrained) < CONDENSED);
});

test("a point of the cut balances the loads inside a condensed unit not recovered as on the full path", () => {
  // No output but the grid point forces of a grid point of the cut: no unit is recovered, and the force of the outer
  // unit on that point (its row of the unit) holds the condensed loads of its interior.
  const text = edgeSplineWing(INTERIOR_LOADS).replace("DisplacementOutput;All\nSinglePointConstrForceOutput;All\n",
    `SetDefinition;20;${CUT_SUPPORT}\nNodeForceOutput;20\n`);
  const { full, condensed } = onBothPaths(text, (run) => {
    const [table] = run.gridPointForces;
    return Array.from(table.nodeIds, (_, r) => ({ element: table.elementIds[r],
      name: table.names[table.nameIndices[r]], values: Array.from(table.values.slice(6 * r, 6 * r + 6)) }));
  });
  const sumOf = (rows) => rows.reduce((sum, row) => sum.map((value, c) => value + row.values[c]), new Array(6).fill(0));
  const scale = Math.max(...full.flatMap((row) => row.values.map(Math.abs)));
  // The row of the unit is the sum of the rows of its elements on the full path; the springs and the applied load
  // are the same rows; both balance.
  const unitRow = sumOf(condensed.filter((row) => row.name === "condensedUnit"));
  const elementRows = sumOf(full.filter((row) => row.name === "ShellQuad4"));
  assert.ok(Math.abs(elementRows[2]) > 0.1 * scale, "the elements of the unit carry the point");
  for (const [a, b] of [[unitRow, elementRows],
    ...["appliedLoad", "SpringDofInline", "total"].map((name) =>
      [sumOf(condensed.filter((row) => row.name === name)), sumOf(full.filter((row) => row.name === name))])])
    for (let c = 0; c < 6; ++c) assert.ok(Math.abs(a[c] - b[c]) < CONDENSED * scale, `${a} for ${b}`);
});

test("thermal loads and enforced displacements of a trim act on the condensed path as on the full path", () => {
  const RISE = 50;
  const RAISE = 0.01;
  const cases = {
    heated: edgeSplineWing({ caseLines: ["TemperatureSelection;7;TemperatureLoadPart"], extra: [...STRUT, GROUNDED,
      "DefaultTemperatureLoad;7;0.", `NodeTemperatureLoad;7;900;${RISE}.;${TIP_NODE};${RISE}.`] }),
    byLoadSet: edgeSplineWing({ caseLines: ["StaticLoadSelection;9"], extra: [...STRUT,
      "SinglePointConstrList;1;12456;900", `EnforcedMotionConstr;9;900;3;${RAISE}`] }),
    byConstraint: edgeSplineWing({ extra: [...STRUT, "SinglePointConstrList;1;12456;900",
      `SinglePointConstr;1;900;3;${RAISE}`] }),
  };
  for (const [label, text] of Object.entries(cases))
    assertSameTrim(onBothPaths(text, (run) => run), [...WING_NODES, 900], label);
});

test("a rigid strut that grows under the temperature loads a trimmed wing as its foot raised by as much", () => {
  // A rigid bar under the tip, of coefficient EXPANSION, on a rod to the ground.
  const RISE = 1000, strut = [`Node;900;;${CHORD}.;${SPAN}.;-${2 * STRUT_LENGTH}.`,
    `Node;901;;${CHORD}.;${SPAN}.;-${STRUT_LENGTH}.`, "Rod2;500;5;900;901", `RodProp;5;2;${STRUT_AREA}`,
    `IsoMat;2;${STRUT_MODULUS};;0.3`];
  const bar = (tail) => `RigidBar;950;${TIP_NODE};901;123456;;;123456${tail}`;
  const grown = edgeSplineWing({ caseLines: ["TemperatureSelection;7;TemperatureLoadPart"], extra: [...strut, GROUNDED,
    bar(`;${EXPANSION};0.`), "DefaultTemperatureLoad;7;0.", `NodeTemperatureLoad;7;901;${RISE}.;${TIP_NODE};${RISE}.`] });
  const raised = edgeSplineWing({ extra: [...strut, bar(""), "SinglePointConstrList;1;12456;900",
    `SinglePointConstr;1;900;3;${EXPANSION * RISE * STRUT_LENGTH}`] });
  const runs = onBothPaths(grown, (run) => run), reference = withRun(raised, (run) => run);
  assertSameTrim(runs, [...WING_NODES, 900, 901], "grown strut");
  for (const run of [runs.full, runs.condensed]) {
    assert.ok(largestDifference(nodalValues(run, "displacements", WING_NODES),
      nodalValues(reference, "displacements", WING_NODES)) < 1e-8);
    assert.ok(largestDifference(run.aeroelastic.subcases[0].pressures, reference.aeroelastic.subcases[0].pressures) <
      1e-8);
    const [tip, foot] = [TIP_NODE, 901].map((id) => nodalValues(run, "displacements", [id])[2]);
    assert.ok(Math.abs(tip - foot - EXPANSION * RISE * STRUT_LENGTH) < 1e-10, "the strut is longer");
  }
});

test("a force vector beside enforced displacements of the load set is refused on the condensed path, naming it", () => {
  const text = edgeSplineWing({ ...INTERIOR_LOADS, extra: [...INTERIOR_LOADS.extra, ...STRUT,
    "SinglePointConstrList;1;12456;900", "EnforcedMotionConstr;9;900;3;0.01"] });
  assert.throws(() => withRun(text, () => null, { condensation: "all" }),
    /trim-enforced[^\n]*AeroForceVector[^\n]*EnforcedMotionConstr/);
});

// The bound that cuts the wing of one component into two automatic units.
const WING_UNIT_BYTES = 5e3;

test("automatic units cut a trimmed wing, whose loads inside them act as on the full path", () => {
  // The wing of one component cut by the solver (modelFromReader's condensation: "automatic"), whose planner reads
  // the aerodynamic cards as a trim does.
  const text = onEdgeSpline(plateWing(INTERIOR_LOADS));
  const full = withRun(text, (run) => run);
  const condensed = withRun(text, (run, model) => {
    assert.equal(model.condensationUnits().unitCount, 2);
    assert.equal(run.condensation.condensedUnits.length, 2, JSON.stringify(run.condensation));
    return run;
  }, { condensation: "all" }, { condensation: { units: "automatic", maxUnitBytes: WING_UNIT_BYTES } });
  assertSameTrim({ full, condensed }, WING_NODES, "automatic units");
});

// --- 10. A force vector on the aerodynamic mesh ----------------------------------------------------------------------

// The forces of the pressure coefficient VECTOR_PRESSURE on every box at the magnitude 2 of the controller, as a
// column of the k set by box ID (DirectMatrixAeroK), per unit dynamic pressure: on each box the force Δcp·A along its
// normal (component 3) and its moment about the span of the box (component 5, nose up), that of the force at the
// quarter chord of the box, a quarter of the chord of the box ahead of its center.
const VECTOR_PRESSURE = 0.2;
const BOX_AREA = CHORD * SPAN / BOX_COUNT;
const AHEAD = 0.25 * CHORD / BOXES_A_STRIP;
function kSetForces(name) {
  const force = VECTOR_PRESSURE * BOX_AREA;
  const terms = Array.from({ length: BOX_COUNT }, (_, k) => [`${100 + k};3;${force}`, `${100 + k};5;${force * AHEAD}`]);
  return [`DirectMatrixAeroK;${name};0;9;1;0;;1`, `DirectMatrixAeroK;${name};1;1;${terms.flat().join(";;")}`];
}
const ON_MESH = [...CONTROLLER, ...kSetForces("FCAMB"), "AeroForceVector;0.3;Asymmetric;Asymmetric;95;AeroMesh;;FCAMB"];
const AS_PRESSURES = [...CONTROLLER, ...uniformMatrix("PCAMB", VECTOR_PRESSURE),
  "AeroPressureVector;0.3;Asymmetric;Asymmetric;95;PCAMB"];

// The two runs carry the same loads, and the controller the same coefficients; the pressures of the second are those
// of the first plus the pressures of its vector at the setting, which the force vector does not report as pressures.
function assertSameAsPressures(onMesh, asPressures, label) {
  const [a] = onMesh.aeroelastic.subcases;
  const [b] = asPressures.aeroelastic.subcases;
  assert.ok(largestDifference(nodalValues(onMesh, "displacements", WING_NODES),
    nodalValues(asPressures, "displacements", WING_NODES)) < SAME, label);
  for (const field of ["boxForces", "boxMoments", "hingeMoments"])
    assert.ok(largestDifference(a[field], b[field]) < SAME, `${label}: ${field}`);
  assert.equal(a.monitorLoads.length, b.monitorLoads.length);
  for (let point = 0; point < a.monitorLoads.length; ++point)
    assert.ok(largestDifference(a.monitorLoads[point].loads, b.monitorLoads[point].loads) < SAME,
      `${label}: monitor point ${point}`);
  const camberOf = (trim) => trim.derivatives.find((row) => row.label === "Camber");
  const fields = ["rigidUnsplined", "rigidSplined", "elasticRestrained", ...(a.hasUnrestrained ?
    ["elasticUnrestrained", "inertialUnrestrained"] : [])];
  for (const field of fields)
    assert.ok(largestDifference(camberOf(a)[field], camberOf(b)[field]) < SAME, `${label}: Camber ${field}`);
  // Three hinge moment coefficients a variable: rigid, restrained, unrestrained.
  const camber = a.variables.findIndex((variable) => variable.label === "Camber");
  const ofCamber = (hinge) => Array.from(hinge.perVariable).slice(5 * camber, 5 * camber + 5);
  for (let surface = 0; surface < a.hingeMomentDerivatives.length; ++surface)
    assert.ok(largestDifference(ofCamber(a.hingeMomentDerivatives[surface]),
      ofCamber(b.hingeMomentDerivatives[surface])) < SAME, `${label}: hinge derivatives`);
  const given = 0.5 * VECTOR_PRESSURE * SETTING;
  assert.ok(largestDifference(Array.from(a.pressures, (pressure) => pressure + given), b.pressures) < SAME, label);
}

test("a force vector of a controller on the aerodynamic mesh loads the wing as the pressures whose forces it gives",
  () => {
    const trim = ["Flap", DEFLECTION, "Camber", SETTING];
    const extras = [[FLAP, "clamped"], [[...FLAP, ...weighting(() => [FACTOR])], "weighted"]];
    for (const [extra, label] of extras) {
      const onMesh = withRun(plateWing({ trim, extra: [...extra, ...COMPONENTS, ...POINTS, ...ON_MESH] }),
        (run) => run);
      const asPressures = withRun(plateWing({ trim, extra: [...extra, ...COMPONENTS, ...POINTS, ...AS_PRESSURES] }),
        (run) => run);
      assertSameAsPressures(onMesh, asPressures, label);
    }
    // A free body whose acceleration the forces of the vector change, supports and inertia relief included.
    const freeBody = (cards) => plateWing({ trim, extra: [...FLAP, ...cards,
      "FreeBodySupport;1;3", "AeroRigidTrimVariable;71;RigidAccelZ"] })
      .replace(/SinglePointConstrList;1;123456;/, "SinglePointConstrList;1;12456;");
    assertSameAsPressures(withRun(freeBody(ON_MESH), (run) => run), withRun(freeBody(AS_PRESSURES), (run) => run),
      "free body");
  });

test("a force vector on the aerodynamic mesh on a point or a component the k set does not have is refused, naming it",
  () => {
    const cards = (terms) => [...CONTROLLER, "DirectMatrixAeroK;FCAMB;0;9;1;0;;1",
      `DirectMatrixAeroK;FCAMB;1;1;${terms}`, "AeroForceVector;0.3;Asymmetric;Asymmetric;95;AeroMesh;;FCAMB"];
    assert.throws(() => withRun(plateWing({ trim: ["Camber", SETTING], extra: cards("100;4;1.") }), () => null),
      /DirectMatrixAeroK FCAMB[^\n]*component 4/);
    assert.throws(() => withRun(plateWing({ trim: ["Camber", SETTING], extra: cards("999;3;1.") }), () => null),
      /DirectMatrixAeroK FCAMB[^\n]*point 999/);
  });

test("a trim tells a load that the automatic constraint of singular components takes", () => {
  // A rod from the tip, without stiffness across it: a load there is lost, one along it is not.
  const codesOf = (direction) => withRun(plateWing({ caseLines: ["StaticLoadSelection;9"], extra: ["Node;900;;2.;2.;0.",
    `Rod2;900;9;${TIP_NODE};900`, "RodProp;9;1;0.01", `PointForceLoad;9;900;;1.;${direction}`] }),
  (run) => run.diagnostics.map((d) => d.code));
  assert.ok(codesOf("0.;1.;0.").includes("automatic-support-loaded"));
  assert.ok(!codesOf("1.;0.;0.").includes("automatic-support-loaded"));
});
