// The lifting surfaces of a static aeroelastic model above Mach 1: the panels of constant pressure, against the
// results of the linearised supersonic theory (B^2 = M^2 - 1).
//
// - A wing without ends carries the pressure of Ackeret, dcp = 4 alpha / B.
// - A rectangular wing of aspect ratio A, with B A >= 1, has the lift-curve slope (4 / B) (1 - 1 / (2 B A)) and its
//   centre of pressure at (3 B A - 2) / (3 (2 B A - 1)) of the chord: only the tips, inside the Mach cones of their
//   leading corners, lose lift.
// - A delta wing whose leading edges are ahead of the Mach cone of its apex (supersonic leading edges) has the slope
//   4 / B of the wing without ends; with leading edges behind the cone, the slope is 2 pi tan(e) / E(sqrt(1 - m^2)),
//   m = B tan(e), e the half angle of the apex and E the complete elliptic integral of the second kind.
// - What is outside the Mach cones of a surface does not feel it.
import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";

const PRESSURE = 10;
const INCIDENCE = 0.1;
const ROOT_TWO = Math.SQRT2; // the Mach number at which B = 1

const real = (value) => Number.isInteger(value) ? `${value}.` : `${value}`;
const point = (values) => values.map(real).join(";");

function near(actual, expected, tolerance, what) {
  assert.ok(Number.isFinite(actual) && Math.abs(actual - expected) <= tolerance * Math.abs(expected),
    `${what}: ${actual} differs from ${expected}`);
}

// One lifting surface of the deck: the panel `id` (a multiple of 100, of fewer than 100 boxes) from the leading-edge
// point `inner` with the chord `innerChord` to the point `outer` with the chord `outerChord`, cut into `spanBoxes` by
// `chordBoxes` boxes, and the four grid points that carry it, in its plane (`first` is the ID of the first).
function surface({ id, first, inner, innerChord, outer, outerChord, spanBoxes, chordBoxes }) {
  const corners = [inner, [inner[0] + 1, inner[1], inner[2]], [outer[0] + 1, outer[1], outer[2]],
    [inner[0], outer[1], outer[2]]];
  return [...corners.map((corner, k) => `Node;${first + k};;${point(corner)}`),
    `AeroLiftingPanel1;${id};10;;${spanBoxes};${chordBoxes};;;1;${point(inner)};${real(innerChord)};` +
      `${point(outer)};${real(outerChord)}`,
    `IdListSet1;${id};${[0, 1, 2, 3].map((k) => first + k).join(";")}`,
    `AeroSurfaceSpline1;${id + 1};${id};${id};${id + spanBoxes * chordBoxes - 1};${id}`];
}

// The deck of rigid surfaces at an incidence (or a sideslip): everything follows the clamped grid point 10. `machs`
// are the Mach numbers of its subcases, one trim each.
function deckOf({ surfaces, machs = [ROOT_TWO], symmetric = false, variable = "AngleOfAttack", extra = [] }) {
  const followers = surfaces.flatMap((s) => [0, 1, 2, 3].map((k) => s.first + k));
  return ["[executive]", "SolutionSequence;144", "[case]", "SinglePointConstrSelection;1",
    ...machs.flatMap((_, k) => [`SubcaseStart;${k + 1}`, `TrimSelection;${k + 5}`]), "[model]", "Node;10;;0.;0.;0.",
    `RigidBodyStar;90;10;123456;${followers.join(";")}`, "SinglePointConstrList;1;123456;10",
    `AeroStaticParams;;;1.;1.;1.${symmetric ? ";1" : ""}`, "AeroLiftingPanelProp1;10", ...surfaces.flatMap(surface),
    `AeroRigidTrimVariable;70;${variable}`,
    ...machs.map((mach, k) => `AeroTrim;${k + 5};${real(mach)};${PRESSURE}.;${variable};${INCIDENCE}`), ...extra,
    ""].join("\n");
}

function withModel(text, body) {
  const name = `/work/supersonic-${withModel.count = (withModel.count ?? 0) + 1}.oos`;
  oor.writeFile(name, text);
  const deck = oor.readModel(name);
  let model;
  try {
    model = solver.modelFromReader(oor, deck);
    return body(model);
  } finally { model?.delete(); deck.delete(); }
}

// The forces of the boxes of a run of `deckOf`, by box ID, with the sum over the boxes of the panel `id`.
function forcesOf(options, settings = {}) {
  return withModel(deckOf(options), (model) => {
    const run = solver.run(model, "aeroelastic", settings);
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    const ids = Array.from(run.aeroelastic.boxIds);
    const forces = Array.from(run.aeroelastic.subcases[0].boxForces);
    const ofPanel = (id) => ids.map((boxId, place) => [boxId, forces[place]])
      .filter(([boxId]) => boxId >= id && boxId < id + 100);
    return { run, forceOf: (id) => forces[ids.indexOf(id)],
      liftOf: (id) => ofPanel(id).reduce((sum, [, force]) => sum + force, 0), boxesOf: ofPanel };
  });
}

// The half wing of a planform symmetric about the xz plane: from the root chord on the x axis to the tip.
function halfWing({ halfSpan, rootChord, tipChord, tipX, boxes }) {
  return { id: 100, first: 1, inner: [0, 0, 0], innerChord: rootChord, outer: [tipX, halfSpan, 0],
    outerChord: tipChord, spanBoxes: boxes, chordBoxes: boxes };
}

test("a wing without ends carries the pressure of Ackeret, 4 alpha / B, on every box", () => {
  // A span of 400 chords: the Mach cones of the tips reach no control point. Mach 2 and Mach 1.2.
  for (const mach of [2, 1.2]) {
    const wing = { id: 100, first: 1, inner: [0, -200, 0], innerChord: 1, outer: [0, 200, 0], outerChord: 1,
      spanBoxes: 4, chordBoxes: 3 };
    const { boxesOf } = forcesOf({ surfaces: [wing], machs: [mach] });
    const expected = PRESSURE * (4 * INCIDENCE / Math.sqrt(mach * mach - 1)) * (100 / 3);
    const boxes = boxesOf(100);
    assert.equal(boxes.length, 12);
    for (const [id, force] of boxes) near(force, expected, 1e-12, `box ${id} at Mach ${mach}`);
  }
});

test("a rectangular wing loses at its tips what the theory says, and its centre of pressure moves forward", () => {
  // Aspect ratio 2 at B = 1: the slope is 3, the centre of pressure at 4 / 9 of the chord. Half the wing, 8 by 8.
  const BOXES = 8;
  const wing = halfWing({ halfSpan: 1, rootChord: 1, tipChord: 1, tipX: 0, boxes: BOXES });
  const { liftOf, boxesOf } = forcesOf({ surfaces: [wing], symmetric: true });
  const slope = liftOf(100) / (PRESSURE * INCIDENCE * 1);
  // The boxes of a strip follow each other along the chord: box 100 + strip * 8 + k has its center at (k + 1/2) / 8.
  const moment = boxesOf(100).reduce((sum, [id, force]) => sum + force * (((id - 100) % BOXES) + 0.5) / BOXES, 0);
  const centre = moment / liftOf(100);
  near(slope, 3, 0.02, "the lift-curve slope against the theory");
  near(centre, 4 / 9, 0.01, "the centre of pressure against the theory");
  // The values of this mesh, as measured (the guide gives them).
  near(slope, 3.051, 5e-4, "the lift-curve slope of the 8 by 8 mesh");
  near(centre, 0.4465, 5e-4, "the centre of pressure of the 8 by 8 mesh");
});

test("a delta wing with supersonic leading edges lifts as the wing without ends", () => {
  // The half span is twice the root chord: B tan(e) = 2 at B = 1. The slope is 4 / B on the area of the half wing, 1.
  const wing = halfWing({ halfSpan: 2, rootChord: 1, tipChord: 0, tipX: 1, boxes: 8 });
  const slope = forcesOf({ surfaces: [wing], symmetric: true }).liftOf(100) / (PRESSURE * INCIDENCE * 1);
  near(slope, 4, 0.025, "the lift-curve slope of the delta wing");
});

test("a delta wing with subsonic leading edges comes to its slope from above, slowly", () => {
  // The half span is half the root chord: B tan(e) = 0.5. The slope is 2 pi tan(e) / E(sqrt(0.75)) = 2.594 on the
  // area of the half wing, 0.25. The pressure is infinite along such a leading edge: boxes of constant pressure
  // follow it poorly, and the slope of an 8 by 8 mesh is some 10 % above.
  const EXACT = 2.594;
  const wing = halfWing({ halfSpan: 0.5, rootChord: 1, tipChord: 0, tipX: 1, boxes: 8 });
  const slope = forcesOf({ surfaces: [wing], symmetric: true }).liftOf(100) / (PRESSURE * INCIDENCE * 0.25);
  assert.ok(slope > EXACT && slope < 1.12 * EXACT, `${slope} for ${EXACT}`);
});

test("the half model of a symmetric wing carries the loads of half the wing", () => {
  const right = { id: 100, first: 1, inner: [0, 0, 0], innerChord: 1, outer: [0.6, 1, 0], outerChord: 0.5,
    spanBoxes: 4, chordBoxes: 4 };
  const left = { id: 200, first: 5, inner: [0.6, -1, 0], innerChord: 0.5, outer: [0, 0, 0], outerChord: 1,
    spanBoxes: 4, chordBoxes: 4 };
  const whole = forcesOf({ surfaces: [right, left] });
  const half = forcesOf({ surfaces: [right], symmetric: true });
  assert.ok(half.liftOf(100) > 0);
  near(whole.liftOf(100), half.liftOf(100), 1e-12, "the right wing of the whole model");
  near(whole.liftOf(200), half.liftOf(100), 1e-12, "the left wing of the whole model");
  for (const [id, force] of half.boxesOf(100)) near(whole.forceOf(id), force, 1e-11, `box ${id}`);
});

test("a fin in a sideslip carries what the same surface carries as a wing at an incidence", () => {
  const wing = { id: 100, first: 1, inner: [0, 0.5, 0], innerChord: 1, outer: [0.4, 1.5, 0], outerChord: 0.6,
    spanBoxes: 3, chordBoxes: 3 };
  const fin = { ...wing, inner: [0, 0, 0.5], outer: [0.4, 0, 1.5] };
  const asWing = forcesOf({ surfaces: [wing] });
  const asFin = forcesOf({ surfaces: [fin], variable: "SideSlip" });
  assert.ok(asWing.liftOf(100) > 0);
  for (const [id, force] of asWing.boxesOf(100))
    near(Math.abs(asFin.forceOf(id)), Math.abs(force), 1e-12, `box ${id}`);
});

test("a wing outside the Mach cones of another does not feel it, a wing inside does", () => {
  // Two wings of chord 1, one above the other. At B = 1 the upper one is reached at the distance of its height
  // behind the leading edge of the lower one: at a height of 3 chords, no control point is.
  const lower = { id: 100, first: 1, inner: [0, 0, 0], innerChord: 1, outer: [0, 2, 0], outerChord: 1,
    spanBoxes: 4, chordBoxes: 4 };
  const upperAt = (height) => ({ ...lower, id: 200, first: 5, inner: [0, 0, height], outer: [0, 2, height] });
  const alone = forcesOf({ surfaces: [lower] }).liftOf(100);
  const far = forcesOf({ surfaces: [lower, upperAt(3)] });
  near(far.liftOf(100), alone, 1e-12, "the lower wing, out of reach");
  near(far.liftOf(200), alone, 1e-12, "the upper wing, out of reach");
  // At a height of 0.3 chord the rear of each wing is in the field of the other: the pressure the lower wing sends
  // up pushes on the lower face of the upper wing, whose suction pulls on the upper face of the lower wing.
  const close = forcesOf({ surfaces: [lower, upperAt(0.3)] });
  assert.ok(Math.abs(close.liftOf(100) / alone - 1) > 0.01, `${close.liftOf(100)} beside ${alone}`);
  assert.ok(Math.abs(close.liftOf(200) / alone - 1) > 0.01, `${close.liftOf(200)} beside ${alone}`);
});

test("a run takes the Mach numbers of one regime, and the subcases setting separates them", () => {
  const wing = { id: 100, first: 1, inner: [0, 0, 0], innerChord: 1, outer: [0, 2, 0], outerChord: 1,
    spanBoxes: 4, chordBoxes: 4 };
  const mixed = deckOf({ surfaces: [wing], machs: [0.5, 1.5] });
  withModel(mixed, (model) => {
    assert.throws(() => solver.run(model, "aeroelastic"), /Mach numbers below 1 and above[^\n]*separate runs/);
    const subsonic = solver.run(model, "aeroelastic", { subcases: [1] });
    const supersonic = solver.run(model, "aeroelastic", { subcases: [2] });
    assert.equal(subsonic.aeroelastic.subcases[0].mach, 0.5);
    assert.equal(supersonic.aeroelastic.subcases[0].mach, 1.5);
    const lift = (run) => Array.from(run.aeroelastic.subcases[0].boxForces).reduce((sum, force) => sum + force, 0);
    assert.ok(lift(subsonic) > 0 && lift(supersonic) > 0 && lift(subsonic) !== lift(supersonic));
  });
  // Mach 1 has no linearised flow: O_o_Model refuses the card, and the run the model that has lost it.
  withModel(deckOf({ surfaces: [wing], machs: [1] }), (model) => {
    assert.throws(() => solver.run(model, "aeroelastic"), /1 record of the model file was not read as a card/);
  });
});

test("the slender bodies of a model are refused above Mach 1", () => {
  const wing = { id: 100, first: 1, inner: [0, 2, 0], innerChord: 1, outer: [0, 3, 0], outerChord: 1,
    spanBoxes: 2, chordBoxes: 2 };
  const body = ["AeroBodyProp2;300;ZDirection;1.;1.;302", "AeroBody2;3001;300;;4;1;;;1;-2.;0.;0.;4.",
    "AeroFactorList;302;0.;0.5;0.5;0.5;0.5", "Node;21;;-2.;0.;0.", "Node;22;;0.;0.;0.5", "Node;23;;2.;0.;0.",
    "RigidBodyStar;91;10;123456;21;22;23", "IdListSet1;51;21;22;23",
    "AeroBeamSpline2;61;3001;3001;3004;51;0.;1.;;-1.;-1."];
  withModel(deckOf({ surfaces: [wing], machs: [1.5], extra: body }), (model) => {
    assert.throws(() => solver.run(model, "aeroelastic"), /AeroBody2 3001[^\n]*subsonic flow only/);
  });
  withModel(deckOf({ surfaces: [wing], machs: [0.5], extra: body }), (model) => {
    const run = solver.run(model, "aeroelastic");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
  });
});
