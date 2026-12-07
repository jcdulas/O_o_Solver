// The slender bodies of a static aeroelastic model above Mach 1 (AeroBody2 beside the panels of constant pressure).
//
// - The forces of the slender body theory do not depend on the Mach number: a body alone has the forces it has
//   below Mach 1, and a body carries the lift of the images of the boxes of its wings (Lennertz).
// - A body acts behind its Mach cones only; far behind its nose a long cylinder at an incidence raises the flow at the
//   distance y by alpha a^2 / y^2, as below Mach 1.
// - Two rectangular wings on a long cylinder, all at the same incidence, against the linearised supersonic flow
//   itself: the reference figures below were computed outside this repository by marching the wave equation of the
//   plane across the stream (x / B is its time) about the cylinder.
import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";

const PRESSURE = 10;
const INCIDENCE = 0.1;
const ROOT_TWO = Math.SQRT2; // the Mach number at which B = 1
const FIRST_ELEMENT = 3001;

const real = (value) => Number.isInteger(value) ? `${value}.` : `${value}`;

function runOfDeck(name, lines, body) {
  oor.writeFile(name, lines.join("\n"));
  const deck = oor.readModel(name);
  let model;
  try {
    model = solver.modelFromReader(oor, deck);
    const run = solver.run(model, "aeroelastic");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    return body(run);
  } finally { model?.delete(); deck.delete(); }
}

// A small wing of two by two boxes from y = `inner` to `inner` + 0.5 at x = 0, and a body of eight elements on the
// x axis from `nose` over `length`, with the half-widths of `halfWidths` at the ends of its elements and no
// interference tube. Everything follows the clamped grid point 10.
const ELEMENTS = 8;

function smallWingRunOf({ halfWidths, nose, length, inner = 5, mach, withBody = true }) {
  const name = `/work/supersonic-bodies-small-${smallWingRunOf.count = (smallWingRunOf.count ?? 0) + 1}.oos`;
  const body = withBody ? ["AeroBodyProp2;300;ZDirection;1.;1.;302",
    `AeroBody2;${FIRST_ELEMENT};300;;${ELEMENTS};1;;;1;${real(nose)};0.;0.;${real(length)}`,
    `AeroFactorList;302;${halfWidths.map(real).join(";")}`, "IdListSet1;51;21;22;23",
    `AeroBeamSpline2;61;${FIRST_ELEMENT};${FIRST_ELEMENT};${FIRST_ELEMENT + ELEMENTS - 1};51;0.;1.;;-1.;-1.`] : [];
  return runOfDeck(name, ["[executive]", "SolutionSequence;144", "[case]", "SinglePointConstrSelection;1",
    "SubcaseStart;1", "TrimSelection;5", "[model]", `Node;1;;0.;${real(inner)};0.`, `Node;2;;0.5;${real(inner)};0.`,
    `Node;3;;0.5;${real(inner + 0.5)};0.`, `Node;4;;0.;${real(inner + 0.5)};0.`, "Node;10;;0.;0.;0.",
    `Node;21;;${real(nose)};0.;0.`, "Node;22;;0.;0.;0.5", `Node;23;;${real(nose + length)};0.;0.`,
    "RigidBodyStar;90;10;123456;1;2;3;4;21;22;23", "SinglePointConstrList;1;123456;10", "AeroStaticParams;;;1.;1.;1.",
    "AeroLiftingPanelProp1;10",
    `AeroLiftingPanel1;100;10;;2;2;;;1;0.;${real(inner)};0.;0.5;0.;${real(inner + 0.5)};0.;0.5`,
    "IdListSet1;50;1;2;3;4", "AeroSurfaceSpline1;60;100;100;103;50", "AeroRigidTrimVariable;70;AngleOfAttack",
    `AeroTrim;5;${real(mach)};${PRESSURE}.;AngleOfAttack;${INCIDENCE}`, ...body, ""], (run) => {
    const ids = Array.from(run.aeroelastic.boxIds);
    const forces = Array.from(run.aeroelastic.subcases[0].boxForces);
    return { forceOf: (id) => forces[ids.indexOf(id)],
      wingLift: [100, 101, 102, 103].reduce((sum, id) => sum + forces[ids.indexOf(id)], 0) };
  });
}

test("a body alone has above Mach 1 the forces of the slender body theory, and leaves alone what is ahead of its cone",
  () => {
    // A nose that grows to a cylinder of radius 1, cut at its base. At Mach 1.5 the Mach cone of the nose, at
    // x = -2, reaches the wing, at y = 5, 5.6 behind the nose: behind the wing.
    const halfWidths = [0, 0.4, 0.7, 0.9, 1, 1, 1, 1, 1];
    const shape = { halfWidths, nose: -2, length: 4, mach: 1.5 };
    const { forceOf, wingLift } = smallWingRunOf(shape);
    for (let element = 0; element < ELEMENTS; ++element) {
      const expected = 2 * Math.PI * PRESSURE * INCIDENCE * (halfWidths[element + 1] ** 2 - halfWidths[element] ** 2);
      const force = forceOf(FIRST_ELEMENT + element);
      assert.ok(Math.abs(force - expected) < 1e-12 * 2 * Math.PI, `element ${element}: ${force} for ${expected}`);
    }
    const alone = smallWingRunOf({ ...shape, withBody: false }).wingLift;
    assert.ok(alone > 0);
    assert.equal(wingLift, alone);
  });

test("far behind its nose, a long cylinder raises the flow by alpha a^2 / y^2 above Mach 1 as below", () => {
  // A cylinder of radius 1 from far ahead to far behind the wing, which spans y from 5 to 5.5.
  const cylinder = { halfWidths: Array(ELEMENTS + 1).fill(1), nose: -200, length: 400, mach: ROOT_TWO };
  const beside = smallWingRunOf(cylinder).wingLift;
  const alone = smallWingRunOf({ ...cylinder, withBody: false }).wingLift;
  // The mean of 1 / y^2 over the span of the wing is 1 / (5 x 5.5). The rise is not uniform over the wing, so the
  // lift follows its mean to a few thousandths.
  const expected = 1 + 1 / (5 * 5.5);
  assert.ok(Math.abs(beside / alone - expected) < 3e-3, `${beside / alone} for ${expected}`);
});

// Two rectangular wings of chord 2 and span 2 from y = `inner` (and its mirror, or the half model with `symmetric`)
// beside a cylinder of half-width 1 on the x axis from x = -200 to 200, with `boxes` by `boxes` boxes a wing. The
// body has slender elements between `SLENDER_STATIONS` and interference elements half a radius long from four radii
// ahead of the wings to eighteen behind them, read at 24 angles. One subcase for each Mach number of `machs`.
const CHORD = 2;
const SPAN = 2;
const NOSE = -200;
const LENGTH = 400;
const SLENDER_STATIONS = [-200, -50, -20, -10, -6, -4, -3, -2, -1, 0, 1, 2, 3, 4, 6, 8, 10, 12, 16, 20, 30, 50, 200];
const SLENDER_ELEMENTS = SLENDER_STATIONS.length - 1;
const TUBE_STEP = 0.5;
const TUBE_STATIONS = [-200, -50, -20, -10, -6, ...Array.from({ length: 49 }, (_, k) => -4 + TUBE_STEP * k), 30, 50,
  200];
const TUBE_ANGLES = Array.from({ length: 24 }, (_, k) => 7.5 + 15 * k);
const RIGHT = 1000;
const LEFT = 5000;

function wingBodyRunOf({ inner, boxes, machs = [ROOT_TWO], symmetric = false, aspectRatio = 1, withBody = true }) {
  const name = `/work/supersonic-bodies-${wingBodyRunOf.count = (wingBodyRunOf.count ?? 0) + 1}.oos`;
  const wing = (id, first, side) => [
    `Node;${first};;0.;${real(side * inner)};0.`, `Node;${first + 1};;${CHORD}.;${real(side * inner)};0.`,
    `Node;${first + 2};;${CHORD}.;${real(side * (inner + SPAN))};0.`,
    `Node;${first + 3};;0.;${real(side * (inner + SPAN))};0.`,
    `AeroLiftingPanel1;${id};10;;${boxes};${boxes};;;1;0.;${real(side > 0 ? inner : -inner - SPAN)};0.;${CHORD}.;` +
      `0.;${real(side > 0 ? inner + SPAN : -inner)};0.;${CHORD}.`,
    `IdListSet1;${id};${first};${first + 1};${first + 2};${first + 3}`,
    `AeroSurfaceSpline1;${id + 1};${id};${id};${id + boxes * boxes - 1};${id}`];
  const fractions = (stations) => stations.map((x) => real((x - NOSE) / LENGTH)).join(";");
  const body = withBody ? [
    `AeroBodyProp2;300;ZDirection;1.;${real(aspectRatio)};;;303;;1;${TUBE_STATIONS.length - 1}`,
    `AeroBody2;${FIRST_ELEMENT};300;;;;305;304;1;${NOSE}.;0.;0.;${LENGTH}.`,
    `AeroFactorList;303;${TUBE_ANGLES.join(";")}`, `AeroFactorList;304;${fractions(TUBE_STATIONS)}`,
    `AeroFactorList;305;${fractions(SLENDER_STATIONS)}`, "IdListSet1;51;21;22;23",
    `AeroBeamSpline2;61;${FIRST_ELEMENT};${FIRST_ELEMENT};${FIRST_ELEMENT + SLENDER_ELEMENTS - 1};51;0.;1.;;-1.;-1.`,
  ] : [];
  return runOfDeck(name, ["[executive]", "SolutionSequence;144", "[case]", "SinglePointConstrSelection;1",
    ...machs.flatMap((_, k) => [`SubcaseStart;${k + 1}`, `TrimSelection;${k + 5}`]), "[model]", "Node;10;;0.;0.;0.",
    `Node;21;;${NOSE}.;0.;0.`, "Node;22;;0.;0.;0.5", `Node;23;;${NOSE + LENGTH}.;0.;0.`,
    `RigidBodyStar;90;10;123456;1;2;3;4;${symmetric ? "" : "5;6;7;8;"}21;22;23`, "SinglePointConstrList;1;123456;10",
    `AeroStaticParams;;;1.;1.;1.${symmetric ? ";1" : ""}`, "AeroLiftingPanelProp1;10", ...wing(RIGHT, 1, 1),
    ...(symmetric ? [] : wing(LEFT, 5, -1)), "AeroRigidTrimVariable;70;AngleOfAttack",
    ...machs.map((mach, k) => `AeroTrim;${k + 5};${real(mach)};${PRESSURE}.;AngleOfAttack;${INCIDENCE}`), ...body,
    ""], (run) => {
    const ids = Array.from(run.aeroelastic.boxIds);
    return run.aeroelastic.subcases.map((subcase) => {
      const forces = Array.from(subcase.boxForces);
      const sumOf = (first, count) => ids.reduce((sum, id, place) =>
        sum + (id >= first && id < first + count ? forces[place] : 0), 0);
      return { forces, forceOf: (id) => forces[ids.indexOf(id)], rightLift: sumOf(RIGHT, boxes * boxes),
        leftLift: sumOf(LEFT, boxes * boxes), bodyLift: sumOf(FIRST_ELEMENT, SLENDER_ELEMENTS) };
    });
  });
}

// The lift a wing of `wingBodyRunOf` gives its body through the images of its boxes: the lift of a box between y1
// and y2 times (e(y1) - e(y2)) / (y2 - y1), e the point of the force on the image of a side at the distance y from
// the axis of an ellipse of half-width a = 1 and half-height b, a (a + b) / (y + sqrt(y^2 - a^2 + b^2)); for a
// circle, a^2 / (y1 y2) of the lift of the box (Lennertz).
function carriedBy(result, { inner, boxes, aspectRatio = 1 }) {
  const forcePointOf = (y) => (1 + aspectRatio) / (y + Math.sqrt(y * y - 1 + aspectRatio * aspectRatio));
  let carried = 0;
  for (let strip = 0; strip < boxes; ++strip) {
    const y1 = inner + SPAN * strip / boxes;
    const y2 = inner + SPAN * (strip + 1) / boxes;
    for (let k = 0; k < boxes; ++k)
      carried += result.forceOf(RIGHT + strip * boxes + k) * (forcePointOf(y1) - forcePointOf(y2)) / (y2 - y1);
  }
  return carried;
}

// The lift over the dynamic pressure and the incidence of the two wings and of the body in the linearised flow at
// Mach sqrt(2), by the distance of the wings from the axis (the reference of the head of this file).
const REFERENCE = [{ inner: 1, wings: 30.483, body: 11.702, wingsWithin: 0.04, bodyWithin: 0.025 },
  { inner: 1.5, wings: 18.967, body: 3.495, wingsWithin: 0.05, bodyWithin: 0.065 }];

for (const { inner, wings, body, wingsWithin, bodyWithin } of REFERENCE) {
  test(`two wings from y = ${inner} on a cylinder at Mach sqrt(2) lift as in the linearised flow about them`, () => {
    // 16 by 16 boxes a wing: the panels alone give the wings alone 2.9 % too much lift (16.47 for 16). Measured:
    // 31.43 and 11.87 for the wings from the tube, 19.70 and 3.68 from 1.5.
    const boxes = 16;
    const [result] = wingBodyRunOf({ inner, boxes });
    const scale = 1 / (PRESSURE * INCIDENCE);
    const wingLift = (result.rightLift + result.leftLift) * scale;
    assert.ok(Math.abs(wingLift / wings - 1) < wingsWithin, `wings: ${wingLift} for ${wings}`);
    const bodyLift = result.bodyLift * scale;
    assert.ok(Math.abs(bodyLift / body - 1) < bodyWithin, `body: ${bodyLift} for ${body}`);
    assert.ok(Math.abs(result.rightLift - result.leftLift) < 1e-9 * result.rightLift, "the two wings lift alike");
    // The cylinder has no lift of its own: what it carries is what the images of the boxes of the two wings give it,
    // as below Mach 1.
    const carried = 2 * carriedBy(result, { inner, boxes });
    assert.ok(Math.abs(result.bodyLift - carried) < 1e-11 * result.rightLift, `${result.bodyLift} for ${carried}`);
  });
}

test("the half model of two wings on a body above Mach 1 carries the loads of half the model", () => {
  const options = { inner: 1.25, boxes: 6 };
  const [whole] = wingBodyRunOf(options);
  const [half] = wingBodyRunOf({ ...options, symmetric: true });
  for (let box = 0; box < options.boxes ** 2; ++box)
    assert.ok(Math.abs(half.forceOf(RIGHT + box) - whole.forceOf(RIGHT + box)) < 1e-9 * whole.rightLift, `box ${box}`);
  assert.ok(Math.abs(half.bodyLift - 0.5 * whole.bodyLift) < 1e-9 * whole.rightLift,
    `${half.bodyLift} for half of ${whole.bodyLift}`);
});

test("a run with a body and subcases below and above Mach 1 gives each the results of its own run", () => {
  const options = { inner: 1.25, boxes: 4 };
  const machs = [0.5, ROOT_TWO, 2];
  const together = wingBodyRunOf({ ...options, machs });
  const lifts = [];
  machs.forEach((mach, k) => {
    const [alone] = wingBodyRunOf({ ...options, machs: [mach] });
    assert.equal(together[k].forces.length, alone.forces.length);
    for (let place = 0; place < alone.forces.length; ++place)
      assert.ok(Math.abs(together[k].forces[place] - alone.forces[place]) < 1e-12 * Math.abs(alone.rightLift),
        `Mach ${mach}, box at ${place}`);
    lifts.push(alone.rightLift);
  });
  assert.equal(new Set(lifts).size, machs.length, "the three Mach numbers give three lifts");
});

test("above Mach 1, a tube whose section is nearly a circle gives the results of the circle", () => {
  const options = { inner: 1.25, boxes: 4 };
  const [circle] = wingBodyRunOf(options);
  const [nearly] = wingBodyRunOf({ ...options, aspectRatio: 1 + 1e-7 });
  for (let place = 0; place < circle.forces.length; ++place)
    assert.ok(Math.abs(nearly.forces[place] - circle.forces[place]) < 1e-6 * circle.rightLift, `box at ${place}`);
});

for (const aspectRatio of [0.5, 2]) {
  test(`above Mach 1, wings give a body of aspect ratio ${aspectRatio} the lift of their images in its ellipse`, () => {
    const options = { inner: 1.5, boxes: 4, aspectRatio };
    const [result] = wingBodyRunOf(options);
    const [alone] = wingBodyRunOf({ ...options, withBody: false });
    const carried = 2 * carriedBy(result, options);
    assert.ok(Math.abs(result.bodyLift - carried) < 1e-11 * result.rightLift, `${result.bodyLift} for ${carried}`);
    // The body raises the flow at the wings: measured, 1.156 times the lift of the wings alone beside the flat
    // section and 1.212 beside the tall one.
    const ratio = result.rightLift / alone.rightLift;
    assert.ok(ratio > 1.05 && ratio < 1.35, `${ratio}`);
  });
}
