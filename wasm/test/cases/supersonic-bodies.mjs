// The slender bodies of a static aeroelastic model above Mach 1 (AeroBody2 beside the panels of constant pressure).
//
// - The forces of the slender body theory do not depend on the Mach number: a body alone has the forces it has
//   below Mach 1. The lift the wings give a body comes along it by the pressure on its tube, and far behind it is
//   the lift of the images of the boxes (Lennertz).
// - A body acts behind its Mach cones only; far behind its nose a long cylinder at an incidence raises the flow at the
//   distance y by alpha a^2 / y^2, as below Mach 1.
// - Two wings on a long cylinder, all at the same incidence, against the linearised supersonic flow itself: the
//   reference figures below were computed outside this repository by marching the wave equation of the plane across
//   the stream (x / B is its time) about the cylinder, of circular or elliptic section, with rectangular wings or
//   tapered and swept ones.
// - The lift of the body comes along it as in the linearised flow; an interference element ahead of the Mach cones of
//   the wings carries nothing.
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

// Two wings of span 2 from y = `inner` (and its mirror, or the half model with `symmetric`) beside a cylinder of
// half-width 1 on the x axis from x = -200 to 200, with `boxes` by `boxes` boxes a wing: of chord 2 at the root, with
// its leading edge at x = 0, and of chord `tipChord` at the tip, with its leading edge at x = `tipX` (rectangular
// wings without them). The body has slender elements between `SLENDER_STATIONS` and interference elements half a
// radius long from `tubeStart` (four radii ahead of the wings) to `tubeEnd` (twenty behind their leading edge; longer
// ones behind a tube cut short, `TUBE_TAIL`), read at 24 angles. One subcase for each Mach number of `machs`.
const CHORD = 2;
const SPAN = 2;
const NOSE = -200;
const LENGTH = 400;
const SLENDER_STATIONS = [-200, -50, -20, -10, -6, -4, -3, -2, -1, 0, 1, 2, 3, 4, 6, 8, 10, 12, 16, 20, 30, 50, 200];
const SLENDER_ELEMENTS = SLENDER_STATIONS.length - 1;
const TUBE_STEP = 0.5;
// Behind a tube cut short the elements grow by steps up to x = 20: the strengths far behind the wings are small, but
// an element takes a couple of its strength times its length.
const TUBE_TAIL = [8, 10, 12, 16, 20];
const tubeStationsOf = (tubeStart, tubeEnd) => [-200, -50, -20, -10, -6,
  ...Array.from({ length: Math.round((tubeEnd - tubeStart) / TUBE_STEP) + 1 }, (_, k) => tubeStart + TUBE_STEP * k),
  ...TUBE_TAIL.filter((x) => x > tubeEnd), 30, 50, 200];
const TUBE_ANGLES = Array.from({ length: 24 }, (_, k) => 7.5 + 15 * k);
const RIGHT = 1000;
const LEFT = 5000;

function wingBodyRunOf({ inner, boxes, machs = [ROOT_TWO], symmetric = false, aspectRatio = 1, withBody = true,
  tipChord = CHORD, tipX = 0, tubeStart = -4, tubeEnd = 20 }) {
  const name = `/work/supersonic-bodies-${wingBodyRunOf.count = (wingBodyRunOf.count ?? 0) + 1}.oos`;
  const tubeStations = tubeStationsOf(tubeStart, tubeEnd);
  // The root and the tip of a wing: x, y, z of the leading edge and the chord.
  const root = (side) => `0.;${real(side * inner)};0.;${CHORD}.`;
  const tip = (side) => `${real(tipX)};${real(side * (inner + SPAN))};0.;${real(tipChord)}`;
  const wing = (id, first, side) => [
    `Node;${first};;0.;${real(side * inner)};0.`, `Node;${first + 1};;${CHORD}.;${real(side * inner)};0.`,
    `Node;${first + 2};;${CHORD}.;${real(side * (inner + SPAN))};0.`,
    `Node;${first + 3};;0.;${real(side * (inner + SPAN))};0.`,
    `AeroLiftingPanel1;${id};10;;${boxes};${boxes};;;1;${side > 0 ? root(side) : tip(side)};` +
      `${side > 0 ? tip(side) : root(side)}`,
    `IdListSet1;${id};${first};${first + 1};${first + 2};${first + 3}`,
    `AeroSurfaceSpline1;${id + 1};${id};${id};${id + boxes * boxes - 1};${id}`];
  const fractions = (stations) => stations.map((x) => real((x - NOSE) / LENGTH)).join(";");
  const body = withBody ? [
    `AeroBodyProp2;300;ZDirection;1.;${real(aspectRatio)};;;303;;1;${tubeStations.length - 1}`,
    `AeroBody2;${FIRST_ELEMENT};300;;;;305;304;1;${NOSE}.;0.;0.;${LENGTH}.`,
    `AeroFactorList;303;${TUBE_ANGLES.join(";")}`, `AeroFactorList;304;${fractions(tubeStations)}`,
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
      const moments = Array.from(subcase.boxMoments);
      const unknowns = Array.from(subcase.pressures);
      const sumOf = (values, first, count) => ids.reduce((sum, id, place) =>
        sum + (id >= first && id < first + count ? values[place] : 0), 0);
      const bodyLift = sumOf(forces, FIRST_ELEMENT, SLENDER_ELEMENTS);
      // The centre of the forces of the slender elements, each at the middle of its element, and the same with
      // their moments (a moment works in the slope of its element, which is negative nose up).
      let bodyMoment = 0;
      for (let element = 0; element < SLENDER_ELEMENTS; ++element)
        bodyMoment += forces[ids.indexOf(FIRST_ELEMENT + element)] *
          0.5 * (SLENDER_STATIONS[element] + SLENDER_STATIONS[element + 1]);
      const couples = sumOf(moments, FIRST_ELEMENT, SLENDER_ELEMENTS);
      // The strengths of the interference elements, which follow the slender elements, along the tube.
      const firstTube = FIRST_ELEMENT + SLENDER_ELEMENTS;
      const tubeStrengths = tubeStations.slice(1).map((_, k) => unknowns[ids.indexOf(firstTube + k)]);
      // The lift of the body up to a station of its slender elements: the forces of the elements ahead of it.
      const liftUpTo = (x) => SLENDER_STATIONS.slice(1).reduce((sum, end, element) =>
        sum + (end <= x ? forces[ids.indexOf(FIRST_ELEMENT + element)] : 0), 0);
      return { forces, liftUpTo, forceOf: (id) => forces[ids.indexOf(id)],
        rightLift: sumOf(forces, RIGHT, boxes * boxes), leftLift: sumOf(forces, LEFT, boxes * boxes), bodyLift,
        bodyCentre: bodyMoment / bodyLift, bodyCentreWithCouples: (bodyMoment + couples) / bodyLift, tubeStations,
        tubeStrengths };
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
// Mach sqrt(2), by the distance of the wings from the axis, and the lift of the body up to the stations `STATIONS`
// behind the leading edge of the wings (the reference of the head of this file).
const STATIONS = [1, 2, 3, 4, 6, 8];
const REFERENCE = [{ inner: 1, wings: 30.483, body: 11.702, wingsWithin: 0.03, bodyWithin: 0.015,
  upTo: [1.38, 6.34, 11.83, 14.16, 13.55, 12.40] },
{ inner: 1.5, wings: 18.967, body: 3.495, wingsWithin: 0.05, bodyWithin: 0.06,
  upTo: [0.08, 1.14, 3.21, 4.49, 4.42, 3.87] }];

for (const { inner, wings, body, wingsWithin, bodyWithin, upTo } of REFERENCE) {
  test(`two wings from y = ${inner} on a cylinder at Mach sqrt(2) lift as in the linearised flow about them`, () => {
    // 16 by 16 boxes a wing: the panels alone give the wings alone 2.9 % too much lift (16.47 for 16). Measured:
    // 31.02 and 11.78 for the wings from the tube, 19.62 and 3.66 from 1.5.
    const boxes = 16;
    const [result] = wingBodyRunOf({ inner, boxes });
    const scale = 1 / (PRESSURE * INCIDENCE);
    const wingLift = (result.rightLift + result.leftLift) * scale;
    assert.ok(Math.abs(wingLift / wings - 1) < wingsWithin, `wings: ${wingLift} for ${wings}`);
    const bodyLift = result.bodyLift * scale;
    assert.ok(Math.abs(bodyLift / body - 1) < bodyWithin, `body: ${bodyLift} for ${body}`);
    assert.ok(Math.abs(result.rightLift - result.leftLift) < 1e-9 * result.rightLift, "the two wings lift alike");
    // The cylinder has no lift of its own: far behind the wings it carries what the images of their boxes give it,
    // read on its tube at 24 angles (measured 1.0050 and 1.0004 of it).
    const carried = 2 * carriedBy(result, { inner, boxes });
    assert.ok(Math.abs(result.bodyLift / carried - 1) < 0.01, `${result.bodyLift} for ${carried}`);
    // The lift comes along the body as in the linearised flow, within a twentieth of the most it reaches. Measured:
    // 1.62, 6.70, 11.87, 14.11, 13.59 and 12.44 from the tube; 0.16, 1.27, 3.31, 4.59, 4.59 and 4.03 from 1.5. With
    // the lift a box gives the body put at its station, it was 2.20 and 2.98 at 0.75 and 1.75 from the tube, for 0.66
    // and 4.80.
    const most = Math.max(...upTo);
    STATIONS.forEach((x, k) => {
      const lift = result.liftUpTo(x) * scale;
      assert.ok(Math.abs(lift - upTo[k]) < 0.05 * most, `up to x = ${x}: ${lift} for ${upTo[k]}`);
    });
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
    // Far behind the wings, by the pressure on the tube at 24 angles: measured 1.0005 and 1.0006 of it.
    const carried = 2 * carriedBy(result, options);
    assert.ok(Math.abs(result.bodyLift / carried - 1) < 2e-3, `${result.bodyLift} for ${carried}`);
    // The body raises the flow at the wings: measured, 1.163 times the lift of the wings alone beside the flat
    // section and 1.212 beside the tall one.
    const ratio = result.rightLift / alone.rightLift;
    assert.ok(ratio > 1.05 && ratio < 1.35, `${ratio}`);
  });
}

test("above Mach 1, an interference element ahead of the Mach cones of the wings carries nothing", () => {
  // The wings and their images start at x = 0: nothing of theirs reaches the tube ahead of it, and the doublets of
  // the body itself are left out of the equation of its interference elements.
  const [result] = wingBodyRunOf({ inner: 1.25, boxes: 4 });
  const largest = Math.max(...result.tubeStrengths.map(Math.abs));
  assert.ok(largest > 0, "the elements beside the wings carry a strength");
  let ahead = 0;
  result.tubeStrengths.forEach((strength, element) => {
    if (result.tubeStations[element + 1] > 0) return;
    ++ahead;
    assert.ok(Math.abs(strength) < 1e-12 * largest,
      `element ending at ${result.tubeStations[element + 1]}: ${strength}`);
  });
  assert.equal(ahead, 13, "five long elements and eight short ones end ahead of the wings");
});

// The lift over the dynamic pressure and the incidence of the two wings and of the body in the linearised flow at
// Mach sqrt(2) about a cylinder of elliptic section, of half-width 1 and of half-height `aspectRatio` (the reference
// of the head of this file, in the elliptic coordinates of the section).
const ELLIPSE_REFERENCE = [{ aspectRatio: 2, inner: 1, wings: 30.20, body: 8.94 },
  { aspectRatio: 0.5, inner: 1.5, wings: 18.47, body: 2.93 }];

for (const { aspectRatio, inner, wings, body } of ELLIPSE_REFERENCE) {
  test(`wings from y = ${inner} on a tube of aspect ratio ${aspectRatio} lift as in the linearised flow about it`,
    () => {
      // Six by six boxes a wing are too few for the lift itself (the panels alone give 5 % too much): the ratio to
      // the lift beside the circular tube, with the same boxes, is compared with that of the two references.
      // Measured: 1.0115 for 0.9907 and 0.7924 for 0.7640 on the tall section; 0.9737 for 0.9738 and 0.8439 for
      // 0.8383 on the flat one.
      const options = { inner, boxes: 6, tubeStart: -2, tubeEnd: 6 };
      const [circle] = wingBodyRunOf(options);
      const [ellipse] = wingBodyRunOf({ ...options, aspectRatio });
      const ofCircle = REFERENCE.find((reference) => reference.inner === inner);
      const wingRatio = ellipse.rightLift / circle.rightLift;
      assert.ok(Math.abs(wingRatio / (wings / ofCircle.wings) - 1) < 0.025, `wings: ${wingRatio}`);
      const bodyRatio = ellipse.bodyLift / circle.bodyLift;
      assert.ok(Math.abs(bodyRatio / (body / ofCircle.body) - 1) < 0.04, `body: ${bodyRatio}`);
    });
}

test("tapered swept wings on a cylinder at Mach sqrt(2) lift as in the linearised flow about them", () => {
  // Chord 2 at the root and 1 at the tip, whose leading edge is 1 behind that of the root: every box is swept and
  // tapered, and its image is taken by strips. Reference: 27.05 for the wings and 10.07 for the body. Measured with
  // 12 by 12 boxes a wing: 27.62 and 10.29.
  const [result] = wingBodyRunOf({ inner: 1, boxes: 12, tipChord: 1, tipX: 1, tubeStart: -2, tubeEnd: 6 });
  const scale = 1 / (PRESSURE * INCIDENCE);
  const wingLift = (result.rightLift + result.leftLift) * scale;
  assert.ok(Math.abs(wingLift / 27.05 - 1) < 0.04, `wings: ${wingLift}`);
  const bodyLift = result.bodyLift * scale;
  assert.ok(Math.abs(bodyLift / 10.07 - 1) < 0.04, `body: ${bodyLift}`);
});

test("beside a flat tube, the moments of the slender elements under swept wings leave the lift of the body in place",
  () => {
    // Each slender element takes the lift that comes along it by the pressure on the tube with its moment about its
    // middle: elements a radius long under the wings move the centre of the lift of the body little. Measured with the
    // wings above from 1.5, four by four boxes a wing and a tube half as high as wide: by -0.002. (With each side of
    // the image of a swept box on its own circulation, the couples of the interference elements moved it by -1.32.)
    const [result] = wingBodyRunOf({ inner: 1.5, boxes: 4, aspectRatio: 0.5, tipChord: 1, tipX: 1, tubeStart: -2,
      tubeEnd: 6 });
    const moved = result.bodyCentreWithCouples - result.bodyCentre;
    assert.ok(Math.abs(moved) < 0.3,
      `${result.bodyCentre} without the couples, ${result.bodyCentreWithCouples} with`);
  });
