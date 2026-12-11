// The slender bodies of a static aeroelastic model (AeroBody2): their own forces and what they add to the flow about
// the lifting surfaces.
//
// A body at an incidence carries, section by section, the plane flow about its section. Its lift is the change of the
// crossflow momentum along it: an element between the half-widths a1 and a2 takes 2 pi q alpha (a2^2 - a1^2), so that
// a body alone lifts by 2 pi q alpha a_base^2, and not at all when it closes. Beside a long cylinder of radius a, the
// flow rises by alpha a^2 / y^2 at the distance y: a small wing there lifts as at the incidence alpha (1 + a^2 / y^2).
import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";

const PRESSURE = 10;
const INCIDENCE = 0.1;
const ELEMENTS = 8;
const FIRST_ELEMENT = 3001;

// A small wing of two by two boxes beside the body axis, from `inner` to `inner` + 0.5 along the span, and a body of
// eight elements on the x axis from `nose` over `length`, with the half-widths of `halfWidths` at the ends of its
// elements. Everything follows the clamped grid point 10: the aerodynamics of the rigid shape.
function runOf({ halfWidths, nose = -2, length = 4, inner = 5, withBody = true, aspectRatio = 1 }) {
  const name = `/work/bodies-${runOf.count = (runOf.count ?? 0) + 1}.oos`;
  const real = (value) => Number.isInteger(value) ? `${value}.` : `${value}`;
  const body = withBody ? [`AeroBodyProp2;300;ZDirection;1.;${real(aspectRatio)};302`,
    `AeroBody2;${FIRST_ELEMENT};300;;${ELEMENTS};1;;;1;${real(nose)};0.;0.;${real(length)}`,
    `AeroFactorList;302;${halfWidths.map(real).join(";")}`, "IdListSet1;51;21;22;23",
    `AeroBeamSpline2;61;${FIRST_ELEMENT};${FIRST_ELEMENT};${FIRST_ELEMENT + ELEMENTS - 1};51;0.;1.;;-1.;-1.`] : [];
  oor.writeFile(name, ["[executive]", "SolutionSequence;144", "[case]", "SinglePointConstrSelection;1",
    "SubcaseStart;1", "TrimSelection;5", "[model]", `Node;1;;0.;${real(inner)};0.`, `Node;2;;0.5;${real(inner)};0.`,
    `Node;3;;0.5;${real(inner + 0.5)};0.`, `Node;4;;0.;${real(inner + 0.5)};0.`, "Node;10;;0.;0.;0.",
    `Node;21;;${real(nose)};0.;0.`, "Node;22;;0.;0.;0.5", `Node;23;;${real(nose + length)};0.;0.`,
    "RigidBodyStar;90;10;123456;1;2;3;4;21;22;23", "SinglePointConstrList;1;123456;10", "AeroStaticParams;;;1.;1.;1.",
    "AeroLiftingPanelProp1;10",
    `AeroLiftingPanel1;100;10;;2;2;;;1;0.;${real(inner)};0.;0.5;0.;${real(inner + 0.5)};0.;0.5`,
    "IdListSet1;50;1;2;3;4", "AeroSurfaceSpline1;60;100;100;103;50", "AeroRigidTrimVariable;70;AngleOfAttack",
    `AeroTrim;5;0.;${PRESSURE}.;AngleOfAttack;${INCIDENCE}`, ...body, ""].join("\n"));
  const deck = oor.readModel(name);
  let model;
  try {
    model = solver.modelFromReader(oor, deck);
    const run = solver.run(model, "aeroelastic");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    const ids = Array.from(run.aeroelastic.boxIds);
    const forces = Array.from(run.aeroelastic.subcases[0].boxForces);
    return { run, forceOf: (id) => forces[ids.indexOf(id)],
      wingLift: [100, 101, 102, 103].reduce((sum, id) => sum + forces[ids.indexOf(id)], 0) };
  } finally { model?.delete(); deck.delete(); }
}

test("each element of a body at an incidence takes the change of the crossflow momentum along it", () => {
  // A nose that grows to a cylinder of radius 1, cut at its base.
  const halfWidths = [0, 0.4, 0.7, 0.9, 1, 1, 1, 1, 1];
  const { run, forceOf } = runOf({ halfWidths });
  let total = 0;
  for (let element = 0; element < ELEMENTS; ++element) {
    const expected = 2 * Math.PI * PRESSURE * INCIDENCE * (halfWidths[element + 1] ** 2 - halfWidths[element] ** 2);
    const force = forceOf(FIRST_ELEMENT + element);
    assert.ok(Math.abs(force - expected) < 1e-12 * 2 * Math.PI, `element ${element}: ${force} for ${expected}`);
    total += force;
  }
  // The whole body: 2 pi q alpha a_base^2.
  assert.ok(Math.abs(total - 2 * Math.PI * PRESSURE * INCIDENCE) < 1e-11);
  // The run says what it leaves out of the bodies.
  assert.ok(run.diagnostics.some((d) => d.code === "body-interference-not-computed"), JSON.stringify(run.diagnostics));
});

test("a body that closes at both ends carries no lift, only a couple", () => {
  const halfWidths = [0, 0.5, 0.8, 1, 1, 1, 0.8, 0.5, 0];
  const { forceOf } = runOf({ halfWidths });
  const forces = Array.from({ length: ELEMENTS }, (_, element) => forceOf(FIRST_ELEMENT + element));
  assert.ok(Math.abs(forces.reduce((sum, force) => sum + force, 0)) < 1e-11);
  // Lift on the nose, as much down on the tail: the unstable moment of a body of revolution.
  assert.ok(forces[0] > 0 && forces[ELEMENTS - 1] < 0);
  assert.ok(Math.abs(forces[0] + forces[ELEMENTS - 1]) < 1e-12);
});

test("a small wing beside a long cylinder lifts as at the incidence raised by a^2 / y^2", () => {
  // A cylinder of radius 1 from far ahead to far behind the wing, which spans y from 5 to 5.5.
  const cylinder = { halfWidths: Array(ELEMENTS + 1).fill(1), nose: -200, length: 400 };
  const beside = runOf(cylinder).wingLift;
  const alone = runOf({ ...cylinder, withBody: false }).wingLift;
  assert.ok(alone > 0);
  // The mean of 1 / y^2 over the span of the wing is 1 / (5 x 5.5). The rise is not uniform over the wing, so the
  // lift follows its mean to a few thousandths.
  const expected = 1 + 1 / (5 * 5.5);
  assert.ok(Math.abs(beside / alone - expected) < 3e-3, `${beside / alone} for ${expected}`);
});

// The flow about an ellipse of half-width a and half-height b in a crossflow, at the distance y from its axis along
// its width: the rise of the flow there over the crossflow, (1 + R^2 / zeta^2) / (1 - lambda^2 / zeta^2) - 1 with
// R = (a + b) / 2, lambda^2 = (a^2 - b^2) / 4 and zeta = (y + sqrt(y^2 - 4 lambda^2)) / 2 (the map of Joukowski).
function riseBesideEllipse(y, a, b) {
  const lambda2 = (a * a - b * b) / 4;
  const zeta = (y + Math.sqrt(y * y - 4 * lambda2)) / 2;
  return (1 + ((a + b) / 2) ** 2 / zeta ** 2) / (1 - lambda2 / zeta ** 2) - 1;
}

for (const aspectRatio of [0.5, 2]) {
  test(`a small wing beside a cylinder of aspect ratio ${aspectRatio} lifts as in the flow about its ellipse`, () => {
    // The wing spans y from 1.5 to 2 beside a section of half-width 1.
    const inner = 1.5;
    const cylinder = { halfWidths: Array(ELEMENTS + 1).fill(1), nose: -200, length: 400, inner, aspectRatio };
    const beside = runOf(cylinder).wingLift;
    const alone = runOf({ ...cylinder, withBody: false }).wingLift;
    // The mean of the rise over the span of the wing (Simpson).
    const steps = 20;
    let mean = 0;
    for (let k = 0; k <= steps; ++k)
      mean += (k === 0 || k === steps ? 1 : k % 2 ? 4 : 2) * riseBesideEllipse(inner + 0.5 * k / steps, 1, aspectRatio);
    mean /= 3 * steps;
    // The rise is not uniform over the wing, so the lift follows its mean to a few thousandths (0.309 for 0.312
    // beside the flat section, 0.2906 for 0.2911 beside the tall one).
    assert.ok(Math.abs(beside / alone - 1 - mean) < 5e-3, `${beside / alone - 1} for ${mean}`);
    // One line of doublets on the axis, of the strength of the ellipse, would give (1 + AR) / (2 y1 y2): 0.25 and
    // 0.5.
    assert.ok(Math.abs((1 + aspectRatio) / (2 * inner * (inner + 0.5)) - mean) > 5e-2);
  });
}

// The interference of a wing with its body: a cylinder of radius 1 on the x axis from x = -200 to 200, cut into eight
// slender elements and into the interference elements of `TUBE_STATIONS`, with four angles around its tube, and a wing
// of two by two boxes from y = `inner` to `inner` + 0.5 at x = 0 (`bothWings` adds its mirror, `symmetric` declares
// the half model in its place). The body moves along z, or along z and y (`orientation`); `halfWidths` gives it a
// section that changes along it. With `fin`, the surface stands above the body, from z = `inner` to `inner` + 0.5 in
// the xz plane, and the flow comes from the side. `aspectRatio` makes the section of the body and of its tube an
// ellipse of half-width 1 and of that half-height. `trim` adds labels and values to the trim card.
const TUBE_STATIONS = [-200, -5, -1, 0, 0.5, 1.5, 5, 50, 200];
const FIRST_TUBE_ELEMENT = FIRST_ELEMENT + ELEMENTS;

function interferenceRunOf({ inner, bothWings = false, symmetric = false, orientation = "ZDirection",
  halfWidths = null, fin = false, extra = [], aspectRatio = 1, trim = [] }) {
  const name = `/work/bodies-tube-${interferenceRunOf.count = (interferenceRunOf.count ?? 0) + 1}.oos`;
  const real = (value) => Number.isInteger(value) ? `${value}.` : `${value}`;
  // A point of the surface at the distance `along` from the axis of the body: beside it, or above it for a fin.
  const at = (x, along) => fin ? `${real(x)};0.;${real(along)}` : `${real(x)};${real(along)};0.`;
  const wing = (id, first, side) => [
    `Node;${first};;${at(0, side * inner)}`, `Node;${first + 1};;${at(0.5, side * inner)}`,
    `Node;${first + 2};;${at(0.5, side * (inner + 0.5))}`, `Node;${first + 3};;${at(0, side * (inner + 0.5))}`,
    `AeroLiftingPanel1;${id};10;;2;2;;;1;${at(0, side > 0 ? inner : -inner - 0.5)};0.5;` +
      `${at(0, side > 0 ? inner + 0.5 : -inner)};0.5`,
    `IdListSet1;${id};${first};${first + 1};${first + 2};${first + 3}`,
    `AeroSurfaceSpline1;${id + 1};${id};${id};${id + 3};${id}`];
  const left = bothWings ? wing(200, 5, -1) : [];
  oor.writeFile(name, ["[executive]", "SolutionSequence;144", "[case]", "SinglePointConstrSelection;1",
    "SubcaseStart;1", "TrimSelection;5", "[model]", "Node;10;;0.;0.;0.", "Node;21;;-200.;0.;0.", "Node;22;;0.;0.;0.5",
    "Node;23;;200.;0.;0.", `RigidBodyStar;90;10;123456;1;2;3;4;${bothWings ? "5;6;7;8;" : ""}21;22;23`,
    "SinglePointConstrList;1;123456;10", `AeroStaticParams;;;1.;1.;1.${symmetric ? ";1" : ""}`,
    "AeroLiftingPanelProp1;10", ...wing(100, 1, 1), ...left,
    `AeroRigidTrimVariable;70;${fin ? "SideSlip" : "AngleOfAttack"}`,
    [`AeroTrim;5;0.;${PRESSURE}.;${fin ? "SideSlip" : "AngleOfAttack"};${INCIDENCE}`, ...trim].join(";"),
    `AeroBodyProp2;300;${orientation};1.;${real(aspectRatio)};${halfWidths ? 302 : ""};;303;;1;` +
      `${TUBE_STATIONS.length - 1}`,
    ...(halfWidths ? [`AeroFactorList;302;${halfWidths.map(real).join(";")}`] : []),
    `AeroBody2;${FIRST_ELEMENT};300;;${ELEMENTS};;;304;1;-200.;0.;0.;400.`, "AeroFactorList;303;45.;135.;225.;315.",
    `AeroFactorList;304;${TUBE_STATIONS.map((x) => real((x + 200) / 400)).join(";")}`, "IdListSet1;51;21;22;23",
    `AeroBeamSpline2;61;${FIRST_ELEMENT};${FIRST_ELEMENT};${FIRST_ELEMENT + ELEMENTS - 1};51;0.;1.;;-1.;-1.`,
    ...extra, ""].join("\n"));
  const deck = oor.readModel(name);
  let model;
  try {
    model = solver.modelFromReader(oor, deck);
    const run = solver.run(model, "aeroelastic");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    assert.ok(!run.diagnostics.some((d) => d.code === "body-interference-not-computed"));
    const ids = Array.from(run.aeroelastic.boxIds);
    const subcase = run.aeroelastic.subcases[0];
    // The values of the boxes of one ID: one, or the two of an element of a body that moves along z and y (z first).
    const valuesOf = (values, id) => ids.flatMap((boxId, place) => boxId === id ? [values[place]] : []);
    return { forcesOf: (id) => valuesOf(Array.from(subcase.boxForces), id),
      strengthsOf: (id) => valuesOf(Array.from(subcase.pressures), id), boxCount: ids.length };
  } finally { model?.delete(); deck.delete(); }
}

// The two span strips of the wing, each of two boxes along the chord: their IDs and the ends of their span.
const stripsOf = (inner) => [{ ids: [100, 101], y1: inner, y2: inner + 0.25 },
  { ids: [102, 103], y1: inner + 0.25, y2: inner + 0.5 }];

for (const inner of [1, 1.5]) {
  test(`a wing from y = ${inner} gives a body of radius 1 the lift of its images in the body`, () => {
    const { forcesOf } = interferenceRunOf({ inner });
    // A horseshoe of circulation G from y1 to y2 lifts by rho U G (y2 - y1), and its image, between a^2 / y2 and
    // a^2 / y1, by rho U G (a^2 / y1 - a^2 / y2): the lift of the box times a^2 / (y1 y2) (Lennertz).
    let carried = 0;
    let wingLift = 0;
    for (const { ids, y1, y2 } of stripsOf(inner))
      for (const id of ids) {
        wingLift += forcesOf(id)[0];
        carried += forcesOf(id)[0] / (y1 * y2);
      }
    assert.ok(wingLift > 0);
    // The cylinder has no lift of its own (its section does not change): what it carries is the wing's.
    let bodyLift = 0;
    for (let element = 0; element < ELEMENTS; ++element) bodyLift += forcesOf(FIRST_ELEMENT + element)[0];
    assert.ok(Math.abs(bodyLift - carried) < 1e-12 * wingLift, `${bodyLift} for ${carried}`);
    // The interference elements carry no load of their own.
    for (let element = 0; element + 1 < TUBE_STATIONS.length; ++element)
      assert.equal(forcesOf(FIRST_TUBE_ELEMENT + element)[0], 0);
  });
}

const WING_BOXES = [100, 101, 102, 103];
const BODY_ELEMENTS = Array.from({ length: ELEMENTS }, (_, element) => FIRST_ELEMENT + element);

test("pressures given on the boxes of a wing add their forces as they are and give its body nothing", () => {
  // The pressures of an AeroPressureMatrix are not those of the lattice: the body takes no image of them.
  const inner = 1.5;
  const GIVEN = 0.05;
  const plain = interferenceRunOf({ inner });
  const matrix = (firstRow) => [`DirectMatrix;AeroPressureMatrix;0;2;1;0;${plain.boxCount};1`,
    `DirectMatrix;AeroPressureMatrix;1;${firstRow};${Array(4).fill(GIVEN).join(";")}`];
  const given = interferenceRunOf({ inner, extra: matrix(1) });
  const boxArea = 0.25 * 0.25;
  for (const id of WING_BOXES) {
    const added = given.forcesOf(id)[0] - plain.forcesOf(id)[0];
    assert.ok(Math.abs(added - PRESSURE * GIVEN * boxArea) < 1e-12, `box ${id}: ${added}`);
  }
  for (const id of BODY_ELEMENTS)
    assert.ok(Math.abs(given.forcesOf(id)[0] - plain.forcesOf(id)[0]) < 1e-12, `element ${id}`);
  // On the first four elements of the body (rows 5 to 8 of the j set), each 50 long and 2 wide: a pressure
  // coefficient pushes an element along z by q Cp times its length and the width of its section. The element still
  // gives its normalwash as its "pressure", and the wing does not feel it.
  const onBody = interferenceRunOf({ inner, extra: matrix(5) });
  const elementForce = PRESSURE * GIVEN * 50 * 2;
  for (const [element, id] of BODY_ELEMENTS.entries()) {
    const added = onBody.forcesOf(id)[0] - plain.forcesOf(id)[0];
    assert.ok(Math.abs(added - (element < 4 ? elementForce : 0)) < 1e-12 * elementForce, `element ${id}: ${added}`);
    assert.equal(onBody.strengthsOf(id)[0], plain.strengthsOf(id)[0]);
  }
  for (const id of WING_BOXES) assert.equal(onBody.forcesOf(id)[0], plain.forcesOf(id)[0]);
  // An interference element carries no load: a pressure on it is refused, naming the matrix.
  assert.throws(() => interferenceRunOf({ inner, extra: matrix(4 + ELEMENTS + 1) }),
    /AeroPressureMatrix[^\n]*interference element/);
});

test("a pressure given by ID on an element of a body that moves along y is its component 2", () => {
  // A body of aspect ratio 2 that moves along z and y: an element is 50 long, 2 wide and 4 high.
  const setup = { inner: 1.5, orientation: "PlaneZy", aspectRatio: 2 };
  const plain = interferenceRunOf(setup);
  const GIVEN = 0.05;
  const PUSHED = FIRST_ELEMENT + 1; // sideways
  const LIFTED = FIRST_ELEMENT + 2;
  // A matrix of the js set by ID (DirectMatrixAeroJ): its terms [id, component, value].
  const byId = (name, terms) => [`DirectMatrixAeroJ;${name};0;9;1;0;;1`,
    `DirectMatrixAeroJ;${name};1;1;${terms.map(([id, component, value]) => `${id};${component};${value}`).join(";;")}`];
  const given = interferenceRunOf({ ...setup, extra: byId("AeroPressureMatrix", [[PUSHED, 2, GIVEN],
    [LIFTED, 3, GIVEN]]) });
  const addedOf = (run, id) => run.forcesOf(id).map((force, k) => force - plain.forcesOf(id)[k]);
  const scale = PRESSURE * GIVEN * 50 * 4;
  const expect = (run, id, along) => {
    const added = addedOf(run, id);
    assert.ok(Math.abs(added[0] - along[0]) < 1e-12 * scale && Math.abs(added[1] - along[1]) < 1e-12 * scale,
      `element ${id}: ${added}`);
  };
  expect(given, PUSHED, [0, PRESSURE * GIVEN * 50 * 4]);
  expect(given, LIFTED, [PRESSURE * GIVEN * 50 * 2, 0]);
  // The same pressures as the vector of a controller at its setting: 0.2 on each at the magnitude 2, 0.05 at 0.5.
  const controlled = interferenceRunOf({ ...setup, trim: ["Camber", "0.5"], extra: ["AeroController;90;Camber",
    "AeroControlVector;95;Camber;2.", ...byId("PCAMB", [[PUSHED, 2, 0.2], [LIFTED, 3, 0.2]]),
    "AeroPressureVector;0.;Asymmetric;Asymmetric;95;PCAMB"] });
  expect(controlled, PUSHED, [0, PRESSURE * GIVEN * 50 * 4]);
  expect(controlled, LIFTED, [PRESSURE * GIVEN * 50 * 2, 0]);
  // An element has no component 5 in the js set.
  assert.throws(() => interferenceRunOf({ ...setup, extra: byId("AeroPressureMatrix", [[LIFTED, 5, GIVEN]]) }),
    /AeroPressureMatrix[^\n]*component 5/);
});

// A diagonal weighting of the forces by ID (DirectMatrixAeroK): the weight of each point and component of `weights`
// ([id, component, weight]).
function weightingById(weights) {
  const real = (value) => Number.isInteger(value) ? `${value}.` : `${value}`;
  return ["DirectMatrixAeroK;AeroWeightingMatrix;0;1;1;0",
    ...weights.map(([id, component, weight]) =>
      `DirectMatrixAeroK;AeroWeightingMatrix;${id};${component};${id};${component};${real(weight)}`)];
}
// The weights 1 on the force and the moment of the boxes of the wing and of the elements of the body (along z, and
// along y with `alongY`), but for those of `changed`.
function unitWeightsBut(changed, alongY = false) {
  const points = [...[100, 101, 102, 103].map((id) => [id, [3, 5]]),
    ...Array.from({ length: ELEMENTS }, (_, element) => [FIRST_ELEMENT + element, alongY ? [3, 5, 2, 6] : [3, 5]])];
  return points.flatMap(([id, components]) => components.map((component) => {
    const found = changed.find(([changedId, changedComponent]) => changedId === id && changedComponent === component);
    return [id, component, found ? found[2] : 1];
  }));
}

test("a weighting of the forces on a model with a body weights the forces of its elements too", () => {
  const inner = 1.5;
  const plain = interferenceRunOf({ inner });
  // By position: two rows a box and a slender element (12), none for the interference elements.
  const FACTOR = 1.5;
  const K_SET = 2 * (4 + ELEMENTS);
  const uniform = interferenceRunOf({ inner, extra: [`DirectMatrix;AeroWeightingMatrix;0;1;1;0;${K_SET};${K_SET}`,
    ...Array.from({ length: K_SET }, (_, k) => `DirectMatrix;AeroWeightingMatrix;${k + 1};${k + 1};${FACTOR}`)] });
  const ids = [100, 101, 102, 103, ...Array.from({ length: ELEMENTS }, (_, element) => FIRST_ELEMENT + element)];
  const scale = plain.forcesOf(100)[0];
  for (const id of ids)
    assert.ok(Math.abs(uniform.forcesOf(id)[0] - FACTOR * plain.forcesOf(id)[0]) < 1e-12 * scale, `${id}`);
  // By ID: twice the force of the element beside the wing, which carries its lift; the rest as it is.
  const CARRYING = FIRST_ELEMENT + ELEMENTS / 2;
  assert.ok(Math.abs(plain.forcesOf(CARRYING)[0]) > 1e-3 * scale);
  const weighted = interferenceRunOf({ inner, extra: weightingById(unitWeightsBut([[CARRYING, 3, 2]])) });
  for (const id of ids) {
    const expected = (id === CARRYING ? 2 : 1) * plain.forcesOf(id)[0];
    assert.ok(Math.abs(weighted.forcesOf(id)[0] - expected) < 1e-12 * scale, `${id}: ${weighted.forcesOf(id)[0]}`);
  }
});

test("a weighting of the side force of an element of a body is its component 2", () => {
  // The fin above the body pushes it sideways: three times the side force of the element beside it.
  const setup = { inner: 1.5, fin: true, orientation: "PlaneZy" };
  const plain = interferenceRunOf(setup);
  const CARRYING = FIRST_ELEMENT + ELEMENTS / 2;
  const [, side] = plain.forcesOf(CARRYING);
  assert.ok(Math.abs(side) > 1e-3 * Math.abs(plain.forcesOf(100)[0]));
  const weighted = interferenceRunOf({ ...setup, extra: weightingById(unitWeightsBut([[CARRYING, 2, 3]], true)) });
  assert.ok(Math.abs(weighted.forcesOf(CARRYING)[1] - 3 * side) < 1e-12 * Math.abs(side));
  assert.ok(Math.abs(weighted.forcesOf(CARRYING)[0] - plain.forcesOf(CARRYING)[0]) < 1e-12 * Math.abs(side));
  // An interference element carries no load: it has no place in the weighting.
  assert.throws(() => interferenceRunOf({ ...setup,
    extra: weightingById([...unitWeightsBut([], true), [FIRST_TUBE_ELEMENT, 3, 1]]) }), /interference element/);
});

// The point of the force on the image of a leg at the distance `along` from the axis of an ellipse, along its
// half-axis `a` (the other is `b`): a (a + b) / (along + sqrt(along^2 - a^2 + b^2)), which is a^2 / along for a circle.
const forcePointOf = (along, a, b) => a * (a + b) / (along + Math.sqrt(along * along - a * a + b * b));

for (const aspectRatio of [0.5, 2])
  for (const inner of [1, 1.5]) {
    test(`a wing from y = ${inner} gives a body of aspect ratio ${aspectRatio} the lift of its images`, () => {
      const { forcesOf } = interferenceRunOf({ inner, aspectRatio });
      // A horseshoe of circulation G from y1 to y2 lifts by rho U G (y2 - y1), and its image in the ellipse by
      // rho U G (e(y1) - e(y2)), e the force point of a leg.
      let carried = 0;
      let wingLift = 0;
      for (const { ids, y1, y2 } of stripsOf(inner))
        for (const id of ids) {
          wingLift += forcesOf(id)[0];
          carried += forcesOf(id)[0] * (forcePointOf(y1, 1, aspectRatio) - forcePointOf(y2, 1, aspectRatio)) /
            (y2 - y1);
        }
      assert.ok(wingLift > 0);
      let bodyLift = 0;
      for (let element = 0; element < ELEMENTS; ++element) bodyLift += forcesOf(FIRST_ELEMENT + element)[0];
      assert.ok(Math.abs(bodyLift - carried) < 1e-12 * wingLift, `${bodyLift} for ${carried}`);
      for (let element = 0; element + 1 < TUBE_STATIONS.length; ++element)
        assert.equal(forcesOf(FIRST_TUBE_ELEMENT + element)[0], 0);
    });
  }

test("a tube whose section is nearly a circle gives the results of the circle", () => {
  const circle = interferenceRunOf({ inner: 1.25 });
  const nearly = interferenceRunOf({ inner: 1.25, aspectRatio: 1 + 1e-7 });
  const scale = circle.forcesOf(100)[0];
  for (const id of [100, 101, 102, 103])
    assert.ok(Math.abs(nearly.forcesOf(id)[0] - circle.forcesOf(id)[0]) < 1e-6 * scale, `box ${id}`);
  for (let element = 0; element < ELEMENTS; ++element)
    assert.ok(Math.abs(nearly.forcesOf(FIRST_ELEMENT + element)[0] - circle.forcesOf(FIRST_ELEMENT + element)[0]) <
      1e-6 * scale, `element ${element}`);
  for (let element = 0; element + 1 < TUBE_STATIONS.length; ++element)
    assert.ok(Math.abs(nearly.strengthsOf(FIRST_TUBE_ELEMENT + element)[0] -
      circle.strengthsOf(FIRST_TUBE_ELEMENT + element)[0]) < 1e-6, `tube element ${element}`);
});

test("a flat body under a wing takes more of its lift than a circular one, a tall body less", () => {
  // The wing starts on the tube of half-width 1: the image of its lift is deeper in a flat section.
  const liftsOf = (aspectRatio) => {
    const { forcesOf } = interferenceRunOf({ inner: 1, aspectRatio });
    let wing = 0;
    let body = 0;
    for (const id of [100, 101, 102, 103]) wing += forcesOf(id)[0];
    for (let element = 0; element < ELEMENTS; ++element) body += forcesOf(FIRST_ELEMENT + element)[0];
    return body / wing;
  };
  const [flat, circle, tall] = [0.5, 1, 2].map(liftsOf);
  assert.ok(flat > circle && circle > tall && tall > 0, `${flat}, ${circle}, ${tall}`);
});

for (const aspectRatio of [1, 0.5, 2])
  test(`far ahead of the wing and far behind it the images alone close a tube of aspect ratio ${aspectRatio}`, () => {
  const { strengthsOf } = interferenceRunOf({ inner: 1.5, aspectRatio });
  const strengths = TUBE_STATIONS.slice(1).map((_, element) => strengthsOf(FIRST_TUBE_ELEMENT + element)[0]);
  const largest = Math.max(...strengths.map(Math.abs));
  // Beside the bound vortices the flow is not plane: the doublets of the interference elements close the tube there.
  assert.ok(largest > 1e-4, `${strengths}`);
  // Far behind, the flow of the trailing vortices is plane and their images close the section; ahead, the first
  // element reaches to five half-widths from the wing, where little of its flow is left.
  assert.ok(Math.abs(strengths.at(-1)) < 1e-3 * largest, `${strengths}`);
  assert.ok(Math.abs(strengths[0]) < 3e-3 * largest, `${strengths}`);
});

for (const aspectRatio of [1, 0.5])
  test(`a fin above a body of aspect ratio ${aspectRatio} gives it the side force of its images in the body`, () => {
  const inner = 1.5;
  const { forcesOf } = interferenceRunOf({ inner, fin: true, orientation: "PlaneZy", aspectRatio });
  // The normal of the fin, from its first edge at the lower z to its second at the higher, is along -y: a positive
  // force of one of its boxes pushes that way, and so does what its image gives the body.
  let finForce = 0;
  let carried = 0;
  for (const { ids, y1, y2 } of stripsOf(inner))
    for (const id of ids) {
      finForce += forcesOf(id)[0];
      // The fin is along the height of the section: its half-axis there is the aspect ratio.
      carried -= forcesOf(id)[0] * (forcePointOf(y1, aspectRatio, 1) - forcePointOf(y2, aspectRatio, 1)) / (y2 - y1);
    }
  assert.ok(Math.abs(finForce) > 0.1);
  let bodySide = 0;
  for (let element = 0; element < ELEMENTS; ++element) {
    const [lift, side] = forcesOf(FIRST_ELEMENT + element);
    assert.ok(Math.abs(lift) < 1e-12, `element ${element} lifts by ${lift}`);
    bodySide += side;
  }
  assert.ok(Math.abs(bodySide - carried) < 1e-12 * Math.abs(finForce), `${bodySide} for ${carried}`);
});

for (const aspectRatio of [1, 2])
  test(`a half model with its body of aspect ratio ${aspectRatio} on the plane of symmetry carries half of it`, () => {
  // A nose that grows to the cylinder: the body has a lift of its own on its first two elements.
  const halfWidths = [0, 0.6, 1, 1, 1, 1, 1, 1, 1];
  const whole = interferenceRunOf({ inner: 1, bothWings: true, orientation: "PlaneZy", halfWidths, aspectRatio });
  const half = interferenceRunOf({ inner: 1, symmetric: true, orientation: "PlaneZy", halfWidths, aspectRatio });
  // The lift of the nose element, 2 pi q alpha (a2^2 - a1^2), of which the half model carries half.
  const noseLift = 2 * Math.PI * PRESSURE * INCIDENCE * halfWidths[1] ** 2;
  assert.ok(Math.abs(whole.forcesOf(FIRST_ELEMENT)[0] - noseLift) < 1e-12 * noseLift);
  assert.ok(Math.abs(half.forcesOf(FIRST_ELEMENT)[0] - 0.5 * noseLift) < 1e-12 * noseLift);
  const scale = whole.forcesOf(100)[0];
  for (const id of [100, 101, 102, 103])
    assert.ok(Math.abs(half.forcesOf(id)[0] - whole.forcesOf(id)[0]) < 1e-9 * scale, `box ${id}`);
  for (let element = 0; element < ELEMENTS; ++element) {
    const [wholeLift, wholeSide] = whole.forcesOf(FIRST_ELEMENT + element);
    const [halfLift, halfSide] = half.forcesOf(FIRST_ELEMENT + element);
    assert.ok(Math.abs(halfLift - 0.5 * wholeLift) < 1e-9 * scale, `element ${element}: ${halfLift}, ${wholeLift}`);
    // Two wings that mirror each other push the body sideways as much one way as the other.
    assert.ok(Math.abs(wholeSide) < 1e-9 * scale && Math.abs(halfSide) < 1e-9 * scale, `element ${element}`);
  }
  // The doublets of the interference elements are those of the whole body in both models.
  for (let element = 0; element + 1 < TUBE_STATIONS.length; ++element) {
    const [wholeStrength] = whole.strengthsOf(FIRST_TUBE_ELEMENT + element);
    const [halfStrength] = half.strengthsOf(FIRST_TUBE_ELEMENT + element);
    assert.ok(Math.abs(halfStrength - wholeStrength) < 1e-9, `tube element ${element}`);
  }
});

// A body (the cylinder of `interferenceRunOf`) with its axis at (`bodyY`, `bodyZ`) and a wing of two by two boxes
// beside it at the height `wingZ`, from y = `wingY` to `wingY` + 0.5, both copied in each mirror of `copies` ([sy, sz]:
// the signs of y and z, [1, 1] the model itself): every copy is a wing of its own, and a body of its own unless it
// falls on a body already there, all in the same interference group, with the spans along y and the normals along z,
// so that a uniform incidence moves the copies as a symmetric mirror in the xz plane and an antisymmetric one in the
// xy plane do. `keys` gives the symmetry of AeroStaticParams. The forces and strengths are those of the copy [1, 1].
function mirroredRunOf({ bodyY = 0, bodyZ = 0, wingY, wingZ, copies = [[1, 1]], keys = [0, 0], aspectRatio = 1,
  orientation = "PlaneZy", mach = 0 }) {
  const name = `/work/bodies-mirrors-${mirroredRunOf.count = (mirroredRunOf.count ?? 0) + 1}.oos`;
  const real = (value) => Number.isInteger(value) ? `${value}.` : `${value}`;
  const bodyPlaces = new Set();
  const nodes = [];
  const cards = copies.flatMap(([sy, sz], k) => {
    const panel = 100 * (k + 1);
    const firstNode = 20 * k + 1;
    const [y1, y2] = [sy * wingY, sy * (wingY + 0.5)].sort((a, b) => a - b);
    const z = sz * wingZ;
    const wing = [`Node;${firstNode};;0.;${real(y1)};${real(z)}`, `Node;${firstNode + 1};;0.5;${real(y1)};${real(z)}`,
      `Node;${firstNode + 2};;0.5;${real(y2)};${real(z)}`, `Node;${firstNode + 3};;0.;${real(y2)};${real(z)}`,
      `AeroLiftingPanel1;${panel};10;;2;2;;;1;0.;${real(y1)};${real(z)};0.5;0.;${real(y2)};${real(z)};0.5`,
      `IdListSet1;${panel};${firstNode};${firstNode + 1};${firstNode + 2};${firstNode + 3}`,
      `AeroSurfaceSpline1;${panel + 1};${panel};${panel};${panel + 3};${panel}`];
    nodes.push(firstNode, firstNode + 1, firstNode + 2, firstNode + 3);
    const [y, zb] = [sy * bodyY + 0, sz * bodyZ + 0];
    if (bodyPlaces.has(`${y};${zb}`)) return wing;
    bodyPlaces.add(`${y};${zb}`);
    const body = FIRST_ELEMENT + 1000 * k;
    nodes.push(firstNode + 10, firstNode + 11, firstNode + 12);
    return [...wing,
      `Node;${firstNode + 10};;-200.;${real(y)};${real(zb)}`, `Node;${firstNode + 11};;0.;${real(y)};${real(zb + 0.5)}`,
      `Node;${firstNode + 12};;200.;${real(y)};${real(zb)}`,
      `AeroBody2;${body};300;;${ELEMENTS};;;304;1;-200.;${real(y)};${real(zb)};400.`,
      `IdListSet1;${51 + 1000 * k};${firstNode + 10};${firstNode + 11};${firstNode + 12}`,
      `AeroBeamSpline2;${61 + 1000 * k};${body};${body};${body + ELEMENTS - 1};${51 + 1000 * k};0.;1.;;-1.;-1.`];
  });
  oor.writeFile(name, ["[executive]", "SolutionSequence;144", "[case]", "SinglePointConstrSelection;1",
    "SubcaseStart;1", "TrimSelection;5", "[model]", "Node;1000;;0.;0.;0.",
    `RigidBodyStar;90;1000;123456;${nodes.join(";")}`,
    "SinglePointConstrList;1;123456;1000", `AeroStaticParams;;;1.;1.;1.;${keys[0]};${keys[1]}`,
    "AeroLiftingPanelProp1;10", ...cards, "AeroRigidTrimVariable;70;AngleOfAttack",
    `AeroTrim;5;${real(mach)};${PRESSURE}.;AngleOfAttack;${INCIDENCE}`,
    `AeroBodyProp2;300;${orientation};1.;${real(aspectRatio)};;;303;;1;${TUBE_STATIONS.length - 1}`,
    "AeroFactorList;303;45.;135.;225.;315.",
    `AeroFactorList;304;${TUBE_STATIONS.map((x) => real((x + 200) / 400)).join(";")}`, ""].join("\n"));
  const deck = oor.readModel(name);
  let model;
  try {
    model = solver.modelFromReader(oor, deck);
    const run = solver.run(model, "aeroelastic");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    const ids = Array.from(run.aeroelastic.boxIds);
    const subcase = run.aeroelastic.subcases[0];
    const valuesOf = (values, id) => ids.flatMap((boxId, place) => boxId === id ? [values[place]] : []);
    return { forcesOf: (id) => valuesOf(Array.from(subcase.boxForces), id),
      strengthsOf: (id) => valuesOf(Array.from(subcase.pressures), id) };
  } finally { model?.delete(); deck.delete(); }
}

// The model with its mirrors as keys gives the forces of the wing and the strengths of the tube of the whole
// configuration, and `share` of the forces of the body.
function assertMirrorsAgree(whole, part, share) {
  const scale = Math.abs(whole.forcesOf(100)[0]);
  assert.ok(scale > 0);
  for (const id of [100, 101, 102, 103])
    assert.ok(Math.abs(part.forcesOf(id)[0] - whole.forcesOf(id)[0]) < 1e-9 * scale,
      `box ${id}: ${part.forcesOf(id)[0]} for ${whole.forcesOf(id)[0]}`);
  for (let element = 0; element < ELEMENTS; ++element) {
    const wholeForces = whole.forcesOf(FIRST_ELEMENT + element);
    const partForces = part.forcesOf(FIRST_ELEMENT + element);
    for (let k = 0; k < wholeForces.length; ++k)
      assert.ok(Math.abs(partForces[k] - share * wholeForces[k]) < 1e-9 * scale,
        `element ${element}, direction ${k}: ${partForces[k]} for ${share} x ${wholeForces[k]}`);
  }
  // The strengths of the tube, to the round-off of the largest of them.
  const tubeElements = Array.from({ length: TUBE_STATIONS.length - 1 }, (_, element) => FIRST_TUBE_ELEMENT + element);
  const largest = Math.max(...tubeElements.flatMap((id) => whole.strengthsOf(id).map(Math.abs)));
  assert.ok(largest > 0);
  for (const id of tubeElements) {
    const wholeStrengths = whole.strengthsOf(id);
    const partStrengths = part.strengthsOf(id);
    for (let k = 0; k < wholeStrengths.length; ++k)
      assert.ok(Math.abs(partStrengths[k] - wholeStrengths[k]) < 1e-9 * largest,
        `tube element ${id}, direction ${k}: ${partStrengths[k]} for ${wholeStrengths[k]}`);
  }
}

test("a half model with a body beside its plane of symmetry gives the forces of the whole configuration", () => {
  // A pod three half-widths from the plane, with a wing outboard of it: the wing has an image in the mirror of the
  // pod too, and the mirror of the wing one in the pod.
  const setup = { bodyY: 3, wingY: 4.5, wingZ: 0 };
  const whole = mirroredRunOf({ ...setup, copies: [[1, 1], [-1, 1]] });
  const half = mirroredRunOf({ ...setup, keys: [1, 0] });
  assertMirrorsAgree(whole, half, 1);
});

for (const aspectRatio of [1, 2])
  test(`a model symmetric about the xy plane with its body of aspect ratio ${aspectRatio} on it carries half of it`,
    () => {
    // The body on the x axis, the wing above it: its mirror below moves the same way (key -1).
    const setup = { wingY: 1.5, wingZ: 0.5, aspectRatio };
    const whole = mirroredRunOf({ ...setup, copies: [[1, 1], [1, -1]] });
    const half = mirroredRunOf({ ...setup, keys: [0, -1] });
    assertMirrorsAgree(whole, half, 0.5);
    // The two wings push the body sideways as much one way as the other.
    for (let element = 0; element < ELEMENTS; ++element)
      assert.ok(Math.abs(half.forcesOf(FIRST_ELEMENT + element)[1]) < 1e-12, `element ${element}`);
  });

test("a model symmetric about the xy plane with a body above it gives the forces of the whole configuration", () => {
  const setup = { bodyZ: 2, wingY: 1.5, wingZ: 2, aspectRatio: 2 };
  const whole = mirroredRunOf({ ...setup, copies: [[1, 1], [1, -1]] });
  const half = mirroredRunOf({ ...setup, keys: [0, -1] });
  assertMirrorsAgree(whole, half, 1);
});

test("a quarter model with its body on both planes of symmetry carries a quarter of it", () => {
  const setup = { wingY: 1.5, wingZ: 0.5 };
  const whole = mirroredRunOf({ ...setup, copies: [[1, 1], [-1, 1], [1, -1], [-1, -1]] });
  const quarter = mirroredRunOf({ ...setup, keys: [1, -1] });
  assertMirrorsAgree(whole, quarter, 0.25);
});

test("above Mach 1, half and quarter models with bodies give the forces of the whole configuration", () => {
  const mach = 1.5;
  const above = { bodyZ: 2, wingY: 1.5, wingZ: 2, aspectRatio: 2, mach };
  assertMirrorsAgree(mirroredRunOf({ ...above, copies: [[1, 1], [1, -1]] }),
    mirroredRunOf({ ...above, keys: [0, -1] }), 1);
  const onAxis = { wingY: 1.5, wingZ: 0.5, mach };
  assertMirrorsAgree(mirroredRunOf({ ...onAxis, copies: [[1, 1], [-1, 1], [1, -1], [-1, -1]] }),
    mirroredRunOf({ ...onAxis, keys: [1, -1] }), 0.25);
});

// Two wings of two by two boxes side by side, from y = 0 to 0.5 and from 0.5 to 1, each in the interference group of
// `groups` (one wing for one group): the lift of the first.
function firstWingLiftOf(groups) {
  const name = `/work/bodies-groups-${firstWingLiftOf.count = (firstWingLiftOf.count ?? 0) + 1}.oos`;
  const real = (value) => Number.isInteger(value) ? `${value}.` : `${value}`;
  const wings = groups.flatMap((group, k) => {
    const id = 100 * (k + 1);
    const first = 4 * k + 1;
    const inner = real(0.5 * k);
    const outer = real(0.5 * k + 0.5);
    return [`Node;${first};;0.;${inner};0.`, `Node;${first + 1};;0.5;${inner};0.`,
      `Node;${first + 2};;0.5;${outer};0.`, `Node;${first + 3};;0.;${outer};0.`,
      `AeroLiftingPanel1;${id};10;;2;2;;;${group};0.;${inner};0.;0.5;0.;${outer};0.;0.5`,
      `IdListSet1;${id};${first};${first + 1};${first + 2};${first + 3}`,
      `AeroSurfaceSpline1;${id + 1};${id};${id};${id + 3};${id}`];
  });
  const nodes = groups.flatMap((_, k) => [1, 2, 3, 4].map((n) => 4 * k + n)).join(";");
  oor.writeFile(name, ["[executive]", "SolutionSequence;144", "[case]", "SinglePointConstrSelection;1",
    "SubcaseStart;1", "TrimSelection;5", "[model]", "Node;90;;0.;0.;1.", `RigidBodyStar;91;90;123456;${nodes}`,
    "SinglePointConstrList;1;123456;90", "AeroStaticParams;;;1.;1.;1.", "AeroLiftingPanelProp1;10", ...wings,
    "AeroRigidTrimVariable;70;AngleOfAttack", `AeroTrim;5;0.;${PRESSURE}.;AngleOfAttack;${INCIDENCE}`,
    ""].join("\n"));
  const deck = oor.readModel(name);
  let model;
  try {
    model = solver.modelFromReader(oor, deck);
    const run = solver.run(model, "aeroelastic");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    const ids = Array.from(run.aeroelastic.boxIds);
    const forces = Array.from(run.aeroelastic.subcases[0].boxForces);
    return [100, 101, 102, 103].reduce((sum, id) => sum + forces[ids.indexOf(id)], 0);
  } finally { model?.delete(); deck.delete(); }
}

test("lifting surfaces of different interference groups do not act on each other", () => {
  const alone = firstWingLiftOf([1]);
  // In one group the second wing carries the first one on: together they are one wing of twice the span.
  assert.ok(firstWingLiftOf([1, 1]) > 1.1 * alone);
  // In two groups each lifts as if it were alone.
  assert.ok(Math.abs(firstWingLiftOf([1, 2]) - alone) < 1e-12 * alone);
});
