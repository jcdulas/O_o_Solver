// The splines that write their structural degrees of freedom themselves: an AeroSplineEquation3 gives one component
// of one box as a combination of components of grid points, an AeroRigidSpline moves its boxes as the rigid body six
// components hold.
//
// A rigid wing that pivots on a pitch spring moves as its pivot does, so three writings of its splines are the same
// model: the surface spline of its four corners, an equation for the plunge and one for the rotation of each box from
// the pivot, and one rigid spline held by the six components of the pivot.
import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";

const CHORD = 1;
const SPAN = 2;
const PIVOT = 0.5 * CHORD;
const STRIPS = 4;
const BOXES_A_STRIP = 4;
const BOX_COUNT = STRIPS * BOXES_A_STRIP;
const TRIM_PRESSURE = 100;
const SAME = 1e-9; // the three writings reproduce a rigid motion exactly: the same numbers to rounding

function runOf(splines) {
  const name = `/work/splines-${runOf.count = (runOf.count ?? 0) + 1}.oos`;
  oor.writeFile(name, ["[executive]", "SolutionSequence;144", "[case]", "SinglePointConstrSelection;1",
    "SubcaseStart;1", "TrimSelection;5", "DivergenceSelection;7", "[model]", "Node;1;;0.;0.;0.",
    `Node;2;;${CHORD}.;0.;0.`,
    `Node;3;;${CHORD}.;${SPAN}.;0.`, `Node;4;;0.;${SPAN}.;0.`, `Node;10;;${PIVOT};${0.5 * SPAN};0.`,
    "RigidBodyStar;90;10;123456;1;2;3;4", "SinglePointConstrList;1;12346;10", "SpringDofInline;20;1000.;10;5",
    `AeroStaticParams;;;${CHORD}.;${SPAN}.;${CHORD * SPAN}.`, "AeroLiftingPanelProp1;10",
    `AeroLiftingPanel1;100;10;;${STRIPS};${BOXES_A_STRIP};;;1;0.;0.;0.;${CHORD}.;0.;${SPAN}.;0.;${CHORD}.`,
    "AeroRigidTrimVariable;70;AngleOfAttack", `AeroTrim;5;0.3;${TRIM_PRESSURE}.;AngleOfAttack;0.05`,
    "AeroDivergence;7;1;0.3", ...splines, ""].join("\n"));
  const deck = oor.readModel(name);
  let model;
  try {
    // A record the reader refuses drops its spline, and a box no spline holds stays rigid: check the reading.
    assert.deepEqual(deck.diagnostics().filter((d) => d.severity === "error"), [], "the model file is read");
    model = solver.modelFromReader(oor, deck);
    const run = solver.run(model, "aeroelastic");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    return run.aeroelastic;
  } finally { model?.delete(); deck.delete(); }
}

const SURFACE = ["IdListSet1;50;1;2;3;4", `AeroSurfaceSpline1;60;100;100;${100 + BOX_COUNT - 1};50`];

// Two equations a box: its plunge is the plunge of the pivot less the pitch of the pivot times the distance of its
// center behind it (a nose-up rotation about the span lowers what is behind), and its rotation is that of the pivot.
function equations() {
  const cards = [];
  for (let box = 0; box < BOX_COUNT; ++box) {
    const behind = (box % BOXES_A_STRIP + 0.5) * CHORD / BOXES_A_STRIP - PIVOT;
    cards.push(`AeroSplineEquation3;${200 + 2 * box};100;${100 + box};3;10;3;1.;Both;10;5;${-behind}`,
      `AeroSplineEquation3;${201 + 2 * box};100;${100 + box};5;10;5;1.`);
  }
  return cards;
}

const RIGID = [`AeroBoxList;30;100;Through;${100 + BOX_COUNT - 1}`, "AeroRigidSpline;61;100;30;Both;10;123456"];

function compare(other, reference) {
  const [a] = other.subcases;
  const [b] = reference.subcases;
  for (let j = 0; j < BOX_COUNT; ++j)
    assert.ok(Math.abs(a.pressures[j] - b.pressures[j]) < SAME * Math.abs(b.pressures[0]), `box ${j}`);
  // The coefficients on the structure: the lift goes into the held plunge of the pivot (no load of the structure,
  // whichever writing carries it there), the pitching moment onto its spring.
  const coefficients = (trim) => trim.derivatives[0].elasticRestrained;
  const largest = Math.max(...Array.from(coefficients(b), Math.abs));
  assert.ok(largest > 0);
  for (let c = 0; c < 6; ++c)
    assert.ok(Math.abs(coefficients(a)[c] - coefficients(b)[c]) < SAME * largest, `coefficient ${c + 1}`);
  assert.ok(Math.abs(coefficients(b)[2]) < SAME * largest, "no lift on the structure");
  const root = (aeroelastic) => aeroelastic.divergence[0].machs[0].dynamicPressures[0];
  assert.ok(root(reference) > 0);
  assert.ok(Math.abs(root(other) / root(reference) - 1) < SAME, `${root(other)} for ${root(reference)}`);
}

test("spline equations that write the rigid motion of a wing give the trim and the divergence of its surface spline",
  () => compare(runOf(equations()), runOf(SURFACE)));

test("a rigid spline held by the six components of the pivot gives the trim and the divergence of the surface spline",
  () => compare(runOf(RIGID), runOf(SURFACE)));

// The radial interpolation of an AeroSurfaceSpline4 with a Wendland function carries a rigid motion exactly, as the
// plate spline does: on the rigid wing the two are the same model.
const radial = (functionKind) => ["IdListSet1;50;1;2;3;4", `AeroBoxList;30;100;Through;${100 + BOX_COUNT - 1}`,
  `AeroSurfaceSpline4;60;100;30;50;0.;RigidSurfaceSpline;Both;;;${functionKind};1.5`];

test("the radial interpolation of a surface spline is the plate spline on a rigid wing, with either function", () => {
  const reference = runOf(SURFACE);
  for (const functionKind of ["WendlandFunction2", "WendlandFunction0"])
    compare(runOf(radial(functionKind)), reference);
});

// The radial interpolation of a beam spline carries the rigid motions exactly, as the beam spline does: on the rigid
// wing a beam spline along its leading edge, its two ends turned and their slopes attached, is the surface spline.
// Its core radius is shorter than the edge: each end moves the boxes near it, the polynomial part every box.
const radialBeam = (functionKind) => ["IdListSet1;51;1;4", `AeroBoxList;30;100;Through;${100 + BOX_COUNT - 1}`,
  `AeroBeamSpline5;61;100;30;51;0.;1.;;0.;0.;Both;RigidSurfaceSpline;${functionKind};1.5`];

test("the radial interpolation of a beam spline is the surface spline on a rigid wing, with either function", () => {
  const reference = runOf(SURFACE);
  for (const functionKind of ["WendlandFunction2", "WendlandFunction0"])
    compare(runOf(radialBeam(functionKind)), reference);
});

// The finite plate spline carries a rigid motion exactly too: the plate through the four corners of the rigid wing
// has no bending energy, so it is their plane.
const FINITE = ["IdListSet1;50;1;2;3;4", `AeroSurfaceSpline1;60;100;100;${100 + BOX_COUNT - 1};50;0.;` +
  "FiniteSurfaceSpline;Both;4;6"];

test("the finite plate spline is the infinite plate spline on a rigid wing", () =>
  compare(runOf(FINITE), runOf(SURFACE)));

test("a spline equation on a component a box does not have, and a rigid spline its points do not hold, are refused",
  () => {
    assert.throws(() => runOf(["AeroSplineEquation3;200;100;100;4;10;3;1."]),
      /AeroSplineEquation3 200[^\n]*expected the component 3[^\n]*found 4/);
    // The three translations of one point twice hold no rotation.
    assert.throws(() => runOf([...RIGID.slice(0, 1), "AeroRigidSpline;61;100;30;Both;10;123;10;123"]),
      /AeroRigidSpline 61[^\n]*do not hold a rigid body/);
  });
