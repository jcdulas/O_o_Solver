// The modes and the buckling of a structure that rotates about an axis at the speed Ω, in the rotating frame and without
// the gyroscopic forces: the centrifugal forces stiffen it through their stresses and soften it across the axis by
// −Ω²·M, because they grow with the distance to the axis.
// - A mass m held by a rod of length L at the radius a + L: along the rod ω² = k/m − Ω² (its divergence at Ω² = k/m is
//   the load factor of a buckling analysis), across it in the plane of rotation ω² = Ω²·a/L (the centrifugal pendulum:
//   J. P. Den Hartog, "Mechanical Vibrations", 4th edition, 1956, section 3.3), along the axis ω² = Ω²·(a + L)/L.
// - A uniform beam turning about its root: the flapping frequency of A. D. Wright, C. E. Smith, R. W. Thresher and
//   J. L. C. Wang, "Vibration modes of centrifugally stiffened beams", J. Appl. Mech. 49, 1982, pp. 197-202
//   (µ1 = 4.1373 at Ω·√(ρA·L⁴/EI) = 2, 7.3604 at 6), and in the plane of rotation µ² less the square of that speed.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";
import { real, withModel } from "../helpers/static-models.mjs";

const FORMULATIONS = ["ClassicFormulation", "MixedHybridFormulation"];
const formulationCards = (name) => [`Parameter;ElementFormulation;${name}`, "Parameter;GeometryDeclarations;Given"];
function within(actual, expected, tolerance, what) {
  assert.ok(Math.abs(actual - expected) <= tolerance * Math.abs(expected), `${what}: ${actual}, expected ${expected}`);
}
const rootsOf = (run) => run.eigenvalues.at(-1).rows;
const codesOf = (run) => run.diagnostics.map((d) => d.code);
const rotation = (speed, point = 0) => `RotationalForceLoad;2;${point};;${real(speed / (2 * Math.PI))};0.;0.;1.`;
const MODES = ["SubcaseStart;1", "StaticLoadSelection;2", "SubcaseStart;2", "EigenMethodSelection;6",
  "StaticSubcaseSelection;1"];
const BUCKLING = ["SubcaseStart;1", "StaticLoadSelection;2", "SubcaseStart;2", "EigenMethodSelection;6"];
const deckOf = (solution, control, records) => ["[executive]", `SolutionSequence;${solution}`, "[case]",
  "SinglePointConstrSelection;1", ...control, "[model]", ...records, ""].join("\n");

// The mass on its rod along X, held in the components `held` (units: N, m, kg).
const PENDULUM = { stiffness: 4.0e6, mass: 2, hub: 0.4, length: 1.1 };
function pendulumDeck(solution, speed, { held = "456", bulk = [], added = 0, factor = 1 } = {}) {
  const { stiffness, mass, hub, length } = PENDULUM;
  return deckOf(solution, solution === 103 ? MODES : BUCKLING, ["IsoMat;1;2.e11;;0.3",
    `RodProp;1;1;${real((stiffness * length) / 2e11)}`, `Node;1;;${real(hub)};0.;0.`, `Node;2;;${real(hub + length)};0.;0.`,
    "Rod2;1;1;1;2", `PointMassInertia;2;2;;${real((mass - added) / factor)}`, "SinglePointConstrList;1;123456;1",
    `SinglePointConstrList;1;${held};2`, rotation(speed), "LanczosEigenMethod;6;;;3", ...bulk]);
}

test("a mass held by a rod on a rotating hub", () => {
  const { stiffness, mass, hub, length } = PENDULUM;
  const speed = 600, softened = stiffness / mass - speed ** 2;
  // The rod is given by its length at rest: the tension is m·Ω²·(a + L).
  const expected = [(speed ** 2 * hub) / length, (speed ** 2 * (hub + length)) / length, softened];
  for (const eigenSolver of [undefined, "outOfCore", "substructuring"])
    withModel(pendulumDeck(103, speed), (model) => {
      const run = solver.run(model, "modes", eigenSolver ? { eigenSolver } : {});
      assert.ok(codesOf(run).includes("rotation-softening"), "said");
      rootsOf(run).forEach((row, k) => within(row.eigenvalue, expected[k], 1e-9, `${eigenSolver} root ${k + 1}`));
    });
  // In the units of weights (WeightToMass) and with forces that do not change.
  withModel(pendulumDeck(103, speed, { factor: 0.5, bulk: ["Parameter;WeightToMass;0.5"] }), (model) =>
    rootsOf(solver.run(model, "modes")).forEach((row, k) => within(row.eigenvalue, expected[k], 1e-9, `root ${k + 1}`)));
  withModel(pendulumDeck(103, speed, { bulk: ["Parameter;FollowerStiffness;No"] }), (model) => {
    const run = solver.run(model, "modes"), tension = (speed ** 2 * (hub + length)) / length;
    assert.ok(!codesOf(run).includes("rotation-softening"), "left out");
    rootsOf(run).forEach((row, k) => within(row.eigenvalue, [tension, tension, stiffness / mass][k], 1e-9, `${k + 1}`));
  });
});

test("the speed at which a mass on a rotating spring flies away", () => {
  const { stiffness, mass } = PENDULUM;
  for (const eigenSolver of [undefined, "outOfCore", "substructuring"])
    withModel(pendulumDeck(105, 100, { held: "23456" }), (model) =>
      within(rootsOf(solver.run(model, "buckling", eigenSolver ? { eigenSolver } : {}))[0].eigenvalue,
        stiffness / mass / 100 ** 2, 1e-9, `${eigenSolver} load factor`));
});

// A cantilever along X turning about Z through its root, of section `side` × `side` (units: N, mm, t).
const BLADE = { E: 2.1e5, density: 7.85e-9, length: 1000, side: 20 };
const unitSpeed = Math.sqrt((BLADE.E * BLADE.side ** 2) / (12 * BLADE.density * BLADE.length ** 4));
function bladeDeck(kind, speed, { count, bulk, frame = "" }) {
  const { E, density, length, side } = BLADE, inertia = side ** 4 / 12, half = side / 2;
  const records = [`IsoMat;1;${real(E)};;0.;${real(density)}`, "Parameter;CoupledMass;1", "LanczosEigenMethod;6;;;2",
    rotation(speed), "Parameter;AutoSpc;Yes", ...bulk];
  const corners = kind === "SolidHexa" ? [[-half, -half], [half, -half], [half, half], [-half, half]]
    : kind === "ShellQuad4" ? [[0, -half], [0, half]] : [[0, 0]];
  const node = (i, k) => 1 + i * corners.length + k;
  if (kind === "Bar2") records.push(`BarProp;1;1;${side ** 2}.;${inertia};${inertia};${inertia}`);
  else if (kind === "Beam2") records.push(`BeamProp;1;1;${side ** 2}.;${inertia};${inertia};;${inertia}`);
  else if (kind === "ShellQuad4") records.push(`ShellProp;1;1;${side}.;1;;1`);
  else records.push("SolidProp;1;1");
  if (frame) records.push("RectFrameByPoints;7;;0.;0.;0.;0.48;0.6;0.64;1.;0.;0.");
  for (let i = 0; i <= count; ++i) {
    corners.forEach(([y, z], k) =>
      records.push(`Node;${node(i, k)};;${real((length * i) / count)};${real(y)};${real(z)};${i > 0 ? frame : ""}`));
    if (i === count) break;
    const near = corners.map((_, k) => node(i, k)), far = corners.map((_, k) => node(i + 1, k));
    if (kind === "SolidHexa") records.push(`SolidHexa;${i + 1};1;${[...near, ...far].join(";")}`);
    else if (kind === "ShellQuad4") records.push(`ShellQuad4;${i + 1};1;${near[0]};${far[0]};${far[1]};${near[1]}`);
    else records.push(`${kind};${i + 1};1;${near[0]};${far[0]};0.;;1.;0.`);
  }
  records.push(`SinglePointConstrList;1;${kind === "SolidHexa" ? 123 : 123456};${corners.map((_, k) => node(0, k)).join(";")}`);
  return deckOf(103, MODES, records);
}
for (const formulation of FORMULATIONS)
  for (const kind of ["Bar2", "Beam2", "ShellQuad4", "SolidHexa"])
    test(`${formulation}: a rotating blade of ${kind}`, () => {
      const isClassic = formulation === "ClassicFormulation";
      const count = isClassic ? (kind === "SolidHexa" ? 40 : 20) : (kind === "SolidHexa" ? 2 : 8);
      // Once with the displacements of the grid points in an inclined system.
      for (const [ratio, flapping, frame] of [[2, 4.1373, ""], [6, 7.3604, 7]]) {
        const inPlane = Math.sqrt(flapping ** 2 - ratio ** 2);
        withModel(bladeDeck(kind, ratio * unitSpeed, { count, frame, bulk: formulationCards(formulation) }), (model) => {
          const rows = rootsOf(solver.run(model, "modes"));
          within(Math.sqrt(rows[0].eigenvalue) / unitSpeed, inPlane, 1e-2, `lagging at ${ratio}`);
          within(Math.sqrt(rows[1].eigenvalue) / unitSpeed, flapping, 1e-2, `flapping at ${ratio}`);
        });
      }
    });

test("a rotating plate with its masses, condensed", () => {
  // A cantilever plate of ShellQuad4 in the plane of rotation, masses on some of its grid points.
  const nx = 16, ny = 8, node = (i, j) => 1 + i + (nx + 1) * j, speed = 300;
  const records = ["IsoMat;1;210000.;;0.3;7.85e-9", "ShellProp;1;1;4.;1;;1", "LanczosEigenMethod;6;;;4", rotation(speed),
    `SinglePointConstrList;1;123456;${Array.from({ length: ny + 1 }, (_, j) => node(0, j)).join(";")}`];
  for (let j = 0; j <= ny; ++j)
    for (let i = 0; i <= nx; ++i) {
      records.push(`Node;${node(i, j)};;${real(100 + 50 * i)};${real(50 * j)};0.`);
      if (i % 4 === 2 && j % 3 === 1) records.push(`PointMassInertia;${1000 + node(i, j)};${node(i, j)};;2.e-4;10.;0.;5.`);
      if (i < nx && j < ny)
        records.push(`ShellQuad4;${1 + i + nx * j};1;${node(i, j)};${node(i + 1, j)};${node(i + 1, j + 1)};${node(i, j + 1)}`);
    }
  oor.writeFile("/work/plate.oos", deckOf(103, MODES, records));
  const deck = oor.readModel("/work/plate.oos", { strict: true });
  const model = solver.modelFromReader(oor, deck, { condensation: { units: "automatic", maxUnitBytes: 200000 } });
  try {
    const full = rootsOf(solver.run(model, "modes"));
    for (const options of [{ eigenSolver: "outOfCore" }, { eigenSolver: "substructuring" },
      { condensation: { units: "all", modeCount: 40 } }]) {
      const run = solver.run(model, "modes", options);
      rootsOf(run).forEach((row, k) =>
        within(row.eigenvalue, full[k].eigenvalue, 1e-5, `${JSON.stringify(options)} ${k + 1}`));
    }
  } finally { model.delete(); deck.delete(); }
});
