// Eigenvalue analyses under a preload that stays constant, and under a pressure that follows its surface:
// - normal modes of a prestressed structure (StaticSubcaseSelection in SOL 103) against the beam-column formula
//   f = (k/2L)·√((EI·(kπ/L)² + N)/(ρA)) (S. Timoshenko, D. H. Young and W. Weaver, "Vibration Problems in Engineering",
//   4th edition, Wiley, 1974, section 5.10), a string (EI = 0) included, on the three eigenvalue solvers and on the
//   condensed path;
// - buckling with a constant preload (the variant Preload): a constant tension N0 raises the Euler load by N0;
// - a ring under external pressure: 3·EI/R³ when the pressure stays normal to the ring, 4·EI/R³ when it keeps its
//   direction (S. P. Timoshenko and J. M. Gere, "Theory of Elastic Stability", 2nd edition, 1961, section 7.6).

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";
import { real, withModel } from "../helpers/static-models.mjs";

const FORMULATIONS = ["ClassicFormulation", "MixedHybridFormulation"];
const mixedCards = (formulation) => [`Parameter;ElementFormulation;${formulation}`, "Parameter;GeometryDeclarations;Given"];
function within(actual, expected, tolerance, what) {
  assert.ok(Math.abs(actual - expected) <= tolerance * Math.abs(expected), `${what}: ${actual}, expected ${expected}`);
}
const rootsOf = (run) => run.eigenvalues.at(-1).rows;
const codesOf = (run) => run.diagnostics.map((d) => d.code);

// A beam on two supports along X (units: N, m), in `count` elements: load set 2 an axial force N, 3 a unit compression.
const BEAM = { E: 2.1e11, density: 7850, length: 2, side: 0.02 };
BEAM.area = BEAM.side ** 2;
BEAM.inertia = BEAM.side ** 4 / 12;
BEAM.euler = (Math.PI ** 2 * BEAM.E * BEAM.inertia) / BEAM.length ** 2;
function frequency(k, axial, bending = BEAM.E * BEAM.inertia) {
  const q = (k * Math.PI) / BEAM.length;
  return (q / (2 * Math.PI)) * Math.sqrt((bending * q * q + axial) / (BEAM.density * BEAM.area));
}
function beamDeck({ card = "Bar2", solution, control, axial, bulk = [] }) {
  const { E, density, length, area, inertia } = BEAM;
  const count = 20, records = [`IsoMat;1;${real(E)};;0.3;${real(density)}`];
  records.push(card === "Rod2" ? `RodProp;1;1;${area}` : card === "Beam2"
    ? `BeamProp;1;1;${area};${inertia};${inertia};;${inertia}` : `BarProp;1;1;${area};${inertia};${inertia};${inertia}`);
  for (let i = 0; i <= count; ++i) records.push(`Node;${i + 1};;${real((length * i) / count)};0.;0.`);
  for (let i = 0; i < count; ++i)
    records.push(`${card};${i + 1};1;${i + 1};${i + 2}${card === "Rod2" ? "" : ";0.;;0.;1."}`);
  records.push("SinglePointConstrList;1;13;1", `SinglePointConstrList;1;3;${count + 1}`,
    `SinglePointConstrList;1;${card === "Rod2" ? 2 : 246};1;Through;${count + 1}`, "Parameter;CoupledMass;1",
    `PointForceLoad;2;${count + 1};;1.;${real(axial)};0.;0.`, `PointForceLoad;3;${count + 1};;1.;-1.;0.;0.`,
    "LanczosEigenMethod;6;;;3", ...bulk);
  return ["[executive]", `SolutionSequence;${solution}`, "[case]", "SinglePointConstrSelection;1", ...control, "[model]",
    ...records, ""].join("\n");
}
const PRESTRESSED = ["SubcaseStart;1", "StaticLoadSelection;2", "SubcaseStart;2", "EigenMethodSelection;6",
  "StaticSubcaseSelection;1"];
const modes = (options) => beamDeck({ solution: 103, control: PRESTRESSED, axial: 3 * BEAM.euler, ...options });

for (const formulation of FORMULATIONS)
  for (const card of ["Bar2", "Beam2"])
    test(`${formulation}: the frequencies of a ${card} in tension and in compression`, () => {
      for (const axial of [3 * BEAM.euler, -0.5 * BEAM.euler])
        withModel(modes({ card, axial, bulk: mixedCards(formulation) }), (model) =>
          rootsOf(solver.run(model, "modes")).forEach((row, k) =>
            within(row.cycles, frequency(k + 1, axial), 1.5e-3, `mode ${k + 1} under ${axial}`)));
    });

test("a string in tension has its stiffness from the tension alone", () => {
  withModel(modes({ card: "Rod2" }), (model) => {
    const rows = rootsOf(solver.run(model, "modes"));
    rows.forEach((row, k) => within(row.cycles, frequency(k + 1, 3 * BEAM.euler, 0), 1e-2, `mode ${k + 1}`));
  });
});

test("the static subcase of a prestress gives its results and no mode", () => {
  // The method in the global section reaches the static subcase too, which the other subcase names.
  const control = ["EigenMethodSelection;6", "DisplacementOutput;All", "SubcaseStart;1", "StaticLoadSelection;2",
    "SubcaseStart;2", "StaticSubcaseSelection;1;Preload"];
  withModel(modes({ control }), (model) => {
    const run = solver.run(model, "modes");
    assert.deepEqual(run.eigenvalues.map((table) => table.subcase), [2]);
    within(rootsOf(run)[0].cycles, frequency(1, 3 * BEAM.euler), 1e-3, "first mode");
    const statics = run.nodalTables.find((table) => table.kind === "displacements" && table.subcase === 1);
    within(statics.values[20 * 6], (3 * BEAM.euler * BEAM.length) / (BEAM.E * BEAM.area), 1e-9, "elongation");
  });
  // Two different static subcases have no meaning without a load factor; an unknown one is refused.
  const two = ["SubcaseStart;1", "StaticLoadSelection;2", "SubcaseStart;3", "StaticLoadSelection;3", "SubcaseStart;2",
    "EigenMethodSelection;6", "StaticSubcaseSelection;1;Buckling", "StaticSubcaseSelection;3;Preload"];
  withModel(modes({ control: two }), (model) => assert.throws(() => solver.run(model, "modes"), /names the static/));
  withModel(modes({ control: ["SubcaseStart;2", "EigenMethodSelection;6", "StaticSubcaseSelection;7"] }),
    (model) => assert.throws(() => solver.run(model, "modes"), /names no static subcase/));
});

test("a prestress beyond the buckling load is a warning", () => {
  withModel(modes({ axial: -2 * BEAM.euler }), (model) => {
    const run = solver.run(model, "modes");
    const warning = run.diagnostics.find((d) => d.code === "negative-eigenvalue");
    assert.match(warning?.message ?? "", /buckles under the prestress of subcase 1/);
  });
});

test("the prestressed modes of the eigenvalue solvers of large models", () => {
  for (const eigenSolver of ["outOfCore", "substructuring"])
    withModel(modes({}), (model) => {
      const rows = rootsOf(solver.run(model, "modes", { eigenSolver }));
      rows.forEach((row, k) => within(row.cycles, frequency(k + 1, 3 * BEAM.euler), 1e-3, `${eigenSolver} ${k + 1}`));
    });
});

for (const formulation of FORMULATIONS)
  test(`${formulation}: a constant tension raises the buckling load`, () => {
    const control = ["SubcaseStart;1", "StaticLoadSelection;3", "SubcaseStart;3", "StaticLoadSelection;2",
      "SubcaseStart;2", "EigenMethodSelection;6", "StaticSubcaseSelection;1", "StaticSubcaseSelection;3;Preload"];
    withModel(beamDeck({ solution: 105, control, axial: 3 * BEAM.euler, bulk: mixedCards(formulation) }), (model) => {
      within(rootsOf(solver.run(model, "buckling"))[0].eigenvalue, 4 * BEAM.euler, 1e-4, "load factor");
      for (const eigenSolver of ["outOfCore", "substructuring"])
        within(rootsOf(solver.run(model, "buckling", { eigenSolver }))[0].eigenvalue, 4 * BEAM.euler, 1e-4, eigenSolver);
    });
  });

// A plate on four simple supports in `nx` × `ny` ShellQuad4, stretched along X by load set 4 and along Y by 2, and
// compressed along X by 3: the modes and the buckling of the whole model and of its condensed units.
function plateDeck(solution, control) {
  const a = 1200, b = 600, t = 4, nx = 16, ny = 8, node = (i, j) => 1 + i + (nx + 1) * j;
  const records = ["IsoMat;1;210000.;;0.3;7.85e-9", `ShellProp;1;1;${real(t)};1;;1`, "Parameter;CoupledMass;1",
    "LanczosEigenMethod;6;;;4"];
  const held = new Set(), left = [], bottom = [];
  for (let j = 0; j <= ny; ++j)
    for (let i = 0; i <= nx; ++i) {
      records.push(`Node;${node(i, j)};;${real((a * i) / nx)};${real((b * j) / ny)};0.`);
      if (i === 0 || i === nx || j === 0 || j === ny) held.add(node(i, j));
      if (i === 0) left.push(node(i, j));
      if (j === 0) bottom.push(node(i, j));
      const alongX = i === nx ? (b / ny) * (j % ny === 0 ? 0.5 : 1) : 0;
      const alongY = j === ny ? (a / nx) * (i % nx === 0 ? 0.5 : 1) : 0;
      if (alongX > 0) records.push(`PointForceLoad;3;${node(i, j)};;${real(-alongX)};1.;0.;0.`,
        `PointForceLoad;4;${node(i, j)};;${real(100 * alongX)};1.;0.;0.`);
      if (alongY > 0) records.push(`PointForceLoad;2;${node(i, j)};;${real(60 * alongY)};0.;1.;0.`);
      if (i < nx && j < ny)
        records.push(`ShellQuad4;${1 + i + nx * j};1;${node(i, j)};${node(i + 1, j)};${node(i + 1, j + 1)};${node(i, j + 1)}`);
    }
  records.push(`SinglePointConstrList;1;3;${[...held].join(";")}`, `SinglePointConstrList;1;1;${left.join(";")}`,
    `SinglePointConstrList;1;2;${bottom.join(";")}`);
  return ["[executive]", `SolutionSequence;${solution}`, "[case]", "SinglePointConstrSelection;1", ...control, "[model]",
    ...records, ""].join("\n");
}
test("the prestressed modes and the constant preload of a condensed plate", () => {
  const cases = [["modes", plateDeck(103, ["SubcaseStart;1", "StaticLoadSelection;4", "SubcaseStart;2",
    "EigenMethodSelection;6", "StaticSubcaseSelection;1"])],
  ["buckling", plateDeck(105, ["SubcaseStart;1", "StaticLoadSelection;3", "SubcaseStart;2", "StaticLoadSelection;2",
    "SubcaseStart;3", "EigenMethodSelection;6", "StaticSubcaseSelection;1", "StaticSubcaseSelection;2;Preload"])]];
  for (const [analysis, text] of cases) {
    oor.writeFile("/work/plate.oos", text);
    const deck = oor.readModel("/work/plate.oos", { strict: true });
    const model = solver.modelFromReader(oor, deck, { condensation: { units: "automatic", maxUnitBytes: 200000 } });
    try {
      const full = rootsOf(solver.run(model, analysis));
      const run = solver.run(model, analysis, { condensation: { units: "all", modeCount: 12 } });
      assert.ok(run.condensation.condensedUnits.length > 1, "several units");
      rootsOf(run).forEach((row, k) => within(row.eigenvalue, full[k].eigenvalue, 2e-3, `${analysis} ${k + 1}`));
    } finally { model.delete(); deck.delete(); }
  }
});

// A quarter of a ring of radius R and of section w × t in `count` elements, symmetric at both ends, plane strain left
// out by ν = 0, under a unit external pressure.
const RING = { E: 2.1e5, radius: 100, thickness: 1, width: 5 };
RING.unit = (RING.E * RING.thickness ** 3) / 12 / RING.radius ** 3;
function ringDeck(kind, count, bulk) {
  const { E, radius, thickness, width } = RING;
  const isSolid = kind === "SolidHexa";
  const corners = isSolid ? [[-0.5, 0], [0.5, 0], [0.5, 1], [-0.5, 1]] : [[0, 0], [0, 1]];
  const node = (i, k) => 1 + i * corners.length + k;
  const records = [`IsoMat;1;${real(E)};;0.`, isSolid ? "SolidProp;1;1" : `ShellProp;1;1;${real(thickness)};1`,
    "LanczosEigenMethod;6;;;2"];
  for (let i = 0; i <= count; ++i) {
    const angle = (i * Math.PI) / 2 / count;
    corners.forEach(([r, z], k) => {
      const at = radius + thickness * r;
      records.push(`Node;${node(i, k)};;${real(i === count ? 0 : at * Math.cos(angle))};${real(at * Math.sin(angle))};` +
        `${real(width * z)}`, `SinglePointConstrList;1;${isSolid ? 3 : 345};${node(i, k)}`);
      if (i === 0) records.push(`SinglePointConstrList;1;${isSolid ? 2 : 26};${node(i, k)}`);
      if (i === count) records.push(`SinglePointConstrList;1;${isSolid ? 1 : 16};${node(i, k)}`);
    });
    if (i === count) break;
    if (isSolid)
      records.push(`SolidHexa;${i + 1};1;${[0, 1, 2, 3].map((k) => node(i, k)).join(";")};` +
        `${[0, 1, 2, 3].map((k) => node(i + 1, k)).join(";")}`,
      `FacePressureLoad;2;${i + 1};1.;;;;${node(i, 1)};${node(i + 1, 2)}`);
    else
      records.push(`ShellQuad4;${i + 1};1;${node(i, 0)};${node(i + 1, 0)};${node(i + 1, 1)};${node(i, 1)}`,
        `ShellPressureLoad;2;-1.;${i + 1}`);
  }
  return ["[executive]", "SolutionSequence;105", "[case]", "SinglePointConstrSelection;1", "SubcaseStart;1",
    "StaticLoadSelection;2", "SubcaseStart;2", "EigenMethodSelection;6", "[model]", ...records, ...bulk, ""].join("\n");
}
for (const formulation of FORMULATIONS)
  for (const kind of ["ShellQuad4", "SolidHexa"])
    test(`${formulation}: a ring of ${kind} under external pressure`, () => {
      const isClassic = formulation === "ClassicFormulation", isSolid = kind === "SolidHexa";
      const count = isClassic ? (isSolid ? 80 : 30) : 8;
      withModel(ringDeck(kind, count, mixedCards(formulation)), (model) => {
        const run = solver.run(model, "buckling");
        assert.ok(codesOf(run).includes("pressure-follows-surface"));
        within(rootsOf(run)[0].eigenvalue, 3 * RING.unit, 1e-2, "a pressure that follows the ring");
      });
      withModel(ringDeck(kind, count, [...mixedCards(formulation), "Parameter;FollowerStiffness;No"]), (model) => {
        const run = solver.run(model, "buckling");
        assert.ok(!codesOf(run).includes("pressure-follows-surface"));
        within(rootsOf(run)[0].eigenvalue, 4 * RING.unit, 1.5e-2, "a pressure of fixed direction");
      });
    });
