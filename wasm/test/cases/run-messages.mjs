// What a run says about itself when its answer may not be the one expected:
// - a parameter of the model and a selection of a subcase that no analysis reads;
// - the twist of Bar2, which have no inertia about their axis, and the parameter Bar2TorsionalInertia that gives it;
// - an eigenvalue below zero, which a stiffness that is not positive semi-definite gives;
// - a buckling analysis without a load factor;
// - forces at points of solids of the mixed formulation, whose strain energy grows with the refinement.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { solver } from "../helpers/runtime.mjs";
import { real, withModel } from "../helpers/static-models.mjs";

const COUNT = 8, LENGTH = 1, TIP = COUNT + 1;
const SECTION = { area: 4e-4, inertia: 1.3e-8, torsion: 2e-8 };
const MATERIAL = { E: 2.1e11, nu: 0.3, density: 7850 };

// A cantilever along X of COUNT bars, `bulk` added to it.
function deck({ solution, control = [], bulk = [], card = "Bar2" }) {
  const { area, inertia, torsion } = SECTION;
  const records = [`IsoMat;1;${real(MATERIAL.E)};;${MATERIAL.nu};${real(MATERIAL.density)}`, card === "Bar2"
    ? `BarProp;1;1;${area};${inertia};${inertia};${torsion}` : `BeamProp;1;1;${area};${inertia};${inertia};;${torsion}`];
  for (let i = 0; i <= COUNT; ++i) records.push(`Node;${i + 1};;${real((LENGTH * i) / COUNT)};0.;0.`);
  for (let i = 0; i < COUNT; ++i) records.push(`${card};${i + 1};1;${i + 1};${i + 2};0.;;0.;1.`);
  return ["[executive]", `SolutionSequence;${solution}`, "[case]", "SinglePointConstrSelection;1", ...control,
    "[model]", ...records, "SinglePointConstrList;1;123456;1", ...bulk, ""].join("\n");
}
const MODES = { solution: 103, control: ["EigenMethodSelection;6", "SubcaseStart;1"] };
const BUCKLING = { solution: 105,
  control: ["SubcaseStart;1", "StaticLoadSelection;2", "SubcaseStart;2", "EigenMethodSelection;6"] };
const STATICS = { solution: 101, control: ["SubcaseStart;1", "StaticLoadSelection;2", "DisplacementOutput;All"] };
const codesOf = (run) => run.diagnostics.map((d) => d.code);
const messageOf = (run, code) => run.diagnostics.find((d) => d.code === code)?.message ?? "";

test("a parameter that no analysis reads is said once, by its name", () => {
  const bulk = [`PointForceLoad;2;${TIP};;1.;0.;0.;1.`];
  withModel(deck({ ...STATICS, bulk: [...bulk, "Parameter;NotAParameter;3"] }), (model) => {
    const run = solver.run(model, "statics");
    assert.equal(codesOf(run).filter((c) => c === "parameter-not-read").length, 1);
    assert.match(messageOf(run, "parameter-not-read"), /NotAParameter/);
  });
  withModel(deck({ ...STATICS, bulk: [...bulk, "Parameter;WeightToMass;1."] }),
    (model) => assert.ok(!codesOf(solver.run(model, "statics")).includes("parameter-not-read")));
});

test("the twist of Bar2 has an inertia on request", () => {
  const roots = (run) => run.eigenvalues[0].rows.map((row) => row.cycles);
  const bulk = ["LanczosEigenMethod;6;;;20", "Parameter;CoupledMass;1"];
  // The first torsional mode of a clamped bar: √(G·J/(ρ·I_p))/(4·L).
  const shear = MATERIAL.E / (2 * (1 + MATERIAL.nu));
  const twist = Math.sqrt((shear * SECTION.torsion) / (MATERIAL.density * 2 * SECTION.inertia)) / (4 * LENGTH);
  const hasTwist = (run) => roots(run).some((f) => Math.abs(f - twist) < 5e-3 * twist);
  withModel(deck({ ...MODES, bulk }), (model) => {
    const run = solver.run(model, "modes");
    assert.ok(codesOf(run).includes("bar-without-torsional-inertia"));
    assert.ok(!hasTwist(run), "no torsional mode without the inertia");
  });
  withModel(deck({ ...MODES, bulk: [...bulk, "Parameter;Bar2TorsionalInertia;Polar"] }), (model) => {
    const run = solver.run(model, "modes");
    assert.ok(!codesOf(run).includes("bar-without-torsional-inertia"));
    assert.ok(hasTwist(run), `the torsional mode at ${twist} Hz in ${roots(run)}`);
  });
  withModel(deck({ ...MODES, bulk: [...bulk, "Parameter;Bar2TorsionalInertia;Other"] }),
    (model) => assert.throws(() => solver.run(model, "modes"), /Bar2TorsionalInertia/));
  withModel(deck({ ...MODES, card: "Beam2", bulk }),
    (model) => assert.ok(!codesOf(solver.run(model, "modes")).includes("bar-without-torsional-inertia")));
});

test("an eigenvalue below zero is a warning, a rigid-body mode is not", () => {
  const method = "LanczosEigenMethod;6;;;4";
  withModel(deck({ ...MODES, bulk: [method, `SpringDofInline;90;-1.e6;${TIP};2`] }),
    (model) => assert.ok(codesOf(solver.run(model, "modes")).includes("negative-eigenvalue")));
  const free = deck({ ...MODES, card: "Beam2", bulk: ["LanczosEigenMethod;6;;;10"] })
    .replace("SinglePointConstrList;1;123456;1\n", "").replace("SinglePointConstrSelection;1\n", "");
  withModel(free, (model) => {
    const run = solver.run(model, "modes");
    assert.ok(run.eigenvalues[0].rows.filter((row) => Math.abs(row.cycles) < 0.1).length === 6, "six rigid modes");
    assert.ok(!codesOf(run).includes("negative-eigenvalue"));
  });
});

test("a buckling analysis without a load factor says so", () => {
  const bulk = [`PointForceLoad;2;${TIP};;1.;1.;0.;0.`];
  // In tension, over positive factors alone: an information. With a preload in the springs alone: a warning.
  for (const [extra, severity] of [[["BucklingEigenMethod;6;;0.1;10."], "information"],
    [["LanczosEigenMethod;6;;;2", `SinglePointConstrList;1;1;${TIP}`], "warning"]])
    withModel(deck({ ...BUCKLING, bulk: [...bulk, ...extra] }), (model) => {
      const run = solver.run(model, "buckling");
      assert.equal(run.eigenvalues.at(-1).rows.length, 0);
      assert.equal(run.diagnostics.find((d) => d.code === "no-buckling-mode")?.severity, severity);
    });
});

test("forces at points of mixed solids are said", () => {
  const records = ["SolidHexa;1;1;1;2;3;4;5;6;7;8", "SolidProp;1;1", "IsoMat;1;1000.;;0.3",
    ...[[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]
      .map((x, i) => `Node;${i + 1};;${x.map(real).join(";")}`),
    "SinglePointConstrList;1;123;1;2;3;4", "PointForceLoad;2;7;;1.;1.;0.;0."];
  for (const [formulation, isSaid] of [["MixedHybridFormulation", true], ["ClassicFormulation", false]]) {
    const text = ["[executive]", "SolutionSequence;101", "[case]", "SinglePointConstrSelection;1",
      "SubcaseStart;1", "StaticLoadSelection;2", "[model]", ...records,
      `Parameter;ElementFormulation;${formulation}`, "Parameter;GeometryDeclarations;Given", ""].join("\n");
    withModel(text, (model) =>
      assert.equal(codesOf(solver.run(model, "statics")).includes("point-forces-on-solids"), isSaid, formulation));
  }
});
