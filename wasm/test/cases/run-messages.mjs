// What a run says about itself when its answer may not be the one expected:
// - a parameter of the model and a selection of a subcase that no analysis reads;
// - the twist of Bar2, which have no inertia about their axis, and the parameter Bar2TorsionalInertia that gives it;
// - an eigenvalue below zero, which a stiffness that is not positive semi-definite gives;
// - a buckling analysis without a load factor, normal modes without a mode;
// - shells whose transverse shear stiffness is next to nothing, whose bending modes are missing;
// - one problem of several elements, listed once;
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
  // Those of the ModelParams cards too, where OffsetDefinition alone is read.
  withModel(deck({ ...STATICS, bulk: [...bulk, "ModelParams;NotOneEither;3;OffsetDefinition;ElemOffsetZ"] }),
    (model) => {
      const said = solver.run(model, "statics").diagnostics.filter((d) => d.code === "parameter-not-read");
      assert.equal(said.length, 1);
      assert.equal(said[0].card, "ModelParams");
      assert.match(said[0].message, /\(1\): NotOneEither;/);
    });
});

test("an offset definition the solver does not take is refused, a number too", () => {
  for (const value of ["AnotherOne", "NoMassOffsets", "1"])
    withModel(deck({ ...STATICS, bulk: [`PointForceLoad;2;${TIP};;1.;0.;0.;1.`, `ModelParams;OffsetDefinition;${value}`] }),
      (model) => assert.throws(() => solver.run(model, "statics"), /OffsetDefinition/, value));
});

test("normal modes without a mode say why", () => {
  const roots = (bulk, text = (t) => t) => withModel(text(deck({ ...MODES, bulk })), (model) => {
    const run = solver.run(model, "modes");
    return [run.eigenvalues[0].rows.length, run.diagnostics.find((d) => d.code === "no-normal-mode")];
  });
  for (const density of ["0.", ""]) {
    const [count, said] = roots(["LanczosEigenMethod;6;;;3"],
      (text) => text.replace(`${MATERIAL.nu};${real(MATERIAL.density)}`, `${MATERIAL.nu};${density}`));
    assert.equal(count, 0);
    assert.equal(said?.severity, "warning");
    assert.match(said.message, /no element of the model has a mass/);
  }
  const [count, said] = roots(["LanczosEigenMethod;6;0.1;0.2"]);
  assert.equal(count, 0);
  assert.equal(said?.severity, "information");
  assert.equal(roots(["LanczosEigenMethod;6;;;3"])[1], undefined);
});

// A square plate of 4 x 4 shells clamped along x = 0, of one material `records`.
function plate(records) {
  const node = (i, j) => 1 + i + 5 * j, text = [];
  for (let j = 0; j < 5; ++j)
    for (let i = 0; i < 5; ++i) text.push(`Node;${node(i, j)};;${10 * i}.;${10 * j}.;0.`);
  for (let j = 0; j < 5; ++j) text.push(`SinglePointConstrList;1;123456;${node(0, j)}`);
  for (let j = 0; j < 4; ++j)
    for (let i = 0; i < 4; ++i) text.push(`ShellQuad4;${1 + i + 4 * j};1;${node(i, j)};${node(i + 1, j)};${
      node(i + 1, j + 1)};${node(i, j + 1)}`);
  return ["[executive]", "SolutionSequence;103", "[case]", "SinglePointConstrSelection;1", ...MODES.control, "[model]",
    ...text, "LanczosEigenMethod;6;;;3", ...records, ""].join("\n");
}
const LAMINATE = "CompProp;1;;;;;;;;1;0.5;0.;;1;0.5;90.";

test("a transverse shear stiffness next to nothing is said", () => {
  const codesWith = (shear) => withModel(
    plate([LAMINATE, `OrthoMat2D;1;135000.;9000.;0.3;4500.;${shear};${shear};1.6e-9`]),
    (model) => codesOf(solver.run(model, "modes")).filter((c) => c === "transverse-shear-negligible").length);
  assert.equal(codesWith("1.e-9"), 1);
  assert.equal(codesWith("5.e-5"), 1);
  assert.equal(codesWith("1."), 0);
  assert.equal(codesWith(""), 0);
});

test("a wrong property is one problem, not one for each of its elements", () => {
  withModel(plate([LAMINATE.replace(";;1;0.5;90.", ";;7;0.5;90."), "OrthoMat2D;1;135000.;9000.;0.3;4500.;;;1.6e-9"]),
    (model) => assert.throws(() => solver.run(model, "modes"), (error) => {
      assert.match(error.message, /the model has 1 problem that stops/);
      assert.match(error.message, /ShellQuad4 1, .*\(the same for 15 other ShellQuad4: 2, 3, 4, 5, 6, \.\.\.\)/);
      return true;
    }));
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

test("load factors below zero are said, with the lowest positive one, unless the method has a lower bound", () => {
  const run = (method, force, direction = "1.;0.;0.") => withModel(
    deck({ ...BUCKLING, bulk: [`PointForceLoad;2;${TIP};;${force};${direction}`, method] }),
    (model) => solver.run(model, "buckling"));
  const said = (result) => result.diagnostics.find((d) => d.code === "negative-load-factor");
  // In tension every factor is that of the compression, reversed.
  const pulled = run("LanczosEigenMethod;6;;;2", "1.");
  assert.ok(pulled.eigenvalues.at(-1).rows.every((row) => row.eigenvalue < 0));
  assert.equal(said(pulled)?.severity, "warning");
  assert.match(said(pulled).text, /2 of the 2 load factors.*no positive factor was found/);
  assert.equal(said(run("LanczosEigenMethod;6;;;2", "-1.")), undefined);
  // Bent, it buckles sideways under the force of either sign.
  const bent = run("LanczosEigenMethod;6;;;4", "1.", "0.;0.;1.");
  const lowest = Math.min(...bent.eigenvalues.at(-1).rows.map((row) => row.eigenvalue).filter((v) => v > 0));
  assert.equal(said(bent)?.severity, "information");
  const given = Number(said(bent).text.match(/lowest positive factor found is ([\d.e+]+)\d*\./)[1]);
  assert.ok(Math.abs(given / lowest - 1) < 1e-4, `${given} for ${lowest}`);
  assert.equal(said(run("LanczosEigenMethod;6;0.;;2", "1.")), undefined);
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
