// Independent elastic-rod checks: u_tip = (rho*A + nsm)*g*L^2/(2*E*A).
import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";

const BULK = `Node;1;;0.;0.;0.
Node;2;;3.;0.;0.
Rod2;1;1;1;2
RodProp;1;1;2.
IsoMat;1;1000.;;0.3;1.
SinglePointConstrList;1;123456;1
SinglePointConstrList;1;23456;2
GravityLoad;2;;10.;1.;0.;0.
`;
const CASE = `SubcaseStart;1
SinglePointConstrSelection;1
StaticLoadSelection;2
DisplacementOutput;All
`;
function deckOf(control = CASE, bulk = BULK) {
  oor.writeFile("/work/static-inputs.oos", `[executive]\nSolutionSequence;101\n[case]\n${control}[model]\n${bulk}`);
  return oor.readModel("/work/static-inputs.oos", { strict: true });
}
function withModel(control, bulk, action) {
  const deck = deckOf(control, bulk);
  let model;
  try { model = solver.modelFromReader(oor, deck); return action(model, deck); }
  finally { model?.delete(); deck.delete(); }
}
function near(actual, expected) {
  assert.ok(Math.abs(actual - expected) < 1e-10, `${actual} differs from ${expected}`);
}
function tip(run, subcase = 1) {
  const table = run.nodalTables.find(t => t.kind === "displacements" && t.subcase === subcase);
  assert.ok(table, `displacements of subcase ${subcase}`);
  return table.values[Array.from(table.ids).indexOf(2) * 6];
}

test("support includes source material and solution cards omitted from analysis queries", () => {
  const bulk = BULK + "CreepMat;1;;;CreepLaw;;;;;112;1.e-9;2.;1.e-4;1.;1.e-9;0.01\n" +
    "NonlinearStaticParams;10;2;0.\n";
  withModel(CASE + "NonlinearStaticParamsSelection;10\n", bulk, model => {
    const report = model.checkSupport("statics");
    assert.equal(report.isComplete, false);
    for (const card of ["CreepMat", "NonlinearStaticParams"])
      assert.ok(report.refusals.some(d => d.code === "unsupported-card" && d.card === card), card);
    assert.ok(report.refusals.some(d => d.code === "unsupported-selection" && d.field === "nonlinearStaticParamsSelection"));
    assert.throws(() => solver.run(model, "statics"), /CreepMat|NonlinearStaticParams/);
  });
});

// The tables of one variable, one of each form the model file has.
const TABLES = `TableDynamic;10;;;0.;0.;1.;100.;EndTable
TableDynamicShifted;11;-7.5;1.5;-3.5;3.;-3.1;3.;EndTable
TableDynamicScaled;12;84.6;25.;1.5;1.5;2.5;3.8;EndTable
TableDynamicPolynomial;13;0.;1.;0.;100.;1.73;-0.0418;EndTable
TableMaterial;20;;;0.;0.;1.;2.;EndTable
TableMaterialShifted;21;-7.5;1.5;-3.5;3.;-3.1;3.;EndTable
TableMaterialScaled;22;84.6;25.;1.5;1.5;2.5;3.8;EndTable
TableMaterialPolynomial;23;0.;1.;0.;100.;1.73;-0.0418;EndTable
`;
const TABLE_CARDS = ["TableDynamic", "TableDynamicShifted", "TableDynamicScaled", "TableDynamicPolynomial", "TableMaterial",
  "TableMaterialShifted", "TableMaterialScaled", "TableMaterialPolynomial"];

test("a table of one variable that no card of the analysis names is ignored with a warning", () => {
  const plain = withModel(CASE, BULK, model => tip(solver.run(model, "statics")));
  withModel(CASE, BULK + TABLES, model => {
    const report = model.checkSupport("statics");
    assert.equal(report.isComplete, true, JSON.stringify(report.refusals));
    const run = solver.run(model, "statics");
    for (const card of TABLE_CARDS) {
      const warning = run.diagnostics.find(d => d.code === "ignored-card" && d.card === card);
      assert.ok(warning, card);
      assert.equal(warning.severity, "warning");
      assert.match(warning.message, /a table acts through the cards that name it/);
    }
    assert.equal(tip(run), plain);
  });
});

// The rod of BULK, its Young's modulus a table of the temperature (IsoMatTemperature), at the temperature 50 of set 30.
// Its tip moves as 1 / E: E at 50 is E(50) / 1000 of the modulus of its card.
const AT_FIFTY = "DefaultTemperatureLoad;30;50.\n";
const MATERIAL_AT_30 = "TemperatureSelection;30;MaterialTemperature\n";
function tipWith(control, bulk) {
  return withModel(control, bulk, model => {
    const report = model.checkSupport("statics");
    assert.equal(report.isComplete, true, JSON.stringify(report.refusals));
    const run = solver.run(model, "statics");
    assert.ok(!run.diagnostics.some(d => d.code === "ignored-card" && d.card.startsWith("TableMaterial")));
    return tip(run);
  });
}

test("a Young's modulus given by a table of the temperature is taken at the temperature of the materials", () => {
  const plain = withModel(CASE, BULK, model => tip(solver.run(model, "statics")));
  // E itself (from 1000 at 0 to 500 at 100), then a factor of the 1000 of the card in the three other forms: 0.9 at 50
  const forms = [
    ["TableMaterial;41;;;0.;1000.;100.;500.;EndTable", 750],
    ["TableMaterialShifted;41;0.;0.;1.;100.;0.8;EndTable", 900],
    ["TableMaterialScaled;41;0.;100.;0.;1.;1.;0.8;EndTable", 900],
    ["TableMaterialPolynomial;41;0.;100.;0.;100.;1.;-0.2;EndTable", 900],
  ];
  for (const [table, modulus] of forms)
    near(tipWith(CASE + MATERIAL_AT_30, BULK + AT_FIFTY + "IsoMatTemperature;1;41\n" + table + "\n"),
      plain * 1000 / modulus);
  // beyond the table, from its two last points: 250 at 150
  near(tipWith(CASE + MATERIAL_AT_30, BULK + "DefaultTemperatureLoad;30;150.\nIsoMatTemperature;1;41\n" + forms[0][0] +
    "\n"), plain * 1000 / 250);
  // on logarithmic axes, the logarithms interpolated: 100 at 10 between 1000 at 1 and 10 at 100
  near(tipWith(CASE + MATERIAL_AT_30, BULK + "DefaultTemperatureLoad;30;10.\nIsoMatTemperature;1;41\n" +
    "TableMaterial;41;Logarithmic;Logarithmic;1.;1000.;100.;10.;EndTable\n"), plain * 1000 / 100);
  // TableMaterialPolynomial holds the temperature within its limits [0, 100]: at 150, the value at 100
  near(tipWith(CASE + MATERIAL_AT_30, BULK + "DefaultTemperatureLoad;30;150.\nIsoMatTemperature;1;41\n" + forms[3][0] +
    "\n"), plain * 1000 / 800);
});

test("a static subcase takes the temperature of its thermal load for its materials when it selects none for them", () => {
  const plain = withModel(CASE, BULK, model => tip(solver.run(model, "statics")));
  const bulk = BULK + AT_FIFTY + "IsoMatTemperature;1;41\nTableMaterialShifted;41;0.;0.;1.;100.;0.8;EndTable\n";
  near(tipWith(CASE + "TemperatureSelection;30;TemperatureLoadPart\n", bulk), plain / 0.9);
  // with no temperature at all, the constants of the card, and a note that says so
  withModel(CASE, bulk, model => {
    const run = solver.run(model, "statics");
    near(tip(run), plain);
    assert.ok(run.diagnostics.some(d => d.code === "materials-at-temperature"), JSON.stringify(run.diagnostics));
  });
});

test("a shear modulus the card leaves blank follows the moduli of the temperature", () => {
  // the rod twisted at its free end: its rotation is T L / (G J), G = E / (2 (1 + nu)) at the temperature
  const twisted = `Node;1;;0.;0.;0.
Node;2;;3.;0.;0.
Rod2;1;1;1;2
RodProp;1;1;2.;1.
IsoMat;1;1000.;;0.3
SinglePointConstrList;1;123456;1
SinglePointConstrList;1;2356;2
PointMomentLoad;2;2;;1.;1.;0.;0.
`;
  const rotation = (control, bulk) => withModel(control, bulk, model => {
    const run = solver.run(model, "statics");
    const table = run.nodalTables.find(t => t.kind === "displacements");
    return table.values[Array.from(table.ids).indexOf(2) * 6 + 3];
  });
  const plain = rotation(CASE, twisted);
  near(plain, 3 / (1000 / 2.6));
  near(rotation(CASE + MATERIAL_AT_30, twisted + AT_FIFTY + "IsoMatTemperature;1;41\n" +
    "TableMaterialShifted;41;0.;0.;1.;100.;0.8;EndTable\n"), plain / 0.9);
});

test("materials at two temperature sets, or at a set that leaves a grid point out, are refused before the run", () => {
  const bulk = BULK + AT_FIFTY + "DefaultTemperatureLoad;31;60.\nIsoMatTemperature;1;41\n" +
    "TableMaterialShifted;41;0.;0.;1.;100.;0.8;EndTable\n";
  // set 30 above the subcases, which subcase 1 inherits and subcase 2 replaces by set 31
  const twoSubcases = MATERIAL_AT_30 + CASE +
    "SubcaseStart;2\nSinglePointConstrSelection;1\nStaticLoadSelection;2\nTemperatureSelection;31;MaterialTemperature\n";
  withModel(twoSubcases, bulk, model => {
    const report = model.checkSupport("statics");
    assert.ok(report.refusals.some(d => d.code === "material-temperature" && /different temperature sets/.test(d.message)),
      JSON.stringify(report.refusals));
    assert.throws(() => solver.run(model, "statics"), /one set for the whole run/);
  });
  withModel(CASE + MATERIAL_AT_30, BULK + "NodeTemperatureLoad;30;2;80.\nIsoMatTemperature;1;41\n" +
    "TableMaterialShifted;41;0.;0.;1.;100.;0.8;EndTable\n", model => {
    const report = model.checkSupport("statics");
    assert.ok(report.refusals.some(d => d.code === "material-temperature" && /no temperature to grid point 1/.test(d.message)),
      JSON.stringify(report.refusals));
  });
  // a table of thermal strains (a negative ID for the expansion coefficient) is refused, named
  withModel(CASE + MATERIAL_AT_30, BULK + AT_FIFTY + "IsoMatTemperature;1;;;;;-42\n" +
    "TableMaterial;-42;;;20.;1.E-5;100.;2.E-5;EndTable\n", model => {
    const report = model.checkSupport("statics");
    assert.ok(report.refusals.some(d => d.code === "material-temperature" && d.field === "thermalExpansionTableId"),
      JSON.stringify(report.refusals));
  });
});

// A bar along X whose temperature goes from 0 to T with E = E0·(1 − c·t): each element at its own temperature, so that
// the elongation under a force F tends to F·L/(E0·A)·(−ln(1 − c·T)/(c·T)). The error of the middle value of 1/E in an
// element falls with the square of its length.
for (const formulation of ["ClassicFormulation", "MixedHybridFormulation"])
  for (const element of ["Rod2", "Bar2", "ShellQuad4", "SolidHexa"])
    test(`${formulation}: ${element} takes its material at its own temperature`, () => {
      const count = 12, length = 1000, width = 10, E0 = 2e5, slope = 1e-3, hottest = 400, force = 1000;
      const corners = { ShellQuad4: [[0, 0], [1, 0]], SolidHexa: [[0, 0], [1, 0], [1, 1], [0, 1]] }[element] ?? [[0, 0]];
      const n = corners.length, node = (i, k) => 1 + i * n + k;
      const lines = [`IsoMat;1;${E0}.;;0.`, "IsoMatTemperature;1;41",
        `TableMaterial;41;;;0.;${E0}.;1000.;${E0 * (1 - 1000 * slope)}.;EndTable`];
      lines.push({ Rod2: `RodProp;1;1;${width * width}.`, Bar2: `BarProp;1;1;${width * width}.;833.;833.;1666.`,
        ShellQuad4: `ShellProp;1;1;${width}.;1;;1`, SolidHexa: "SolidProp;1;1" }[element]);
      for (let i = 0; i <= count; ++i)
        corners.forEach(([y, z], k) => {
          const id = node(i, k);
          lines.push(`Node;${id};;${(length * i) / count};${width * y}.;${width * z}.`,
            `NodeTemperatureLoad;30;${id};${(hottest * i) / count}`, `SinglePointConstrList;1;23456;${id}`);
          if (i === 0) lines.push(`SinglePointConstrList;1;1;${id}`);
          if (i === count) lines.push(`PointForceLoad;2;${id};;${force / n};1.;0.;0.`);
        });
      for (let i = 0; i < count; ++i) {
        const at = (s) => corners.map((_, k) => node(i + s, k));
        const nodes = element === "ShellQuad4" ? [node(i, 0), node(i + 1, 0), node(i + 1, 1), node(i, 1)]
          : [...at(0), ...at(1)];
        lines.push(`${element};${i + 1};1;${nodes.join(";")}${element === "Bar2" ? ";0.;;0.;1." : ""}`);
      }
      lines.push(`Parameter;ElementFormulation;${formulation}`, "Parameter;GeometryDeclarations;Given");
      const exact = (force * length / (E0 * width * width)) * (-Math.log(1 - slope * hottest) / (slope * hottest));
      const mesh = lines.map((line) => line.replace(/;(-?\d+)(e-?\d+)?(?=;|$)/g, (text) => text)).join("\n") + "\n";
      withModel(CASE + MATERIAL_AT_30, mesh.replaceAll(/(Node;\d+;;|NodeTemperatureLoad;30;\d+;)([-\d.e]+)/g,
        (_, head, value) => head + (value.includes(".") ? value : `${value}.`)), (model) => {
        const run = solver.run(model, "statics");
        const table = run.nodalTables.find((t) => t.kind === "displacements");
        const u = corners.map((_, k) => table.values[Array.from(table.ids).indexOf(node(count, k)) * 6]);
        const mean = u.reduce((sum, value) => sum + value, 0) / n;
        // forces at points of a mixed solid move these points more than the section
        const tolerance = formulation === "MixedHybridFormulation" && element === "SolidHexa" ? 5e-2 : 3e-4;
        assert.ok(Math.abs(mean - exact) < tolerance * exact, `${mean}, expected ${exact}`);
        assert.match(run.diagnostics.find((d) => d.code === "materials-at-temperature")?.message ?? "", /each element/);
      });
    });

test("a degree of freedom nothing stiffens is held with the automatic constraints off; a mechanism is not", () => {
  const plain = withModel(CASE, BULK, model => tip(solver.run(model, "statics")));
  // The end of the rod is no longer held across the rod: those five components have no stiffness at all.
  const free = BULK.replace("SinglePointConstrList;1;23456;2\n", "") + "Parameter;AutoSingularityConstr;No\n";
  assert.notEqual(free, BULK + "Parameter;AutoSingularityConstr;No\n");
  withModel(CASE, free, model => {
    const run = solver.run(model, "statics");
    const warning = run.diagnostics.find(d => d.code === "degree-of-freedom-without-stiffness");
    assert.ok(warning, JSON.stringify(run.diagnostics));
    assert.equal(warning.severity, "warning");
    assert.equal(warning.id, 2);
    assert.equal(warning.field, "23456");
    assert.ok(!run.diagnostics.some(d => d.code === "grid-point-singularity"));
    near(tip(run), plain);
  });
  // The rod turned in its plane: the direction across it is a mechanism, which is still reported and met.
  const turned = free.replace("Node;2;;3.;0.;0.", "Node;2;;3.;3.;0.") + "SinglePointConstrList;1;3456;2\n";
  withModel(CASE, turned, model => {
    assert.throws(() => solver.run(model, "statics"), /singular/);
  });
});

test("the corner forces of a sheared panel arrive at two opposite corners and leave the two others", () => {
  // A panel of 100 x 100 x 2 held along its side 1-4 and sheared by 100 along its side 2-3, which a rod keeps at
  // its length (a panel has no stiffness along its sides): a flow of 1 on every edge, so 50 at each end of each
  // edge. The two halves of the force of an edge, each counted from the other corner of the edge, have opposite
  // signs.
  const control = "SubcaseStart;1\nSinglePointConstrSelection;1\nStaticLoadSelection;2\nElemForceOutput;All\n";
  const bulk = ["Node;1;;0.;0.;0.", "Node;2;;100.;0.;0.", "Node;3;;100.;100.;0.", "Node;4;;0.;100.;0.",
    "ShearPanel4;1;1;1;2;3;4", "ShearPanelProp;1;1;2.", "IsoMat;1;70000.;;0.3", "Rod2;2;2;2;3", "RodProp;2;1;1.",
    "SinglePointConstrList;1;123456;1;4", "SinglePointConstrList;1;13456;2;3",
    "PointForceLoad;2;2;;50.;0.;1.;0.", "PointForceLoad;2;3;;50.;0.;1.;0.", ""].join("\n");
  withModel(control, bulk, model => {
    const run = solver.run(model, "statics");
    const table = run.elementTables.find(t => t.elementType === "ShearPanel4" && t.kind === "forces");
    assert.ok(table, "the forces of the panel are recovered");
    const value = name => table.values[table.components.indexOf(name)];
    for (const name of ["shear12", "shear23", "shear34", "shear41"]) near(value(name), 1);
    for (const name of ["force41", "force21", "force23", "force43"]) near(value(name), 50);
    for (const name of ["force12", "force32", "force34", "force14"]) near(value(name), -50);
  });
});

test("an inherited unsupported selection is reported even without a matching bulk card", () => {
  withModel("NonlinearStaticParamsSelection;10\n" + CASE, BULK, model => {
    const report = model.checkSupport("statics");
    assert.equal(report.isComplete, false);
    assert.ok(report.refusals.some(d => d.field === "nonlinearStaticParamsSelection" && d.id === 1));
    assert.throws(() => solver.run(model, "statics"), /nonlinearStaticParamsSelection/);
  });
});

test("source refusals survive optimization overlays", () => {
  withModel(CASE, BULK + "CreepMat;1;;;CreepLaw;;;;;112;1.e-9;2.;1.e-4;1.;1.e-9;0.01\n", model => {
    const problem = solver.createOptimization(model, {
      variables: [{ id: 1, initialValue: 2, lower: 1, upper: 3 }],
      relations: [{ id: 1, targetKind: "property", targetCard: "RodProp", targetId: 1, field: "area",
        terms: [{ variableId: 1, coefficient: 1 }] }],
      responses: [{ id: 10, type: "Displacement", attributeA: 1, targets: [2] }],
      objective: { responseId: 10, subcase: 1 },
    });
    try { assert.throws(() => problem.evaluate(new Float64Array([2.5])), /CreepMat/); }
    finally { problem.delete(); }
  });
});

test("a nonlinear analysis kind cannot silently select a linear calculation", () => {
  withModel(CASE + "AnalysisKind;NonlinearStatics\n", BULK, model => {
    assert.ok(model.checkSupport("statics").refusals.some(d => d.code === "unsupported-analysis"));
    assert.throws(() => solver.run(model, "statics"), /NonlinearStatics/);
  });
});

test("an unselected mass set adds nothing; selection changes inertial loads", () => {
  const bulk = BULK + "NonStructMass;20;RodProp;1;2.\n";
  for (const selected of [false, true])
    withModel(CASE + (selected ? "NonStructMassSelection;20\n" : ""), bulk, model => {
      assert.equal(model.checkSupport("statics").isComplete, true);
      const run = solver.run(model, "statics");
      near(tip(run), selected ? 0.09 : 0.045);
      assert.ok(!run.diagnostics.some(d => d.code === "nsm-not-selected"));
    });
});

test("global mass selection is inherited and a subcase override has its own mass", () => {
  const control = `SinglePointConstrSelection;1
StaticLoadSelection;2
DisplacementOutput;All
NonStructMassSelection;20
SubcaseStart;1
SubcaseStart;2
NonStructMassSelection;21
SubcaseStart;3
`;
  withModel(control, BULK + "NonStructMass;20;RodProp;1;2.\nNonStructMass;21;RodProp;1;4.\n", model => {
    const run = solver.run(model, "statics");
    near(tip(run, 1), 0.09);
    near(tip(run, 2), 0.135);
    near(tip(run, 3), 0.09);
  });
});

test("mass unions and element-target lists add their contributions once", () => {
  const bulk = BULK + "NonStructMass;20;RodProp;1;2.\nNonStructMassList;21;Element;1.;1\n" +
    "NonStructMassUnion;30;20;21\n";
  withModel(CASE + "NonStructMassSelection;30\n", bulk, model => near(tip(solver.run(model, "statics")), 0.1125));
});

test("selected mass is additional to property mass and observes WeightToMass", () => {
  const bulk = BULK.replace("RodProp;1;1;2.", "RodProp;1;1;2.;;;1.") +
    "NonStructMass;20;RodProp;1;2.\nParameter;WeightToMass;0.5\n";
  withModel(CASE + "NonStructMassSelection;20\n", bulk, model => near(tip(solver.run(model, "statics")), 0.05625));
});

test("shell mass selection uses mass per area", () => {
  const shell = `Node;1;;0.;0.;0.
Node;2;;3.;0.;0.
Node;3;;3.;1.;0.
Node;4;;0.;1.;0.
ShellQuad4;1;1;1;2;3;4
ShellProp;1;1;0.1;1;;1
IsoMat;1;1000.;;0.3;1.
SinglePointConstrList;1;123456;1;4
SinglePointConstrList;1;23456;2;3
GravityLoad;2;;10.;1.;0.;0.
NonStructMass;20;ShellProp;1;0.1
`;
  const base = withModel(CASE, shell, model => tip(solver.run(model, "statics")));
  assert.ok(base > 0);
  withModel(CASE + "NonStructMassSelection;20\n", shell, model => near(tip(solver.run(model, "statics")), 2 * base));
});

test("unknown, incompatible and undistributed mass selections fail before solving", () => {
  const cases = [
    ["", /nsm-unknown-set/],
    ["NonStructMass;20;RodProp;999;2.\n", /nsm-unknown-target/],
    // property 1 is a RodProp: the card names a ShellProp of that ID, which no element has
    ["NonStructMass;20;ShellProp;1;2.\n", /nsm-unknown-target/],
    ["NonStructMassLumped;20;RodProp;1;6.\n", /nsm-lumped-unsupported/],
  ];
  for (const [extra, message] of cases)
    withModel(CASE + "NonStructMassSelection;20\n", BULK + extra, model => {
      assert.throws(() => solver.run(model, "statics"), message);
    });
});

test("an invalid selected set is checked even without an inertial load", () => {
  withModel(CASE + "NonStructMassSelection;20\n", BULK.replace("GravityLoad;2;;10.;1.;0.;0.",
    "PointForceLoad;2;2;;10.;1.;0.;0."), model => {
    assert.throws(() => solver.run(model, "statics"), /nsm-unknown-set/);
  });
});

// A deck of another solution sequence than the statics of deckOf.
function withDeck(solution, control, bulk, action) {
  oor.writeFile("/work/static-inputs-eigen.oos", `[executive]\nSolutionSequence;${solution}\n[case]\n${control}[model]\n${bulk}`);
  const deck = oor.readModel("/work/static-inputs-eigen.oos", { strict: true });
  let model;
  try { model = solver.modelFromReader(oor, deck); return action(model, deck); }
  finally { model?.delete(); deck.delete(); }
}
const eigenvalueOf = (run, subcase) => run.eigenvalues.find(t => t.subcase === subcase).rows[0].eigenvalue;
const relativelyNear = (actual, expected, what) =>
  assert.ok(Math.abs(actual / expected - 1) < 1e-10, `${what}: ${actual} differs from ${expected}`);

test("selected mass supports static optimization, and the trim analysis refuses it", () => {
  withModel(CASE + "NonStructMassSelection;20\n", BULK + "NonStructMass;20;RodProp;1;2.\n", model => {
    for (const analysis of ["statics", "modes", "buckling"])
      assert.ok(!model.checkSupport(analysis).refusals.some(d => d.field === "nonStructMass"), analysis);
    assert.ok(model.checkSupport("aeroelastic").refusals.some(d => d.field === "nonStructMass"));
    const problem = solver.createOptimization(model, {
      variables: [{ id: 1, initialValue: 2, lower: 1, upper: 3 }],
      relations: [{ id: 1, targetKind: "property", targetCard: "RodProp", targetId: 1, field: "area",
        terms: [{ variableId: 1, coefficient: 1 }] }],
      responses: [{ id: 10, type: "Volume" }], objective: { responseId: 10 },
    });
    try { assert.equal(problem.metadata().variables.length, 1); }
    finally { problem.delete(); }
  });
});

// The axial mode of the rod: omega^2 = k / m with m the mass at its free end, in proportion to rho*A + nsm. The
// structural mass per length is 2 (rho = 1, A = 2): a selected set of 2 per length doubles the mass, one of 4
// triples it.
const MODES_CASE = "SinglePointConstrSelection;1\nEigenMethodSelection;5\n";
const MODES_BULK = BULK + "LanczosEigenMethod;5;;;1\nNonStructMass;20;RodProp;1;2.\nNonStructMass;21;RodProp;1;4.\n";

test("a selected mass set lowers the frequencies of the real eigenvalue analysis by its mass", () => {
  const control = MODES_CASE + "SubcaseStart;1\nSubcaseStart;2\nNonStructMassSelection;20\n" +
    "SubcaseStart;3\nNonStructMassSelection;21\nSubcaseStart;4\nNonStructMassSelection;20\n";
  withDeck(103, control, MODES_BULK, model => {
    assert.equal(model.checkSupport("modes").isComplete, true);
    const run = solver.run(model, "modes");
    const bare = eigenvalueOf(run, 1);
    assert.ok(bare > 0);
    relativelyNear(eigenvalueOf(run, 2), bare / 2, "the set of 2 per length");
    relativelyNear(eigenvalueOf(run, 3), bare / 3, "the set of 4 per length");
    // the same set in another subcase: the solve of subcase 2, whose one mode is subcase 2's; the eigenvalues are a
    // table of the first subcase of the solve alone
    assert.equal(run.eigenvalues.find(t => t.subcase === 4), undefined);
    assert.ok(!run.nodalTables.some(t => t.subcase === 4));
  });
});

test("the mass of a selected set is the mass of the property field in the eigenvalue analysis", () => {
  const selected = withDeck(103, MODES_CASE + "NonStructMassSelection;20\nSubcaseStart;1\n", MODES_BULK,
    model => eigenvalueOf(solver.run(model, "modes"), 1));
  const inProperty = withDeck(103, MODES_CASE + "SubcaseStart;1\n",
    MODES_BULK.replace("RodProp;1;1;2.", "RodProp;1;1;2.;;;2."), model => eigenvalueOf(solver.run(model, "modes"), 1));
  relativelyNear(selected, inProperty, "selected set against the property mass");
});

test("a selected mass set per area lowers the frequencies of a shell by its mass", () => {
  const shell = `Node;1;;0.;0.;0.
Node;2;;3.;0.;0.
Node;3;;3.;1.;0.
Node;4;;0.;1.;0.
ShellQuad4;1;1;1;2;3;4
ShellProp;1;1;0.1;1;;1
IsoMat;1;1000.;;0.3;1.
SinglePointConstrList;1;123456;1;4
SinglePointConstrList;1;23456;2;3
LanczosEigenMethod;5;;;1
NonStructMass;20;ShellProp;1;0.1
`;
  const control = MODES_CASE + "SubcaseStart;1\nSubcaseStart;2\nNonStructMassSelection;20\n";
  withDeck(103, control, shell, model => {
    const run = solver.run(model, "modes");
    relativelyNear(eigenvalueOf(run, 2), eigenvalueOf(run, 1) / 2, "the structural mass per area doubled");
  });
});

test("a selected mass set weighs in the preload of a buckling analysis", () => {
  // A column clamped at its foot under its own weight along its axis: the selected set doubles the weight, so the
  // load factor of the first buckling mode is half that of the column alone.
  const column = `Node;1;;0.;0.;0.
Node;2;;3.;0.;0.
Bar2;1;1;1;2;0.;;1.;0.
BarProp;1;1;2.;0.1;0.1;0.05
IsoMat;1;1000.;;0.3;1.
SinglePointConstrList;1;123456;1
GravityLoad;2;;10.;-1.;0.;0.
LanczosEigenMethod;5;;;1
NonStructMass;20;BarProp;1;2.
`;
  const control = (selection) => `SubcaseStart;1\nSinglePointConstrSelection;1\nStaticLoadSelection;2\n${selection}` +
    `SubcaseStart;2\nSinglePointConstrSelection;1\nEigenMethodSelection;5\nStaticSubcaseSelection;1\n${selection}`;
  const factorOf = (selection) => withDeck(105, control(selection), column, model => {
    assert.equal(model.checkSupport("buckling").isComplete, true);
    return eigenvalueOf(solver.run(model, "buckling"), 2);
  });
  const alone = factorOf("");
  assert.ok(alone > 0, `load factor ${alone}`);
  relativelyNear(factorOf("NonStructMassSelection;20\n"), alone / 2, "the weight doubled");
});

test("an eigenvalue analysis checks its selected mass set, and a design problem takes it in its modes", () => {
  // an unknown set stops the analysis
  withDeck(103, MODES_CASE + "NonStructMassSelection;99\nSubcaseStart;1\n", MODES_BULK, model => {
    assert.throws(() => solver.run(model, "modes"), /nsm-unknown-set/);
  });
  // the modes of a design problem are evaluated with the set (their derivatives form it too: review-design.mjs)
  withDeck(103, MODES_CASE + "NonStructMassSelection;20\nSubcaseStart;1\n", MODES_BULK, model => {
    const problem = solver.createOptimization(model, {
      variables: [{ id: 1, initialValue: 2, lower: 1, upper: 3 }],
      relations: [{ id: 1, targetKind: "property", targetCard: "RodProp", targetId: 1, field: "area",
        terms: [{ variableId: 1, coefficient: 1 }] }],
      responses: [{ id: 10, type: "Eigenvalue", attributeA: 1 }], objective: { responseId: 10, subcase: 1 },
    }, { analyses: { modes: [1] } });
    let point;
    try {
      point = problem.evaluate(new Float64Array([2.5]));
      const objective = point.values().objective;
      assert.ok(Number.isFinite(objective) && objective > 0, `objective ${objective}`);
    } finally { point?.delete(); problem.delete(); }
  });
});

test("the model's ModelParams OffsetDefinition says where the mass of an offset element is", () => {
  // A Bar2 along x offset by 0.5 along z, clamped at one end, under a gravity along x. With the mass on the offset
  // (LoadRecoveryOffsets) the weight acts on the axis: the bar stretches, u = ρ g L² / (2 E). With the mass at the
  // grid points (ElemOffsetsOnly, the default) the weight acts 0.5 from the axis and bends the bar too.
  const bulk = (value) => (value ? `ModelParams;OffsetDefinition;${value}\n` : "") +
    "Node;1;;0.;0.;0.\nNode;2;;3.;0.;0.\nBar2;1;1;1;2;0.;;1.;0.;;;;0.;0.;0.5;0.;0.;0.5\n" +
    "BarProp;1;1;2.;0.1;0.1;0.05\nIsoMat;1;1000.;;0.3;1.\nSinglePointConstrList;1;123456;1\n" +
    "GravityLoad;2;;10.;1.;0.;0.\n";
  const tipOf = (value) => {
    let values = null;
    withModel(CASE, bulk(value), model => {
      const table = solver.run(model, "statics").nodalTables.find(t => t.kind === "displacements");
      values = Array.from(table.values.slice(6, 12));
    });
    return values;
  };
  const onOffsets = tipOf("LoadRecoveryOffsets");
  near(onOffsets[0], 0.045);
  assert.ok(Math.abs(onOffsets[2]) < 1e-12, `deflection ${onOffsets[2]} with the mass on the offset`);
  const atGridPoints = tipOf("ElemOffsetsOnly");
  assert.ok(Math.abs(atGridPoints[2]) > 0.1, `deflection ${atGridPoints[2]} with the mass at the grid points`);
  assert.deepEqual(tipOf(null), atGridPoints);
  // A value O_o_Solver does not take is refused, not ignored.
  withModel(CASE, bulk("NoMassOffsets"), model => {
    assert.ok(model.checkSupport("statics").refusals.some(d => d.code === "unsupported-parameter"));
    assert.throws(() => solver.run(model, "statics"), /OffsetDefinition/);
  });
});

// ---------------------------------------------------------------------------------------------------------------------
// A combination of subcases with thermal loads.
//
// The element results of a combination are those of its subcases, each times its coefficient, as its displacements
// are: σ = Σ c σ_i. With a thermal subcase this holds only when the strain the recovery subtracts is Σ c ε0_i, the
// initial strains of the subcases with the same coefficients. The model holds rods, bars, shells and a solid between
// supports, so that a temperature stresses them: a force at the middle of each (set 2), a temperature set with grid
// point, shell and bar temperatures and their gradients (set 7) and a uniform one (set 8).
const HELD_PARTS = `Node;1;;0.;0.;0.
Node;2;;3.;0.;0.
Node;3;;6.;0.;0.
Rod2;1;1;1;2
Rod2;2;1;2;3
RodProp;1;1;2.
Node;11;;0.;5.;0.
Node;12;;3.;5.;0.
Node;13;;6.;5.;0.
Bar2;11;2;11;12;0.;;1.;0.
Bar2;12;2;12;13;0.;;1.;0.
BarProp;2;1;2.;0.1;0.2;0.05
Node;21;;0.;10.;0.
Node;22;;3.;10.;0.
Node;23;;6.;10.;0.
Node;24;;0.;12.;0.
Node;25;;3.;12.;0.
Node;26;;6.;12.;0.
ShellQuad4;21;3;21;22;25;24
ShellQuad4;22;3;22;23;26;25
ShellProp;3;1;0.1;1;;1
Node;31;;0.;20.;0.
Node;32;;1.;20.;0.
Node;33;;1.;21.;0.
Node;34;;0.;21.;0.
Node;35;;0.;20.;1.
Node;36;;1.;20.;1.
Node;37;;1.;21.;1.
Node;38;;0.;21.;1.
SolidHexa;31;4;31;32;33;34;35;36;37;38
SolidProp;4;1
IsoMat;1;1000.;;0.3;1.;1.e-4;20.
SinglePointConstrList;1;123456;1;3;11;13;21;23;24;26
SinglePointConstrList;1;23456;2
SinglePointConstrList;1;123456;31;32;33;34
SinglePointConstrList;1;3456;35;36;37;38
PointForceLoad;2;2;;5.;1.;0.;0.
PointForceLoad;2;12;;1.;0.;2.;1.
PointForceLoad;2;22;;0.3;0.;0.;1.
PointForceLoad;2;25;;0.3;0.;0.;1.
PointForceLoad;2;35;;1.;1.;0.;0.
PointForceLoad;2;37;;1.;0.;1.;0.
DefaultTemperatureLoad;7;80.
NodeTemperatureLoad;7;2;120.
NodeTemperatureLoad;7;36;150.
PlateTemperatureLoad;7;22;60.;15.
LineElemTemperatureLoad;7;12;100.;140.;2.;3.;-1.;0.5
DefaultTemperatureLoad;8;-40.
`;
const COMBINED_FACTORS = [2, -1.5, 0.5];
// The control of three subcases (the forces, the temperatures of set 7, the forces with those of set 8) and of
// combination 10 of the three; `own` are the selections the combination makes itself.
function combinedControl(own = "", factors = COMBINED_FACTORS) {
  return `SinglePointConstrSelection;1
DisplacementOutput;All
StressOutput;All
ElemForceOutput;All
SubcaseStart;1
StaticLoadSelection;2
SubcaseStart;2
TemperatureSelection;7;TemperatureLoadPart
SubcaseStart;3
StaticLoadSelection;2
TemperatureSelection;8;TemperatureLoadPart
SubcaseCombination;10
${own}SubcaseCombinationFactors;${factors.join(",")}
`;
}
// The components of an element table that are linear in the displacements and the initial strains.
const LINEAR_COMPONENTS = new Set(["oxx", "oyy", "ozz", "txy", "tyz", "tzx", "nx", "ny", "nxy", "mx", "my", "mxy",
  "qx", "qy", "axial", "torque", "shear1", "shear2", "bendingMomentA1", "bendingMomentA2", "bendingMomentB1",
  "bendingMomentB2", "axialStress", "axialForce"]);

// Checks that the element tables of combination 10 are those of subcases 1, 2 and 3 times `factors`; returns how
// many values it compared, by element type.
function assertCombinedTables(run, factors = COMBINED_FACTORS) {
  const compared = {};
  for (const table of run.elementTables.filter((t) => t.subcase === 10 && ["stress", "forces"].includes(t.kind))) {
    const terms = [1, 2, 3].map((subcase) => run.elementTables.find((t) => t.subcase === subcase &&
      t.kind === table.kind && t.elementType === table.elementType));
    assert.ok(terms.every(Boolean), `${table.elementType} ${table.kind} in every subcase`);
    const width = table.components.length;
    // The scale of a table: its largest value in the subcases (a component that is zero there is rounding).
    const scale = Math.max(...terms.map((term) => term.values.reduce((most, value, k) =>
      LINEAR_COMPONENTS.has(term.components[k % width]) ? Math.max(most, Math.abs(value)) : most, 0)));
    assert.ok(scale > 0, `${table.elementType} ${table.kind} has values`);
    table.components.forEach((name, column) => {
      if (!LINEAR_COMPONENTS.has(name)) return;
      for (let row = 0; row < table.ids.length; ++row) {
        const parts = terms.map((term) => term.values[row * width + column]);
        const expected = parts.reduce((sum, part, t) => sum + factors[t] * part, 0);
        assert.ok(Math.abs(table.values[row * width + column] - expected) <= 1e-9 * scale,
          `${table.elementType} ${table.ids[row]} ${table.kind} ${name}: ${table.values[row * width + column]}, ` +
          `expected ${expected} from ${parts.join(", ")}`);
        compared[table.elementType] = (compared[table.elementType] ?? 0) + 1;
      }
    });
  }
  return compared;
}

test("the element results of a combination are those of its subcases with their thermal strains", () => {
  withModel(combinedControl(), HELD_PARTS, (model) => {
    const run = solver.run(model, "statics");
    assert.ok(!run.diagnostics.some((d) => d.severity === "error"), JSON.stringify(run.diagnostics));
    const compared = assertCombinedTables(run);
    for (const type of ["Rod2", "Bar2", "ShellQuad4", "SolidHexa"])
      assert.ok(compared[type] > 0, `${type} was compared: ${JSON.stringify(compared)}`);
    // The temperatures do stress the parts: the rod held between its supports has −E A α ΔT in subcase 2.
    const rods = run.elementTables.find((t) => t.subcase === 2 && t.elementType === "Rod2" && t.kind === "forces");
    assert.ok(Math.abs(rods.values[rods.components.indexOf("axial")]) > 1, JSON.stringify(Array.from(rods.values)));
    assert.deepEqual(run.diagnostics.filter((d) => d.code === "combination-own-initial-strains"), []);
  });
});

test("a combination does not read the temperature set it selects itself, and says so", () => {
  // Its own selection of set 7 would subtract the strains of that set once, whatever the coefficients.
  withModel(combinedControl("TemperatureSelection;7;TemperatureLoadPart\n"), HELD_PARTS, (model) => {
    const run = solver.run(model, "statics");
    assert.ok(Object.keys(assertCombinedTables(run)).length >= 4);
    const told = run.diagnostics.filter((d) => d.code === "combination-own-initial-strains");
    assert.equal(told.length, 1, JSON.stringify(run.diagnostics));
    assert.equal(told[0].severity, "warning");
    assert.equal(told[0].id, 10);
    assert.match(told[0].message, /-1\.5\d* times those of the temperature set 7/);
    assert.match(told[0].message, /0\.5\d* times those of the temperature set 8/);
  });
  // The same set with the coefficient one is what the combination has already: nothing to tell.
  withModel(combinedControl("TemperatureSelection;7;TemperatureLoadPart\n", [0, 1, 0]), HELD_PARTS, (model) => {
    const run = solver.run(model, "statics");
    assertCombinedTables(run, [0, 1, 0]);
    assert.deepEqual(run.diagnostics.filter((d) => d.code === "combination-own-initial-strains"), []);
  });
});
