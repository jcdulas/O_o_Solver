import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";
import { real } from "../helpers/static-models.mjs";

// The glued contact made by an interface layer (the model parameter GlueMethod = InterfaceLayer): what it says, what
// it refuses, and what does not depend on the order of the bodies. The accuracy of the joints is checked by
// validation/glue.test.mjs, the points of the layer by the native checks.

const LAYER = "Parameter;GlueMethod;InterfaceLayer";

// Two plates of 2 × 1 × 0.1 of 3 × 2 cells (body 1, z = 0) and 2 × 1 cells (body 2, z = `gap`), glued by the contact
// table 5 (body 2 secondary) or 6 (body 1 secondary); body 1 clamped at x = 0 and pulled across at a corner.
function plates({ parameters = [LAYER], contacts = ["5"], gap = 0.1, control = [], analysis = 101 } = {}) {
  const records = [];
  const bodies = [[0, 3, 2, 0], [100, 2, 1, gap]].map(([first, nx, ny, z]) => {
    const node = (i, j) => first + 1 + i + (nx + 1) * j;
    const elements = [];
    for (let j = 0; j <= ny; ++j)
      for (let i = 0; i <= nx; ++i) records.push(`Node;${node(i, j)};;${real(2 * i / nx)};${real(j / ny)};${real(z)}`);
    for (let j = 0; j < ny; ++j)
      for (let i = 0; i < nx; ++i) {
        elements.push(first + 1 + i + nx * j);
        records.push(`ShellQuad4;${elements.at(-1)};1;` +
          [node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)].join(";"));
      }
    return elements;
  });
  const cases = contacts.flatMap((contact, k) => [`SubcaseStart;${k + 1}`, "SinglePointConstrSelection;1",
    analysis === 103 ? "EigenMethodSelection;3" : "StaticLoadSelection;2",
    ...(contact ? [`ContactSelection;${contact}`] : [])]);
  return ["[executive]", `SolutionSequence;${analysis}`, "[case]", "DisplacementOutput;All", ...control, ...cases,
    "[model]", ...records, ...parameters, "IsoMat;1;70000.;;0.3;1.E-9", "ShellProp;1;1;0.1;1;;1",
    ...bodies.flatMap((ids, k) => [`ContactElemSurface;${11 + k};${ids.join(";")}`,
      `ContactBody;${k + 1};ThreeDimensional;Deformable;${11 + k}`]),
    "ContactTable;5;;;1;;;Secondary;2;0.02;;;;1;Primary;1", "ContactTable;6;;;1;;;Secondary;1;0.02;;;;1;Primary;2",
    "SinglePointConstrList;1;123456;1;5;9", "PointForceLoad;2;4;;1.;0.;1.;1.", "LanczosEigenMethod;3;;;4",
    ""].join("\n");
}

function withModel(text, action, { reader = oor, options = {} } = {}) {
  oor.writeFile("/work/glue-layer.oos", text);
  const deck = oor.readModel("/work/glue-layer.oos", { strict: true });
  let model;
  try {
    model = solver.modelFromReader(reader, deck, options);
    return action(model);
  } finally {
    model?.delete();
    deck.delete();
  }
}

const said = (run, code) => run.diagnostics.filter((d) => d.code === code);
const displacementsOf = (run) => run.nodalTables.find((t) => t.kind === "displacements");

test("an interface layer holds two plates over their whole common area, whichever is named first", () => {
  const [run, swapped] = ["5", "6"].map((contact) =>
    withModel(plates({ contacts: [contact] }), (model) => solver.run(model, "statics")));
  const [pair] = said(run, "glued-pair");
  assert.equal(pair.severity, "information");
  assert.match(pair.text, /held by an interface layer.*over an area of 2 between faces and 0 under edges of shells/);
  assert.equal(said(run, "glue-coarse-secondary").length, 0);
  const [u, v] = [run, swapped].map((r) => Array.from(displacementsOf(r).values));
  const largest = Math.max(...u.map(Math.abs));
  assert.ok(largest > 0);
  u.forEach((value, k) => assert.ok(Math.abs(value - v[k]) <= 1e-8 * largest, `value ${k}: ${value} and ${v[k]}`));
});

test("the point tie is the default way to make a glued contact in ClassicFormulation", () => {
  const values = [[], ["Parameter;GlueMethod;PointTie"]].map((parameters) =>
    withModel(plates({ parameters }), (model) => {
      const run = solver.run(model, "statics");
      assert.match(said(run, "glued-pair")[0].text, /grid points tied by their translations/);
      return Array.from(displacementsOf(run).values);
    }));
  assert.deepEqual(values[0], values[1]);
});

const MIXED = { elementFormulation: "MixedHybridFormulation", formulationGeometry: {} };

// The formulation chosen by the program, then by the model.
test("the interface layer is the default way to make a glued contact in MixedHybridFormulation", () => {
  const inModel = "Parameter;ElementFormulation;MixedHybridFormulation";
  const values = [[[], MIXED], [[inModel], { formulationGeometry: {} }], [[LAYER], MIXED]]
    .map(([parameters, options]) => withModel(plates({ parameters }), (model) => {
      const run = solver.run(model, "statics");
      assert.match(said(run, "glued-pair")[0].text, /held by an interface layer/);
      return Array.from(displacementsOf(run).values);
    }, { options }));
  assert.deepEqual(values[1], values[0]);
  assert.deepEqual(values[2], values[0]);
});

test("a model in MixedHybridFormulation is glued by the point tie on request, and told so where it must", () => {
  withModel(plates({ parameters: ["Parameter;GlueMethod;PointTie"] }), (model) =>
    assert.match(said(solver.run(model, "statics"), "glued-pair")[0].text, /grid points tied by their translations/),
  { options: MIXED });
  // A model that asked for nothing is told what to write where the layer does not run.
  withModel(plates({ parameters: [] }), (model) =>
    assert.throws(() => solver.run(model, "statics", { condensation: { units: "all" } }),
      /default in MixedHybridFormulation.*the condensed path.*give the model parameter GlueMethod = PointTie/),
  { options: { ...MIXED, condensation: true } });
});

// The forces of the layer are in the balance of the grid points, and its energy is listed: its share of the whole says
// how much the joint gives.
test("an interface layer gives its forces and its energy as an element", () => {
  const control = ["NodeForceOutput;All", "ElemStrainEnergyOutput;All"];
  withModel(plates({ control }), (model) => {
    const run = solver.run(model, "statics");
    const energies = run.elementTables.filter((t) => t.kind === "strainEnergy");
    const layer = energies.find((t) => t.elementType === "GlueLayer");
    assert.ok(layer, "an energy table of the layer");
    const total = (table) => {
      const stride = table.values.length / table.ids.length;
      return Array.from(table.ids).reduce((sum, id, row) => sum + (id > 0 ? table.values[stride * row] : 0), 0);
    };
    const [ofLayer, ofShells] = [total(layer), total(energies.find((t) => t.elementType === "ShellQuad4"))];
    assert.ok(ofLayer > 0 && ofLayer < 0.2 * ofShells, `${ofLayer} for ${ofShells}`);
    assert.ok(Math.min(...Array.from(layer.ids).filter((id) => id > 0)) > 102, "IDs after those of the model");
  });
});

test("a GlueMethod that is neither PointTie nor InterfaceLayer is refused", () => {
  withModel(plates({ parameters: ["Parameter;GlueMethod;Mortar"] }), (model) => {
    const refusals = model.checkSupport("statics").refusals.filter((d) => d.code === "invalid-parameter");
    assert.equal(refusals.length, 1, JSON.stringify(model.checkSupport("statics").refusals));
    assert.equal(refusals[0].field, "GlueMethod");
    assert.match(refusals[0].text, /PointTie.*InterfaceLayer.*found the text "Mortar"/);
    assert.throws(() => solver.run(model, "statics"), /GlueMethod/);
  });
});

test("an interface layer asked of a reader that does not give the surfaces of the bodies is refused", () => {
  const reader = new Proxy(oor.core, { get: (target, name) => {
    if (name === "queryParameterNames")
      return () => Object.fromEntries(target.queryCatalogue().filter((query) => query.name !== "contactFacesTable")
        .map((query) => [query.name, query.parameters.map((parameter) => parameter.name)]));
    const value = Reflect.get(target, name);
    return typeof value === "function" ? value.bind(target) : value;
  } });
  const reads = new Proxy(oor, { get: (target, name) => (name === "core" ? reader : target[name]) });
  withModel(plates(), (model) => assert.throws(() => solver.run(model, "statics"), /contactFacesTable/),
    { reader: reads });
  withModel(plates({ parameters: [] }), (model) => solver.run(model, "statics"), { reader: reads });
});

test("an interface layer is one for every subcase", () => {
  withModel(plates({ contacts: ["5", "5"] }), (model) =>
    assert.equal(solver.run(model, "statics").nodalTables.length, 2));
  for (const [second, found] of [["6", "6"], [null, "none"]])
    withModel(plates({ contacts: ["5", second] }), (model) =>
      assert.throws(() => solver.run(model, "statics"),
        new RegExp(`expected subcase 2 to select .* = 5.*found ${found}`)));
});

test("an interface layer that finds nothing to hold is warned", () => {
  withModel(plates({ gap: 0.15, analysis: 103 }), (model) => {
    const run = solver.run(model, "modes");
    assert.equal(said(run, "glued-pair-ties-nothing")[0]?.severity, "warning");
    assert.equal(said(run, "glued-pair").length, 0);
  });
});

test("an interface layer runs on the full path alone", () => {
  withModel(plates(), (model) => {
    const [full, chosen] = [{}, { condensation: { units: "automatic" } }].map((settings) =>
      Array.from(displacementsOf(solver.run(model, "statics", settings)).values));
    assert.deepEqual(chosen, full, "the solver chooses the full path");
    for (const units of ["all", "recommended"])
      assert.throws(() => solver.run(model, "statics", { condensation: { units } }),
        /interface layer.*the condensed path/);
  }, { options: { condensation: true } });
});
