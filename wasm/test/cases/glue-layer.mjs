import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";
import { real } from "../helpers/static-models.mjs";

// The glued contact made by an interface layer (the model parameter GlueMethod = InterfaceLayer): what it says, what
// it refuses, what does not depend on the order of the bodies, and the analyses that take the model apart or derive
// it. Then the point tie of plates that a design thins, and in a superelement. The accuracy of the joints is checked by
// validation/glue.test.mjs, the points of the layer by the native checks.

const LAYER = "Parameter;GlueMethod;InterfaceLayer";
const TIE = "Parameter;GlueMethod;PointTie";

// Two plates of 2 × 1 × 0.1 of 3 × 2 cells (body 1, z = 0) and 2 × 1 cells (body 2, z = `gap`), glued by the contact
// table 5 (body 2 secondary) or 6 (body 1 secondary); body 1 clamped at x = 0 and pulled across at a corner.
// `skin`: the property of body 2; `cards`: more records of the model; `tolerance`: the distance between the surfaces of
// the plates within which the contact holds them.
function plates({ parameters = [LAYER], contacts = ["5"], gap = 0.1, control = [], analysis = 101, skin = 1,
  cards = [], tolerance = 0.02 } = {}) {
  const records = [];
  const bodies = [[0, 3, 2, 0], [100, 2, 1, gap]].map(([first, nx, ny, z]) => {
    const node = (i, j) => first + 1 + i + (nx + 1) * j;
    const elements = [];
    for (let j = 0; j <= ny; ++j)
      for (let i = 0; i <= nx; ++i) records.push(`Node;${node(i, j)};;${real(2 * i / nx)};${real(j / ny)};${real(z)}`);
    for (let j = 0; j < ny; ++j)
      for (let i = 0; i < nx; ++i) {
        elements.push(first + 1 + i + nx * j);
        records.push(`ShellQuad4;${elements.at(-1)};${first ? skin : 1};` +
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
    `ContactTable;5;;;1;;;Secondary;2;${tolerance};;;;1;Primary;1`,
    `ContactTable;6;;;1;;;Secondary;1;${tolerance};;;;1;Primary;2`,
    "SinglePointConstrList;1;123456;1;5;9", "PointForceLoad;2;4;;1.;0.;1.;1.", "LanczosEigenMethod;3;;;4",
    ...cards, ""].join("\n");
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
  const values = [[], [TIE]].map((parameters) =>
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

test("a model in MixedHybridFormulation is glued by the point tie on request", () => {
  withModel(plates({ parameters: [TIE] }), (model) =>
    assert.match(said(solver.run(model, "statics"), "glued-pair")[0].text, /grid points tied by their translations/),
  { options: MIXED });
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

// The parts of an analysis that take a model apart, or that derive its matrices element by element: the layer follows.
const FORMULATIONS = [["ClassicFormulation", {}], ["MixedHybridFormulation", MIXED]];

function assertSame(actual, expected, tolerance, what) {
  const largest = Math.max(...expected.map(Math.abs));
  assert.equal(actual.length, expected.length, what);
  expected.forEach((value, k) => assert.ok(Math.abs(actual[k] - value) <= tolerance * largest,
    `${what}, value ${k}: ${actual[k]} and ${value}`));
}

// The bounds cut the two plates into a few units: a mixed element has more unknowns.
const UNIT_BYTES = { ClassicFormulation: 20000, MixedHybridFormulation: 700000 };
for (const [name, options] of FORMULATIONS)
  test(`the condensed path takes an interface layer in ${name}`, () => {
    withModel(plates(), (model) => {
      const [full, condensed] = [{}, { condensation: { units: "all" } }].map((settings) =>
        solver.run(model, "statics", settings));
      assert.ok(condensed.condensation.condensedUnits.length >= 2, JSON.stringify(condensed.condensation));
      assertSame(Array.from(displacementsOf(condensed).values), Array.from(displacementsOf(full).values), 1e-8, name);
    }, { options: { ...options, condensation: { units: "automatic", maxUnitBytes: UNIT_BYTES[name] } } });
  });

// Body 2 of its own thickness and modulus: the layer reads the sections of the elements it joins.
const DESIGN = ["ShellProp;2;2;0.08;2;;2", "IsoMat;2;110000.;;0.3;2.E-9",
  "DesignVar;1;T1;0.1;0.01;1.", "DesignPropRelationLinear;1;ShellProp;1;thickness;;;;1;1.",
  "DesignVar;2;T2;0.08;0.01;1.", "DesignPropRelationLinear;2;ShellProp;2;thickness;;;;2;1.",
  "DesignVar;3;E2;110000.;1000.;1.E6", "DesignMatRelationLinear;3;IsoMat;2;youngsModulus;;;;3;1."];
const GAP = 0.09; // the skins of the plates touch

for (const [name, options] of FORMULATIONS)
  for (const [analysis, kind, response] of [[101, "statics", "DesignRespStructural;10;TIP;Displacement;;;3;;4"],
    [103, "modes", "DesignRespStructural;10;ROOT;Eigenvalue;;;1"]])
    test(`the gradients of a model glued by an interface layer: solution ${analysis} in ${name}`, () => {
      oor.writeFile("/work/glue-design.oos", plates({ analysis, gap: GAP, skin: 2,
        parameters: [LAYER, "Parameter;MixedHybridDegree;2"], cards: [...DESIGN, response] }));
      const deck = oor.readModel("/work/glue-design.oos", { strict: true });
      const problem = solver.prepareOptimization(oor, deck, {}, { analyses: { [kind]: [1] } }, options);
      const valueAt = (x) => {
        const point = problem.evaluate(x);
        try { return point.values().responses[0].values[0]; } finally { point.delete(); }
      };
      const start = [0.1, 0.08, 110000];
      // Every variable apart, or all at once where a design point is long to compute, by relative steps.
      const directions = options === MIXED ? [[1, -0.7, 0.4]] : [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
      const point = problem.evaluate(start);
      try {
        const gradient = point.gradients().responses[0].values;
        for (const direction of directions) {
          const [plus, minus] = [1e-3, -1e-3].map((h) => valueAt(start.map((x, k) => x * (1 + h * direction[k]))));
          const difference = (plus - minus) / 2e-3;
          const derivative = start.reduce((sum, x, k) => sum + gradient[k] * x * direction[k], 0);
          assert.ok(Math.abs(derivative - difference) <= 1e-4 * Math.abs(difference),
            `along ${direction}: ${derivative} and ${difference}`);
        }
      } finally { point.delete(); problem.delete(); deck.delete(); }
    });

// The plates are thinned to half: their skins, together in the model, are then farther apart than the tolerance of the
// contact. What the design gives is what a model of these thicknesses gives with a tolerance that covers the gap.
for (const [name, options] of FORMULATIONS)
  test(`a design that thins glued plates keeps the grid points the point tie holds in ${name}`, () => {
    const tie = [TIE, "Parameter;MixedHybridDegree;2"];
    const tip = "DesignRespStructural;10;TIP;Displacement;;;3;;4";
    const [asGiven, thinned] = [[0.1, 0.08, 0.02], [0.05, 0.04, 0.1]].map(([first, second, tolerance]) =>
      plates({ gap: GAP, skin: 2, tolerance, parameters: tie, cards: [...DESIGN, tip] })
        .replace("ShellProp;1;1;0.1;", `ShellProp;1;1;${first};`)
        .replace("ShellProp;2;2;0.08;", `ShellProp;2;2;${second};`));
    const [design, model] = [asGiven, thinned].map((text) => {
      oor.writeFile("/work/glue-thin.oos", text);
      const deck = oor.readModel("/work/glue-thin.oos", { strict: true });
      const problem = solver.prepareOptimization(oor, deck, {}, {}, options);
      const point = problem.evaluate([0.05, 0.04, 110000]);
      try {
        return { value: point.values().responses[0].values[0],
          gradient: Array.from(point.gradients().responses[0].values) };
      } finally { point.delete(); problem.delete(); deck.delete(); }
    });
    assertSame([design.value], [model.value], 1e-9, "the displacement");
    design.gradient.forEach((value, k) => assertSame([value], [model.gradient[k]], 1e-6, `the derivative ${k}`));
  });

test("a design that moves a grid point of a face of an interface layer is refused", () => {
  oor.writeFile("/work/glue-shape.oos", plates({ cards: ["DesignVar;1;MOVE;0.;-1.;1.",
    "DesignNodeMove;1;101;0;1.;0.05;0.;0.", "DesignRespStructural;10;TIP;Displacement;;;3;;4"] }));
  const deck = oor.readModel("/work/glue-shape.oos", { strict: true });
  try {
    assert.throws(() => solver.prepareOptimization(oor, deck).evaluate(), /interface layer of the glued contact/);
  } finally { deck.delete(); }
});

// An external unit in the place of a glued plate that is free but for its glue: its grid points under the layer are its
// contour, though the caller gave none. The matrix of the plate alone, from its flexibility on grounded springs.
test("the interface layer joins an external unit to the rest of a model of ClassicFormulation", () => {
  const SPRING = 1000;
  const grids = [101, 102, 103, 104, 105, 106];
  const labels = grids.flatMap((grid) => [1, 2, 3, 4, 5, 6].map((c) => [grid, c]));
  const text = plates({ parameters: [] }).split("\n");
  const alone = text.filter((record) => /^(Node;10\d|ShellQuad4;10|ShellProp|IsoMat|\[|SolutionSequence)/.test(record));
  const cases = labels.flatMap((_, k) => [`SubcaseStart;${k + 1}`, `StaticLoadSelection;${10 + k}`]);
  const AXES = ["1.;0.;0.", "0.;1.;0.", "0.;0.;1."];
  const local = [...alone.slice(0, 3), "DisplacementOutput;All", ...cases, ...alone.slice(3),
    ...labels.flatMap(([grid, c], k) => [`${c < 4 ? "PointForceLoad" : "PointMomentLoad"};${10 + k};${grid};;1.;` +
      AXES[(c - 1) % 3], `SpringDofInline;${900 + k};${real(SPRING)};${grid};${c}`]), ""].join("\n");
  const n = labels.length;
  const flexibility = withModel(local, (model) => {
    const tables = solver.run(model, "statics").nodalTables.filter((t) => t.kind === "displacements");
    return labels.map((_, k) => Array.from(tables[k].values));
  });
  const stiffness = inverse(flexibility);
  for (let k = 0; k < n; ++k) stiffness[k][k] -= SPRING;
  const symmetric = stiffness.flatMap((row, i) => row.map((value, j) => 0.5 * (value + stiffness[j][i])));
  const unit = { zone: { id: 1, name: "upper plate", elements: [101, 102], boundary: [] }, labels,
    stiffness: symmetric };
  withModel(plates(), (model) => {
    const [full, external] = [{}, { externalUnits: [unit] }].map((settings) => {
      const table = displacementsOf(solver.run(model, "statics", settings));
      return Array.from(table.values);
    });
    assertSame(external, full, 1e-7, "displacements");
  });
  // In MixedHybridFormulation the layer acts on edges and faces, which such a matrix does not have.
  withModel(plates(), (model) => assert.throws(() => solver.run(model, "statics", { externalUnits: [unit] }),
    /external-unit-glue-contour.*element 10[12] of a zone glued to element/s), { options: MIXED });
});

// The inverse of a matrix given by its rows (Gauss-Jordan with row pivots).
function inverse(matrix) {
  const n = matrix.length;
  const rows = matrix.map((row, i) => [...row, ...matrix.map((_, j) => (i === j ? 1 : 0))]);
  for (let k = 0; k < n; ++k) {
    let pivot = k;
    for (let i = k + 1; i < n; ++i) if (Math.abs(rows[i][k]) > Math.abs(rows[pivot][k])) pivot = i;
    [rows[k], rows[pivot]] = [rows[pivot], rows[k]];
    const scale = rows[k][k];
    rows[k] = rows[k].map((value) => value / scale);
    for (let i = 0; i < n; ++i) {
      if (i === k) continue;
      const factor = rows[i][k];
      rows[i] = rows[i].map((value, j) => value - factor * rows[k][j]);
    }
  }
  return rows.map((row) => row.slice(n));
}

// The glued plates as a superelement held through springs by the residual structure, which has the points `boundary`
// alone, and across its plane by a support of its own on the edge 8-12; and the same model in one piece:
// action(whole, residual, part).
function onSuperelement(settings, options, boundary, action) {
  const text = plates(settings);
  const springs = boundary.flatMap((grid, k) =>
    [1, 2, 3].map((c) => `SpringDofInline;${500 + 3 * k + c};5000.;${grid};${c}`));
  const part = text.replace(/\nSinglePointConstrList.*/, "\nSinglePointConstrList;1;3;8;12").split("\n");
  const whole = [...part.slice(0, -1), ...springs, ""];
  const residual = [...part.filter((line) => !/^(Contact|ShellQuad4|PointForceLoad|SinglePoint)/.test(line) &&
    !(line.startsWith("Node;") && !boundary.includes(Number(line.split(";")[1])))).slice(0, -1), ...springs,
  "PointForceLoad;2;1;;0.;1.;0.;0.", ""];
  const on = (records, next) => withModel(records.join("\n"), next, { options });
  on(whole, (all) => on(residual, (rest) => on(part, (glued) => action(all, rest, glued))));
}
const joined = (boundary) => boundary.map((grid) => [grid, grid]);

for (const [name, options] of FORMULATIONS)
  for (const [glue, parameters] of [["an interface layer", [LAYER]], ["the point tie", [TIE]]])
    test(`a superelement glued by ${glue} gives the displacements of the whole model in ${name}`, () => {
      const boundary = [1, 2, 5, 6, 9, 10];
      onSuperelement({ parameters, control: ["MultiPointConstrForceOutput;All",
        "SinglePointConstrForceOutput;All"] }, options, boundary,
        (whole, residual, part) => {
          const full = solver.run(whole, "statics");
          const run = solver.runSuperelements(residual, [{ id: 1, model: part, boundary: joined(boundary) }],
            "statics");
          const own = run.superelements.find((entry) => entry.id === 1);
          assert.deepEqual(Array.from(displacementsOf(own).ids), Array.from(displacementsOf(full).ids));
          assertSame(Array.from(displacementsOf(own).values), Array.from(displacementsOf(full).values), 1e-7, name);
          assert.equal(said(run, "glued-pair").length, 1);
          for (const kind of parameters[0] === TIE ? ["singlePointConstrForces", "multiPointConstrForces"]
            : ["singlePointConstrForces"]) {
            const [forces, expected] = [own, full].map((result) =>
              Array.from(result.nodalTables.find((table) => table.kind === kind).values));
            assert.ok(Math.max(...expected.map(Math.abs)) > 0.01, `${kind} that carry the load`);
            assertSame(forces, expected, 1e-6, kind);
          }
        });
    });

// The ties hold the plates to one another and to nothing else: their forces balance. In MixedHybridFormulation some act
// on the unknowns of the edges, which the table reports at the grid points.
for (const [name, options] of FORMULATIONS)
  test(`the forces of the point tie balance in the modes in ${name}`, () =>
    withModel(plates({ parameters: [TIE], analysis: 103, control: ["MultiPointConstrForceOutput;All"] }), (model) => {
      const tables = solver.run(model, "modes").nodalTables.filter((table) => table.kind === "multiPointConstrForces");
      assert.equal(tables.length, 4);
      for (const table of tables)
        for (let c = 0; c < 3; ++c) {
          const forces = Array.from(table.ids, (_, row) => table.values[6 * row + c]);
          const sum = forces.reduce((total, force) => total + force, 0);
          assert.ok(Math.abs(sum) < 1e-9 * Math.max(...Array.from(table.values, Math.abs)),
            `mode ${table.step}, component ${c + 1}: ${sum}`);
        }
    }, { options }));

// In ClassicFormulation the ties make every translation of body 2, and so its whole mass, a function of the grid points
// of body 1. With these on the boundary the static reduction of the mass is exact.
test("a superelement glued by the point tie gives the frequencies of the whole model", () => {
  const boundary = Array.from({ length: 12 }, (_, k) => k + 1);
  onSuperelement({ parameters: [TIE], analysis: 103 }, {}, boundary, (whole, residual, part) => {
    const full = solver.run(whole, "modes");
    const run = solver.runSuperelements(residual, [{ id: 1, model: part, boundary: joined(boundary) }], "modes");
    const [own, expected] = [run.superelements.find((entry) => entry.eigenvalues.length > 0), full].map((result) =>
      result.eigenvalues[0].rows.map((row) => row.eigenvalue));
    assertSame(own, expected, 1e-8, "the eigenvalues");
  });
});

test("a boundary point that the point tie of a superelement ties to the other body is refused", () => {
  withModel(plates({ parameters: [] }), (model) => assert.throws(() => solver.runSuperelements(model,
    [{ id: 1, model, boundary: [[4, 4], [104, 104]] }], "statics"),
  /superelement-dependent-boundary.*boundary point 104 is tied.*GlueMethod = InterfaceLayer/s));
});
