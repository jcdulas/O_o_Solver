// The derivatives of the eigenvalues of a preloaded structure, against differences of whole analyses: the normal modes
// of a prestressed structure, the buckling under a constant preload, and the load stiffness of the pressures that
// follow their surface and of the centrifugal forces; for a sizing, a density and the position of a grid point.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";
import { real } from "../helpers/static-models.mjs";

const FORMULATIONS = ["ClassicFormulation", "MixedHybridFormulation"];
const VARIABLES = ["DesignVar;1;T;2.;0.5;5.", "DesignVar;2;A;30.;5.;90.", "DesignVar;3;RHO;3.;1.;9.", "DesignVar;4;X;0.;-5.;5."];

// Static subcases 1 (a compression along X with a pressure) and 2 (a tension along Y, a temperature and a rotation),
// modes 3 under the prestress of 2, buckling 4 of 1 under the constant preload of 2, buckling 5 of 1 alone.
const CONTROL = ["[executive]", "SolutionSequence;101", "[case]", "SinglePointConstrSelection;1",
  "SubcaseStart;1", "StaticLoadSelection;2", "SubcaseStart;2", "StaticLoadSelection;3",
  "TemperatureSelection;8;TemperatureLoadPart", "SubcaseStart;3", "EigenMethodSelection;6", "StaticSubcaseSelection;2",
  "SubcaseStart;4", "EigenMethodSelection;7", "StaticSubcaseSelection;1", "StaticSubcaseSelection;2;Preload",
  "SubcaseStart;5", "EigenMethodSelection;7", "StaticSubcaseSelection;1", "[model]"];
// A plate of nx × ny quadrilaterals on its four edges, a stiffener along its middle line and a mass on it.
function plate(formulation, { nx = 4, ny = 4, a = 300, b = 260, more = [] } = {}) {
  const node = (i, j) => 1 + i + (nx + 1) * j, at = (i, n, length) => (length * i) / n;
  const records = ["IsoMat;1;70000.;;0.3;3.;2.e-5;0.", "ShellProp;1;1;2.;1;;1", "IsoMat;2;210000.;;0.3;3.;1.e-5;0.",
    "BarProp;2;2;30.;400.;900.;700.", "Parameter;CoupledMass;1", "Parameter;WeightToMass;1.e-9",
    "LanczosEigenMethod;6;;;3", "LanczosEigenMethod;7;;;2", "DefaultTemperatureLoad;8;-8.",
    "RotationalForceLoad;3;0;;4.;0.;0.;1.", `Parameter;ElementFormulation;${formulation}`,
    "Parameter;GeometryDeclarations;Given", ...VARIABLES, "DesignPropRelationLinear;1;ShellProp;1;thickness;;;;1;1.",
    "DesignPropRelationLinear;2;BarProp;2;area;;;;2;1.", "DesignMatRelationLinear;3;IsoMat;1;density;;;;3;1.",
    `DesignNodeMove;4;${node(1, 1)};0;1.;1.;0.6;0.`];
  for (let j = 0; j <= ny; ++j)
    for (let i = 0; i <= nx; ++i) {
      const isInside = i > 0 && i < nx && j > 0 && j < ny;
      records.push(`Node;${node(i, j)};;${real(at(i, nx, a) + (isInside ? 7 * (j % 2) : 0))};${real(at(j, ny, b))};0.`);
      if (!isInside) records.push(`SinglePointConstrList;1;3;${node(i, j)}`);
      if (i === 0) records.push(`SinglePointConstrList;1;1;${node(i, j)}`);
      if (j === 0) records.push(`SinglePointConstrList;1;2;${node(i, j)}`);
      if (i === nx) records.push(`PointForceLoad;2;${node(i, j)};;${j % ny ? 20 : 10}.;-1.;0.;0.`);
      if (j === ny) records.push(`PointForceLoad;3;${node(i, j)};;${i % nx ? 50 : 25}.;0.;1.;0.`);
      if (i < nx && j < ny) records.push(`ShellPressureLoad;2;0.002;${1 + i + nx * j}`,
        `ShellQuad4;${1 + i + nx * j};1;${node(i, j)};${node(i + 1, j)};${node(i + 1, j + 1)};${node(i, j + 1)}`);
    }
  for (let j = 0; j < ny; ++j) records.push(`Bar2;${100 + j};2;${node(nx / 2, j)};${node(nx / 2, j + 1)};0.;;0.;1.`);
  records.push(`PointMassInertia;200;${node(nx / 2, 1)};;2.e4`);
  return { inside: node(1, 2), text: [...CONTROL, ...records, ...more, ""].join("\n") };
}
function withProblem(text, parts, options, action, readOptions = undefined) {
  oor.writeFile("/work/design-preloads.oos", text);
  const read = oor.readModel("/work/design-preloads.oos", { strict: true });
  let problem, model;
  try {
    problem = solver.optimizationFromReader(oor, read, parts, options);
    return action(problem);
  } finally { problem?.delete(); model?.delete(); read.delete(); }
}
const POINT = [1.8, 26, 3.4, 1.5];
function checkGradients(problem, tolerance, x = POINT) {
  const point = problem.evaluate(x);
  try {
    const found = point.gradients().responses, expected = point.gradients({ method: "finiteDifference" }).responses;
    assert.ok(found.length > 0);
    found.forEach((response, r) => {
      const scale = Math.max(...expected[r].values.map((v, k) => Math.abs(v * [2, 30, 3, 100][k % 4])));
      assert.ok(scale > 0, `response ${response.id} moves`);
      response.values.forEach((value, k) => assert.ok(
        Math.abs(value - expected[r].values[k]) * [2, 30, 3, 100][k % 4] <= tolerance * scale,
        `response ${response.id}, variable ${k % 4 + 1}: ${value}, ${expected[r].values[k]}`));
    });
    return found;
  } finally { point.delete(); }
}
// The same along one direction of the design, three evaluations in place of a gradient by differences.
function checkDirection(problem, tolerance, x = POINT) {
  const direction = [0.3, 4, -0.5, 1.2], step = 2e-3;
  const at = (sign) => {
    const point = problem.evaluate(x.map((v, k) => v + sign * step * direction[k]));
    try { return point.values().responses.map((response) => response.values[0]); } finally { point.delete(); }
  };
  const [plus, minus] = [at(1), at(-1)], point = problem.evaluate(x);
  try {
    point.gradients().responses.forEach((response, r) => {
      const rate = response.values.reduce((sum, value, k) => sum + value * direction[k], 0);
      const expected = (plus[r] - minus[r]) / (2 * step);
      assert.ok(Math.abs(rate - expected) < tolerance * Math.abs(expected), `response ${response.id}: ${rate}, ${expected}`);
    });
  } finally { point.delete(); }
}
const eigenvalues = [{ id: 10, type: "Eigenvalue", attributeA: 1 }, { id: 11, type: "Frequency", attributeA: 2 }];
const factors = [{ id: 20, type: "BucklingFactor", attributeA: 1 }, { id: 21, type: "BucklingFactor", attributeA: 2 }];

// The elements of the mixed formulation need fewer of them, here of degree 2.
const CHECK = { ClassicFormulation: (problem) => checkGradients(problem, 2e-5),
  MixedHybridFormulation: (problem) => checkDirection(problem, 1e-4) };
const MESH = { ClassicFormulation: {}, MixedHybridFormulation: { nx: 2, ny: 2, more: ["Parameter;MixedHybridDegree;2"] } };
for (const formulation of FORMULATIONS) {
  test(`${formulation}: the derivatives of the modes of a prestressed plate`, () => {
    const { text, inside } = plate(formulation, MESH[formulation]);
    const fields = [{ id: 12, type: "Displacement", attributeA: 3, targets: [inside], mode: 1 }];
    withProblem(text, { responses: [...eigenvalues, ...(formulation === "ClassicFormulation" ? fields : [])] },
      { analyses: { modes: [3] } }, CHECK[formulation]);
  });
  for (const [subcase, what] of [[5, "a pressure that follows it"], [4, "a constant preload"]])
    test(`${formulation}: the derivatives of the load factors of a plate under ${what}`, () =>
      withProblem(plate(formulation, MESH[formulation]).text, { responses: factors }, { analyses: { buckling: [subcase] } },
        CHECK[formulation]));
}

test("the modes and the buckling of a design beside its static subcases", () => {
  const { text, inside } = plate("ClassicFormulation");
  const responses = [...eigenvalues.map((r) => ({ ...r, subcases: [3] })), ...factors.map((r) => ({ ...r, subcases: [4] })),
    { id: 30, type: "Displacement", attributeA: 3, targets: [inside], subcases: [1] }];
  withProblem(text, { responses }, { analyses: { statics: [1], modes: [3], buckling: [4] } }, (problem) => {
    const found = checkGradients(problem, 2e-5);
    assert.deepEqual(found.map((response) => response.id), [10, 11, 20, 21, 30]);
  });
});

test("the second derivatives of preloaded eigenvalues, against differences of the gradients", () => {
  const { text } = plate("ClassicFormulation");
  for (const [analyses, response] of [[{ modes: [3] }, eigenvalues[0]], [{ buckling: [4] }, factors[0]],
    [{ buckling: [5] }, factors[0]]])
    withProblem(text.replace(/DesignVar;4.*\n/, "").replace(/DesignNodeMove.*\n/, ""), { responses: [response] },
      { analyses }, (problem) => {
        const x = POINT.slice(0, 3), direction = [0.4, 5, 0.7], step = 1e-4;
        const at = (sign) => {
          const point = problem.evaluate(x.map((v, k) => v + sign * step * direction[k]));
          try { return [...point.gradients().responses[0].values]; } finally { point.delete(); }
        };
        const [plus, minus] = [at(1), at(-1)], point = problem.evaluate(x);
        try {
          const product = point.hessianVector({ responses: { [response.id]: [1] } }, direction).values;
          const expected = plus.map((v, k) => (v - minus[k]) / (2 * step));
          const scale = Math.max(...expected.map((v, k) => Math.abs(v * direction[k])));
          product.forEach((value, k) => assert.ok(Math.abs(value - expected[k]) * direction[k] < 1e-3 * scale,
            `${JSON.stringify(analyses)}, ${k + 1}: ${value}, ${expected[k]}`));
        } finally { point.delete(); }
      });
});

test("the shape of a ring whose pressure follows it", () => {
  // A quarter of a ring of ShellQuad4: the load factor of the pressure, which its load stiffness lowers from 4 to 3
  // times EI/R³, for its thickness and a grid point that leaves the circle.
  const radius = 100, count = 8, records = ["IsoMat;1;2.1e5;;0.", "ShellProp;1;1;1.;1", "LanczosEigenMethod;7;;;1",
    "DesignVar;1;T;1.;0.5;2.", "DesignVar;2;X;0.;-5.;5.", "DesignPropRelationLinear;1;ShellProp;1;thickness;;;;1;1.",
    "DesignNodeMove;2;7;0;1.;1.;1.;0.", "DesignNodeMove;2;8;0;1.;1.;1.;0."];
  for (let i = 0; i <= count; ++i)
    for (let k = 0; k < 2; ++k) {
      const angle = (i * Math.PI) / 2 / count, id = 1 + 2 * i + k;
      records.push(`Node;${id};;${real(i === count ? 0 : radius * Math.cos(angle))};${real(radius * Math.sin(angle))};${real(5 * k)}`,
        `SinglePointConstrList;1;${i === 0 ? 23456 : i === count ? 13456 : 345};${id}`);
      if (k === 0 && i < count)
        records.push(`ShellQuad4;${1 + i};1;${id};${id + 2};${id + 3};${id + 1}`, `ShellPressureLoad;2;-1.;${1 + i}`);
    }
  const text = ["[executive]", "SolutionSequence;105", "[case]", "SinglePointConstrSelection;1", "SubcaseStart;1",
    "StaticLoadSelection;2", "SubcaseStart;2", "EigenMethodSelection;7", "[model]", ...records, ""].join("\n");
  // In statics first: the shells around a grid point that moves turn their shared normals with it. The thin ring is
  // ill-conditioned: its responses move by 2e-11 with the rounding of the element matrices, and the gradients by
  // differences, whose step is small, by 2e-5 to 4e-5 of the scale of this check (central differences with a step of
  // 1e-2 agree with the gradients to 4e-8). Hence the tolerance.
  const NOISE = 1e-4;
  withProblem(text.replace("[model]", `[model]\nPointForceLoad;2;1;;1.;1.;0.;0.`),
    { responses: [{ id: 30, type: "Displacement", attributeA: 1, targets: [1], subcases: [1] }] },
    { analyses: { statics: [1] } }, (problem) => checkGradients(problem, NOISE, [1.1, 0.8]));
  withProblem(text, { responses: [factors[0]] }, { analyses: { buckling: [2] } }, (problem) => {
    const unit = (2.1e5 / 12) / radius ** 3;
    const point = problem.evaluate([1, 0]);
    const value = point.values().responses[0].values[0];
    point.delete();
    assert.ok(Math.abs(value - 3 * unit) < 0.04 * 3 * unit, `${value} for ${3 * unit}`);
    const [factor] = checkGradients(problem, NOISE, [1.1, 0.8]);
    assert.ok(Math.abs(factor.values[1]) > 1e-6, "the shape moves the factor");
  });
});

// A square tube of bars on two supports, the same in its two bending planes: double roots, under an axial prestress.
test("the derivatives of a double root of a prestressed beam and of its buckling", () => {
  const count = 6, records = ["IsoMat;1;210000.;;0.3;7.85e-9", "BarProp;1;1;100.;1200.;1200.;2000.", "Parameter;CoupledMass;1",
    "LanczosEigenMethod;6;;;2", "LanczosEigenMethod;7;;;2", "DesignVar;1;E;210000.;1.e5;3.e5", "DesignVar;2;K;500.;100.;900.",
    "DesignMatRelationLinear;1;IsoMat;1;youngsModulus;;;;1;1.", "DesignElemRelationLinear;2;SpringDofInline;50;stiffness;;;;2;1.",
    `SpringDofInline;50;500.;${count + 1};1`, `PointForceLoad;2;${count + 1};;-900.;1.;0.;0.`,
    `PointForceLoad;3;${count + 1};;2000.;1.;0.;0.`];
  for (let i = 0; i <= count; ++i) {
    records.push(`Node;${i + 1};;${real((600 * i) / count)};0.;0.`, `SinglePointConstrList;1;${i === 0 ? 1234 : i === count ? 23 : 4};${i + 1}`);
    if (i < count) records.push(`Bar2;${i + 1};1;${i + 1};${i + 2};0.;;1.;0.`);
  }
  const text = ["[executive]", "SolutionSequence;101", "[case]", "SinglePointConstrSelection;1", "SubcaseStart;1",
    "StaticLoadSelection;2", "SubcaseStart;2", "StaticLoadSelection;3", "SubcaseStart;3", "EigenMethodSelection;6",
    "StaticSubcaseSelection;2", "SubcaseStart;4", "EigenMethodSelection;7", "StaticSubcaseSelection;1",
    "StaticSubcaseSelection;2;Preload", "[model]", ...records, ""].join("\n");
  // Every mode of a pair moves as the other: N = P·(EA/L)/(EA/L + k) and the Euler load π²·EI/L².
  const exact = (E, k) => {
    const share = ((E * 100) / 600) / ((E * 100) / 600 + k), euler = (Math.PI ** 2 * E * 1200) / 600 ** 2;
    return { root: ((Math.PI / 600) ** 2 * (euler + 2000 * share)) / (7.85e-9 * 100), factor: (euler + 2000 * share) / (900 * share) };
  };
  const responses = [...eigenvalues.map((r) => ({ ...r, type: "Eigenvalue", subcases: [3] })),
    ...factors.map((r) => ({ ...r, subcases: [4] }))];
  withProblem(text, { responses }, { analyses: { modes: [3], buckling: [4] } }, (problem) => {
    const point = problem.evaluate([210000, 500]);
    try {
      const values = point.values().responses, gradients = point.gradients().responses;
      for (const [r, name] of [[0, "root"], [1, "root"], [2, "factor"], [3, "factor"]]) {
        const value = exact(210000, 500)[name];
        assert.ok(Math.abs(values[r].values[0] - value) < 2e-3 * value, `${name}: ${values[r].values[0]}, ${value}`);
        for (const [k, h] of [[0, 210], [1, 0.5]]) {
          const move = (s) => exact(210000 + (k === 0 ? s * h : 0), 500 + (k === 1 ? s * h : 0))[name];
          const rate = (move(1) - move(-1)) / (2 * h);
          assert.ok(Math.abs(gradients[r].values[k] - rate) < 3e-3 * Math.abs(rate),
            `${name} ${r}, variable ${k + 1}: ${gradients[r].values[k]}, ${rate}`);
        }
      }
    } finally { point.delete(); }
  });
});
