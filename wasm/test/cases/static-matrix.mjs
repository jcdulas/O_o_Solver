import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { solver, info } from "../helpers/runtime.mjs";
import { product, label, lineModel, withModel, displacement, near, assertFinite,
  LINE_ELEMENTS, MASS_SETS } from "../helpers/static-models.mjs";
import { SURFACE_ELEMENTS, SOLID_ELEMENTS, PLANE_ELEMENTS, AXISYM_ELEMENTS, surfaceModel, solidModel, planeModel,
  axisymModel, curvedBeamModel } from "../helpers/surface-models.mjs";

// Exhaustive Cartesian product of the declared finite domains. No random sampling or discarded combinations.
export const LINE_AXES = {
  element: LINE_ELEMENTS,
  load: ["force", "gravity", "thermal", "deformation"],
  nsm: MASS_SETS,
  coupled: [0, 1],
  weight: [0.5, 1],
  constraint: ["list", "union"],
  scope: ["local", "global"],
};
let count = 0;
for (const values of product(LINE_AXES)) {
  ++count;
  test(`line matrix ${label(values)}`, () => {
    const { text, expected } = lineModel(values);
    withModel(text, model => {
      const support = model.checkSupport("statics");
      assert.equal(support.isComplete, true, JSON.stringify(support.refusals));
      const run = solver.run(model, "statics");
      assertFinite(run);
      near(displacement(run), expected, "independent axial solution");
    });
  });
}
test("line matrix contains every declared Cartesian combination exactly once", () => {
  assert.equal(count, Object.values(LINE_AXES).reduce((n, values) => n * values.length, 1));
  assert.equal(count, 1600);
});

for (const values of product({ element: LINE_ELEMENTS, nsm: MASS_SETS, propertyMass: [0, 1],
  load: ["gravity", "acceleration"], sign: [-1, 0, 1] }))
  test(`mass and load boundaries ${label(values)}`, () => {
    const { text, expected } = lineModel(values);
    withModel(text, model => {
      const run = solver.run(model, "statics");
      assertFinite(run);
      near(displacement(run), expected);
    });
  });

for (const values of product({ element: LINE_ELEMENTS, load: ["force1", "thermal", "deformation"],
  constraint: ["point"], sign: [-1, 1], modulus: [500, 2000], length: [1, 6] }))
  test(`point constraints and scaling ${label(values)}`, () => {
    const { text, expected } = lineModel(values);
    withModel(text, model => near(displacement(solver.run(model, "statics")), expected));
  });

for (const threads of [1, 2, 4, 8].filter(n => n <= info.maximumThreads))
  for (const values of product({ element: LINE_ELEMENTS, nsm: MASS_SETS }))
    test(`selected masses at ${threads} threads ${label(values)}`, () => {
      const { text, expected } = lineModel({ ...values, load: "gravity" });
      withModel(text, model => near(displacement(solver.run(model, "statics", { threads })), expected));
    });

for (const values of product({ element: SURFACE_ELEMENTS, load: ["force", "gravity"], nsm: MASS_SETS,
  coupled: [0, 1], weight: [0.5, 1] }))
  test(`surface matrix ${label(values)}`, () => {
    const built = surfaceModel(values);
    const run = withModel(built.text, model => solver.run(model, "statics"));
    assertFinite(run);
    if (values.load === "force") {
      built.points.forEach(([x], i) => near(displacement(run, i + 1), 0.01 * x, "constant membrane stress"));
    } else {
      const reference = surfaceModel({ ...values, nsm: "none", density: built.densityEquivalent });
      const expected = withModel(reference.text, model => solver.run(model, "statics"));
      built.points.forEach((_, i) => near(displacement(run, i + 1), displacement(expected, i + 1), "equivalent area mass"));
    }
  });

for (const values of product({ element: SOLID_ELEMENTS, order: ["linear", "quadratic"],
  sign: [-1, 1], modulus: [500, 2000], coupled: [0, 1] }))
  test(`solid patch ${label(values)}`, () => {
    const built = solidModel(values);
    withModel(built.text, model => {
      const run = solver.run(model, "statics");
      assertFinite(run);
      built.points.forEach((p, i) => near(displacement(run, i + 1, built.axis),
        values.sign * 10 / values.modulus * p[built.axis], "constant solid stress"));
    });
  });

for (const values of product({ element: PLANE_ELEMENTS, sign: [-1, 1], modulus: [500, 2000], coupled: [0, 1] }))
  test(`plane patch ${label(values)}`, () => {
    const built = planeModel(values);
    withModel(built.text, model => {
      const run = solver.run(model, "statics");
      assertFinite(run);
      built.points.forEach(([x], i) => near(displacement(run, i + 1), values.sign * 10 / values.modulus * x,
        "constant plane stress"));
    });
  });

// The order applies to the triangle, which has its mid-side nodes or not; the quadrilaterals take one.
for (const values of [...product({ element: AXISYM_ELEMENTS, order: ["linear", "quadratic"], sign: [-1, 1],
  modulus: [500, 2000], coupled: [0, 1] })].filter(v => v.element === "AxisymTria6InlineMat" || v.order === "linear"))
  test(`axisymmetric patch ${label(values)}`, () => {
    const built = axisymModel(values);
    withModel(built.text, model => {
      const run = solver.run(model, "statics");
      assertFinite(run);
      built.points.forEach(([, z], i) => near(displacement(run, i + 1, 2), built.sigma / values.modulus * z,
        "constant axial stress of the ring"));
    });
  });

for (const values of product({ force: [-50, 100], modulus: [70000, 210000], radius: [2, 20] }))
  test(`curved beam quarter circle ${label(values)}`, () => {
    const built = curvedBeamModel(values);
    withModel(built.text, model => {
      const run = solver.run(model, "statics");
      assertFinite(run);
      near(displacement(run, 2, 0), built.expected, "Castigliano's deflection of the end of a curved bar");
    });
  });

// Two load cases with the same pressure on two faces of one solid are two loads: the face is part of the identity of
// a pressure when the cases are reduced to a basis. Each case of the run of both is the case run alone.
test("the same pressure on two faces of one solid in two load cases loads each face", () => {
  const model = both => ["[executive]", "SolutionSequence;101", "[case]", "SinglePointConstrSelection;42",
    "DisplacementOutput;All", ...(both ? ["SubcaseStart;5", "StaticLoadSelection;5"] : []),
    "SubcaseStart;13", "StaticLoadSelection;13", "[model]",
    "Node;21;;0.;0.;0.", "Node;22;;1.;0.;0.", "Node;23;;1.;1.;0.", "Node;24;;0.;1.;0.",
    "Node;25;;0.;0.;2.", "Node;26;;1.;0.;2.", "Node;27;;1.;1.;2.", "Node;28;;0.;1.;2.",
    "SolidHexa;9;1;21;22;23;24;25;26;27;28", "SolidProp;1;1", "IsoMat;1;3.E+7;;0.3",
    "SinglePointConstrList;42;123456;21;22;23;24", "SinglePointConstrList;42;456;25;26;27;28",
    "FacePressureLoad;5;9;1.;;;;28;26", "FacePressureLoad;13;9;1.;;;;26;23", ""].join("\n");
  const together = withModel(model(true), m => solver.run(m, "statics"));
  const alone = withModel(model(false), m => solver.run(m, "statics"));
  for (const node of [25, 26, 27, 28])
    for (const component of [0, 1, 2])
      near(displacement(together, node, component, 13), displacement(alone, node, component, 13),
        "the case of the face 22-23-27-26");
  // the pressure on the top face pushes down, the one on the side face along -x
  assert.ok(displacement(together, 27, 2, 5) < 0 && Math.abs(displacement(together, 27, 0, 13)) > 1e-9);
  assert.ok(displacement(together, 27, 0, 13) < 0);
});

