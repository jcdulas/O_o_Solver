// Differential stiffness of the parts of a model that are not elements: the rigid elements.
//
// A rigid element carries a force from one point to another and turns it as it turns: a column clamped at its base
// and loaded at the end of a rigid extension of length c bends as E I v'' = P (δ + c θ − v), δ and θ the deflection
// and the slope of its top: with v(0) = v'(0) = 0, v = (δ + c θ)(1 − cos k x), k² = P / E I, and the conditions at
// the top give k L tan(k L) = L / c. Without that term (assembly::DifferentialStiffnessAssembler, "the rigid
// elements") the column buckled as if the extension were not there, under π² E I / 4 L², whatever its length.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";
import { real } from "../helpers/static-models.mjs";

function within(actual, expected, tolerance, what) {
  assert.ok(Math.abs(actual - expected) <= tolerance * Math.abs(expected), `${what}: ${actual}, expected ${expected}`);
}

function buckle(records) {
  oor.writeFile("/work/review-preloads.oos", ["[executive]", "SolutionSequence;105", "[case]",
    "SinglePointConstrSelection;1", "SubcaseStart;1", "StaticLoadSelection;2", "SubcaseStart;2",
    "StaticSubcaseSelection;1", "EigenMethodSelection;3", "[model]", ...records, ""].join("\n"));
  const deck = oor.readModel("/work/review-preloads.oos", { strict: true });
  let model;
  try {
    model = solver.modelFromReader(oor, deck);
    return solver.run(model, "buckling").eigenvalues.at(-1).rows[0].eigenvalue;
  } finally { model?.delete(); deck.delete(); }
}

// A column of 20 Bar2 along X (units: N, mm, MPa), section 20 × 10, clamped at grid point 1: its weaker bending (I1,
// across the 10 mm side) is in the XZ plane. `link` joins the top of the column to the loaded point 900, c further
// along X: a RigidBar, a RigidBodyStar, or a bar 10⁴ times as stiff as the column.
const COLUMN = { length: 1000, young: 70000, width: 20, depth: 10, count: 20 };
COLUMN.area = COLUMN.width * COLUMN.depth;
COLUMN.inertia = (COLUMN.width * COLUMN.depth ** 3) / 12;
function column(link, extension) {
  const { length, young, count, area, inertia } = COLUMN;
  const records = [`IsoMat;1;${real(young)};;0.3;2.7E-9`,
    `BarProp;1;1;${real(area)};${real(inertia)};${real((COLUMN.depth * COLUMN.width ** 3) / 12)};1000.`,
    `BarProp;2;1;${real(area * 1e4)};${real(inertia * 1e4)};` +
      `${real(((COLUMN.depth * COLUMN.width ** 3) / 12) * 1e4)};1.E+7`,
    "SinglePointConstrList;1;123456;1", "PointForceLoad;2;900;;1.;-1.;0.;0.", "LanczosEigenMethod;3;;;1"];
  for (let i = 0; i <= count; ++i) records.push(`Node;${i + 1};;${real((length * i) / count)};0.;0.`);
  for (let i = 0; i < count; ++i) records.push(`Bar2;${i + 1};1;${i + 1};${i + 2};0.;;0.;1.`);
  records.push(`Node;900;;${real(length + extension)};0.;0.`);
  const top = count + 1;
  records.push(link === "RigidBar" ? `RigidBar;800;${top};900;123456;;;123456`
    : link === "RigidBodyStar" ? `RigidBodyStar;800;${top};123456;900` : `Bar2;800;2;${top};900;0.;;0.;1.`);
  return records;
}

// The root of k L tan(k L) = L / c in (0, π/2), by bisection.
function criticalLoad(extension) {
  const { length, young, inertia } = COLUMN;
  let low = 1e-12, high = Math.PI / 2 - 1e-12;
  for (let step = 0; step < 200; ++step) {
    const middle = (low + high) / 2;
    if (middle * Math.tan(middle) < length / extension) low = middle; else high = middle;
  }
  const k = (low + high) / 2 / length;
  return young * inertia * k * k;
}

for (const link of ["RigidBar", "RigidBodyStar"])
  test(`a column loaded through a ${link} buckles as one loaded through a rigid extension`, () => {
    for (const extension of [200, 1000]) {
      const theory = criticalLoad(extension);
      within(buckle(column(link, extension)), theory, 1e-3, `${link}, extension ${extension}`);
      within(buckle(column(link, extension)), buckle(column("bar", extension)), 1e-3, `${link} against a stiff bar`);
    }
  });

// A LanczosEigenMethod with no desiredModeCount and no closed range computes the lowest root alone, and says so.
test("a method that asks for no number of roots and no closed range says that it gives the lowest root alone", () => {
  oor.writeFile("/work/review-preloads.oos", ["[executive]", "SolutionSequence;103", "[case]",
    "SinglePointConstrSelection;1", "EigenMethodSelection;3", "[model]", ...column("bar", 200).filter((r) =>
      !r.startsWith("LanczosEigenMethod") && !r.startsWith("PointForceLoad")), "LanczosEigenMethod;3", ""].join("\n"));
  const deck = oor.readModel("/work/review-preloads.oos", { strict: true });
  let model;
  try {
    model = solver.modelFromReader(oor, deck);
    const result = solver.run(model, "modes");
    assert.equal(result.eigenvalues[0].rows.length, 1);
    assert.ok(result.diagnostics.some((d) => d.code === "lowest-root-only"), "the information");
  } finally { model?.delete(); deck.delete(); }
});
