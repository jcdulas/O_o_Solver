// The orthotropic solid material (OrthoMat3D): the strains of a cube under a uniaxial stress along each of its axes, and
// under a temperature rise, against Hooke's law (R. M. Jones, "Mechanics of Composite Materials", 2nd edition, Taylor &
// Francis, 1999, eq. 2.24): ε_i = σ_i/E_i, ε_j = −ν_ij·σ_i/E_i, ε = α·ΔT.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { solver } from "../helpers/runtime.mjs";
import { real, withModel } from "../helpers/static-models.mjs";

const E = [140000, 10000, 8000], NU = { "01": 0.3, "02": 0.25, "12": 0.4 }, G = [5000, 4000, 3000];
const EXPANSION = [1e-6, 25e-6, 30e-6];
const CARD = `OrthoMat3D;1;${E.map(real).join(";")};${NU["01"]};${NU["02"]};${NU["12"]};${G.map(real).join(";")};1.6e-9;` +
  `${EXPANSION.join(";")};20.`;
// −ν_ij/E_i, symmetric.
const compliance = (i, j) => i === j ? 1 / E[i] : -NU[`${Math.min(i, j)}${Math.max(i, j)}`] / E[Math.min(i, j)];
const CORNERS = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
const node = (x) => 1 + CORNERS.findIndex((corner) => corner.every((value, k) => value === x[k]));

// The displacement of the corner (1, 1, 1) of a unit cube held on its three planes through the origin: the strains.
function strains({ formulation, axis, rise, material = CARD }) {
  const records = [material, "SolidProp;1;1", "SolidHexa;1;1;1;2;3;4;5;6;7;8",
    ...CORNERS.map((x, i) => `Node;${i + 1};;${x.map(real).join(";")}`)];
  for (let c = 0; c < 3; ++c)
    records.push(`SinglePointConstrList;1;${c + 1};${CORNERS.flatMap((x, i) => x[c] === 0 ? [i + 1] : []).join(";")}`);
  const control = ["SinglePointConstrSelection;1", "SubcaseStart;1", "DisplacementOutput;All"];
  if (axis !== undefined) {
    // A pressure of −100, a tension, on the face of normal `axis`, named by two opposite corners.
    const first = [0, 0, 0], second = [1, 1, 1];
    first[axis] = 1;
    records.push(`FacePressureLoad;2;1;-100.;;;;${node(first)};${node(second)}`);
    control.push("StaticLoadSelection;2");
  }
  if (rise !== undefined) {
    records.push(`DefaultTemperatureLoad;3;${real(20 + rise)}`);
    control.push("TemperatureSelection;3;TemperatureLoadPart");
  }
  const text = ["[executive]", "SolutionSequence;101", "[case]", ...control, "[model]", ...records,
    `Parameter;ElementFormulation;${formulation}`, "Parameter;GeometryDeclarations;Given", ""].join("\n");
  return withModel(text, (model) => {
    const table = solver.run(model, "statics").nodalTables.find((t) => t.kind === "displacements");
    const at = Array.from(table.ids).indexOf(7) * 6;
    return [0, 1, 2].map((c) => table.values[at + c]);
  });
}
const near = (actual, expected) => actual.forEach((value, k) =>
  assert.ok(Math.abs(value - expected[k]) < 1e-9 * Math.max(...expected.map(Math.abs)), `${actual}, expected ${expected}`));

for (const formulation of ["ClassicFormulation", "MixedHybridFormulation"])
  test(`${formulation}: an orthotropic cube under a stress along each axis`, () => {
    for (let axis = 0; axis < 3; ++axis)
      near(strains({ formulation, axis }), [0, 1, 2].map((j) => 100 * compliance(axis, j)));
  });

test("an orthotropic cube expands along its axes", () => {
  near(strains({ formulation: "ClassicFormulation", rise: 80 }), EXPANSION.map((a) => 80 * a));
});

test("an orthotropic material that would give energy is refused", () => {
  // ν12 above √(E1/E2) = 3.7: a stress along both axes would do negative work.
  const material = CARD.replace(";0.3;0.25;", ";4.;0.25;");
  assert.notEqual(material, CARD);
  assert.throws(() => strains({ formulation: "ClassicFormulation", axis: 0, material }), /store energy/);
});
