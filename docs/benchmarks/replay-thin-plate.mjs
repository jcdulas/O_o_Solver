// From the repository root, extract thin-plate-inputs.zip into build/thin-plate first.
//
// Checks that every error of thin-plate-results.json is still the one the solver gives (to 1e-4 percentage points),
// names every error that moved, and fails then. The WebAssembly workflow runs it on each build. With --write, the
// errors that moved replace the stored ones: after a change that moves them on purpose, write them, and give
// docs/thin-plate-solid-bending.md the new values in the same commit.
import assert from "node:assert/strict";
import { readFileSync, writeFileSync } from "node:fs";
import { join } from "node:path";
import { CLASSIC, MIXED, nodal, runModel } from "../../wasm/test/validation/support.mjs";

// An error that moved is stored with ten significant digits.
const STORED_DIGITS = 10;

// The text of the results: the reference as `stored` has it, then one case per line.
function resultsText(stored, cases) {
  const field = ([key, value]) =>
    `${JSON.stringify(key)}: ${Array.isArray(value) ? `[${value.join(", ")}]` : JSON.stringify(value)}`;
  const lines = cases.map(sample => `    {${Object.entries(sample).map(field).join(", ")}}`);
  const head = stored.slice(0, stored.indexOf(`  "cases": [`));
  return `${head}  "cases": [\n${lines.join(",\n")}\n  ]\n}\n`;
}

const write = process.argv.includes("--write");
const directory = process.argv.slice(2).find(argument => argument !== "--write") ?? "build/thin-plate";
const results = new URL("thin-plate-results.json", import.meta.url);
const stored = readFileSync(results, "utf8");
const { reference, cases } = JSON.parse(stored);
const moved = [];
for (const sample of cases) {
  const { mesh, formulation, degree, centreNodes } = sample;
  let model = readFileSync(join(directory, mesh + ".oos"), "utf8");
  if (degree !== null) model += `Parameter;MixedHybridDegree;${degree}\n`;
  const run = runModel(model, formulation === "mixed" ? MIXED : CLASSIC);
  const deflection = -centreNodes.reduce((sum, id) => sum + nodal(run, "displacements", id)[2], 0) / 2;
  const wError = 100 * (deflection / reference.centreDeflectionMetres - 1);
  const card = mesh.startsWith("tet") ? "SolidTetra" : "SolidHexa";
  const table = run.elementTables.find(t => t.elementType === card && t.kind === "stress" && t.subcase === 1);
  const columns = ["oxx", "oyy"].map(component => table.components.indexOf(component));
  assert.ok(columns.every(col => col >= 0));
  const errors = centreNodes.map((id, face) => {
    const expected = face === 0 ? reference.bottomStressPa : reference.topStressPa;
    const values = [];
    table.nodeIds.forEach((node, row) => {
      if (node === id) for (const col of columns) {
        const stress = table.values[row * table.components.length + col];
        values.push(100 * Math.abs(stress / expected - 1));
      }
    });
    assert.ok(values.length > 0, `Missing corner stress at node ${id}`);
    return Math.max(...values);
  });
  const stressError = Math.max(...errors);
  const reactions = run.nodalTables.find(t => t.kind === "singlePointConstrForces" && t.subcase === 1);
  const vertical = reactions.ids.reduce((sum, _, i) => sum + reactions.values[6 * i + 2], 0);
  const label = [mesh, formulation, degree].filter(Boolean).join(" ");
  console.log(`${label}: deflection ${wError.toFixed(5)}%, surface stress ${stressError.toFixed(5)}%`);
  assert.ok(Math.abs(vertical - 250) < 1e-4, `${label}: vertical reaction ${vertical} N`);
  for (const [name, key, value] of [["deflection", "deflectionErrorPct", wError],
                                    ["surface stress", "surfaceStressErrorPct", stressError]]) {
    if (Math.abs(value - sample[key]) < 1e-4)
      continue;
    moved.push(`${label} ${name}: stored ${sample[key]} %, found ${value} %`);
    sample[key] = Number(value.toPrecision(STORED_DIGITS));
  }
}
if (write) {
  writeFileSync(results, resultsText(stored, cases));
  console.log(`Wrote the errors of ${cases.length} plate calculations; ${moved.length} had moved.`);
} else {
  assert.deepEqual(moved, [], "errors moved: write them with --write and update docs/thin-plate-solid-bending.md");
  console.log(`Verified ${cases.length} plate calculations.`);
}
