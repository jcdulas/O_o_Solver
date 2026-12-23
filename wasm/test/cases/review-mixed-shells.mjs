// Shells of the mixed hybrid formulation checked against another description of the same structure.
//
// The section law on a curved surface (docs/mixed-hybrid-formulation-spec.md, section 3.7), and against the thick ring
// whose fibres keep their length.
//
// The unknowns stay on the surface of the grid points. An offset section acts on the strains of the parallel surface at
// its offset, its bending strain is the change of its curvature tensor, and the terms of first order in ζ/R through
// the thickness are kept: a ring described with its grid at R − d and an offset d vibrates as the ring of radius R
// (with the law of the reference it vibrated as the ring of radius R + d: −4 % at d/R = 2 %), the plies of a ring under
// pressure take the strain w / r of its fibres (the inner one the more loaded; the plate law gave the opposite
// gradient, and −0.64 t/R on the displacement of a [0/90] ring), and a free heated ring has the same displacement and
// ply stresses whether its grid is on its middle surface, offset or under a bottomOffset.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";
import { real } from "../helpers/static-models.mjs";

const MIXED = { elementFormulation: "MixedHybridFormulation", formulationGeometry: {} };

function within(actual, expected, tolerance, what) {
  assert.ok(Math.abs(actual - expected) <= tolerance * Math.abs(expected), `${what}: ${actual}, expected ${expected}`);
}

function run(analysis, records, control) {
  const solution = { statics: 101, modes: 103, buckling: 105 }[analysis];
  oor.writeFile("/work/review-mixed-shells.oos", ["[executive]", `SolutionSequence;${solution}`, "[case]",
    ...control, "[model]", ...records, ""].join("\n"));
  const deck = oor.readModel("/work/review-mixed-shells.oos", { strict: true });
  let model;
  try {
    model = solver.modelFromReader(oor, deck, MIXED);
    return solver.run(model, analysis);
  } finally { model?.delete(); deck.delete(); }
}

// The hoop stress of each ply of element 1 (the first column of the ply table: along the ply's axis 1).
function plyStresses(result, count) {
  const table = result.elementTables.find((t) => t.kind === "stress" && t.elementType.endsWith("Composite"));
  const width = table.components.length, first = table.ids.indexOf(1);
  return Array.from({ length: count }, (_, k) => table.values[(first + k) * width]);
}

// A ring of `around` ShellQuad4 about the Z axis, `width` long, its grid points at radius `grid` in the cylindrical
// system 7 (their displacements in it too), its material axis along Z (system 8); `offset` the element offset,
// `bottom` the bottomOffset of the laminate, `plies` [thickness, angle] (0 along the axis, 90 around it).
function ring({ around = 48, grid, width = 1, offset = 0, bottom = null, plies, material }) {
  const records = [], node = (i, j) => 1 + (i % around) + around * j;
  for (let j = 0; j < 2; ++j)
    for (let i = 0; i < around; ++i)
      records.push(`Node;${node(i, j)};7;${real(grid)};${real((360 * i) / around)};${real(width * j)};7`);
  const tail = offset === 0 ? ";;8" : `;;8;${real(offset)}`;
  for (let i = 0; i < around; ++i)
    records.push(`ShellQuad4;${i + 1};1;${node(i, 0)};${node(i + 1, 0)};${node(i + 1, 1)};${node(i, 1)}${tail}`);
  records.push("CylindricalFrameByPoints;7;0;0.;0.;0.;0.;0.;1.;1.;0.;0.",
    "RectFrameByPoints;8;0;0.;0.;0.;1.;0.;0.;0.;0.;1.", material,
    `CompProp;1;${bottom === null ? "" : real(bottom)};;;;0.;;;` +
      plies.map(([t, angle]) => `1;${real(t)};${real(angle)};Yes`).join(";"),
    `SinglePointConstrList;1;3;${[...Array(around).keys()].map((k) => k + 1).join(";")}`);
  return { records, nodes: 2 * around };
}
const allNodes = (count) => [...Array(count).keys()].map((k) => k + 1).join(";");
const ORTHO = "OrthoMat2D;1;140000.;10000.;0.3;5000.;5000.;3000.;;-5.E-7;3.E-5";
const ISO = "IsoMat;1;70000.;;0.3;;2.E-5;0.";

// A ring of radius 100, thickness 1 and width 10 in the XZ plane, its in-plane bending modes (out of its plane it
// cannot move). Theory of the inextensional thin ring: 62.77, 177.54 and 340.43 Hz.
function ringModes({ grid, offset = 0, bottom = null }) {
  const AROUND = 24, WIDTH = 10, records = [], node = (i, j) => 1 + (i % AROUND) + AROUND * j;
  for (let j = 0; j < 2; ++j)
    for (let i = 0; i < AROUND; ++i) {
      const angle = (2 * Math.PI * i) / AROUND;
      records.push(`Node;${node(i, j)};;${real(grid * Math.cos(angle))};${real(WIDTH * j)};` +
        real(grid * Math.sin(angle)));
    }
  const tail = offset === 0 ? "" : `;;;${real(offset)}`;
  for (let i = 0; i < AROUND; ++i)
    records.push(`ShellQuad4;${i + 1};1;${node(i, 0)};${node(i, 1)};${node(i + 1, 1)};${node(i + 1, 0)}${tail}`);
  records.push("OrthoMat2D;1;70000.;70000.;0.;35000.;35000.;35000.;2.7E-9",
    `CompProp;1;${bottom === null ? "" : real(bottom)};;;;0.;;;1;1.;0.;Yes`,
    `SinglePointConstrList;1;246;${allNodes(2 * AROUND)}`, "LanczosEigenMethod;3;;;12");
  const result = run("modes", records, ["SinglePointConstrSelection;1", "EigenMethodSelection;3"]);
  const elastic = Array.from(result.eigenvalues[0].rows, (row) => Math.sqrt(Math.abs(row.eigenvalue)) / (2 * Math.PI))
    .filter((f) => f > 0.5);
  // each mode of a ring is a pair
  return [elastic[0], elastic[2], elastic[4]];
}

for (const [what, description] of [["its grid on its middle", { grid: 100 }],
  ["an offset of +2", { grid: 98, offset: 2 }], ["an offset of −2", { grid: 102, offset: -2 }],
  ["its plies on one side of its grid", { grid: 99.5, bottom: 0 }]])
  test(`a ring of mixed shells with ${what} vibrates as the ring of its middle surface`, () =>
    ringModes(description).forEach((f, k) => within(f, [62.77, 177.54, 340.43][k], 5e-4, `frequency ${k + 1}`)));

test("the plies of a ring of mixed shells under pressure take the strain w / r of fibres that keep their length",
  () => {
  // The thick [0/90] ring whose fibres keep their length: ε_θ = w / r in each ply, the axial strain uniform,
  // ∫ σ_θ dr = p R and ∫ σ_x r dr = 0 (plane stress through the thickness).
  const E1 = 140000, E2 = 10000, NU = 0.3, THICKNESS = 0.2;
  const nu21 = (NU * E2) / E1, den = 1 - NU * nu21, q11 = E1 / den, q22 = E2 / den, q12 = (NU * E2) / den;
  const thickRing = (radius) => {
    let z = -THICKNESS / 2;
    const k = [[0, 0], [0, 0]];
    for (const angle of [0, 90]) {
      const ra = radius + z, rb = radius + z + THICKNESS / 2;
      z += THICKNESS / 2;
      const [qxx, qtt] = angle === 0 ? [q11, q22] : [q22, q11];
      k[0][0] += qtt * Math.log(rb / ra); k[0][1] += q12 * (THICKNESS / 2);
      k[1][0] += q12 * (THICKNESS / 2); k[1][1] += (qxx * (rb * rb - ra * ra)) / 2;
    }
    const det = k[0][0] * k[1][1] - k[0][1] * k[1][0];
    return (radius * k[1][1]) / det;
  };
  const pressed = (radius, plies, material) => {
    const { records, nodes } = ring({ grid: radius, plies, material });
    records.push(`SinglePointConstrList;1;2456;${allNodes(nodes)}`,
      `ShellPressureLoad;2;1.;${[...Array(nodes / 2).keys()].map((k) => k + 1).join(";")}`);
    const result = run("statics", records, ["SinglePointConstrSelection;1", "StaticLoadSelection;2",
      "DisplacementOutput;All", "StressOutput;All"]);
    const table = result.nodalTables.find((t) => t.kind === "displacements");
    return { radial: table.values[6 * table.ids.indexOf(1)], plies: plyStresses(result, plies.length) };
  };
  for (const radius of [10, 20]) {
    const { radial } = pressed(radius, [[0.1, 0], [0.1, 90]], ORTHO);
    const error = (radial / thickRing(radius) - 1) * (radius / THICKNESS);
    assert.ok(Math.abs(error) < 0.01, `[0/90] ring of R/t = ${radius / THICKNESS}: ${error} t/R from the thick ring`);
  }
  // two plies of one material around the axis, their hoop stress E' (w / r + ν ε_x) at their middle r = R ∓ t/4, the
  // axial strain ε_x = −ν w ln((R + t/2) / (R − t/2)) / t of the free ring: the inner ply the more loaded
  const [inner, outer] = pressed(10, [[0.1, 90], [0.1, 90]], ISO).plies;
  const axial = 0.09 * Math.log((10 + THICKNESS / 2) / (10 - THICKNESS / 2)) / THICKNESS;
  within(inner / outer, (1 / (10 - THICKNESS / 4) - axial) / (1 / (10 + THICKNESS / 4) - axial), 2e-4,
    "inner over outer ply stress");
});

// the middle surface at radius 10.5: grid there, at 10 with an offset 0.5, at 10.4 with the plies above it
const HEATED = [{ grid: 10.5 }, { grid: 10, offset: 0.5 }, { grid: 10.4, bottom: 0 }];
function heated(description, plies, material) {
  const { records, nodes } = ring({ ...description, around: 24, plies, material });
  records.push(`SinglePointConstrList;1;2;${allNodes(nodes)}`, "DefaultTemperatureLoad;5;100.");
  const result = run("statics", records, ["SinglePointConstrSelection;1", "TemperatureSelection;5;TemperatureLoadPart",
    "DisplacementOutput;All", "StressOutput;All"]);
  const table = result.nodalTables.find((t) => t.kind === "displacements");
  return { radial: table.values[6 * table.ids.indexOf(1)], plies: plyStresses(result, plies.length) };
}

test("a free heated [0/90] ring of mixed shells is the same with its grid on its middle, offset or under a " +
  "bottomOffset", () => {
  const [first, ...others] = HEATED.map((d) => heated(d, [[0.1, 0], [0.1, 90]], ORTHO));
  const largest = Math.max(...first.plies.map(Math.abs));
  for (const other of others) {
    within(other.radial, first.radial, 1e-3, "radial displacement");
    other.plies.forEach((s, k) => assert.ok(Math.abs(s - first.plies[k]) < 0.01 * largest, `ply ${k + 1}: ${s}`));
  }
});

// One material: the ring of the middle expands by α ΔT R without a generalised force (the homothety of the middle
// surface), its plies keep the stresses of fibres that keep their length, of order E α ΔT t / R.
test("a free heated isotropic ring of mixed shells expands by α ΔT R whatever its description", () => {
  for (const description of HEATED) {
    const { radial, plies } = heated(description, [[0.1, 90], [0.1, 90]], ISO);
    within(radial, 2e-5 * 100 * 10.5, 1e-3, "radial displacement");
    plies.forEach((s, k) => assert.ok(Math.abs(s) < 1, `ply ${k + 1}: ${s} MPa`));
  }
});

// The geometric stiffness of a laminate off its reference surface (docs/mixed-hybrid-formulation-spec.md, section 9):
// a simply supported plate of [45/-45/0/90]s, 2 thick, compressed along x by forces brought to the middle of its
// plies by couples, described with its reference surface at its middle, at its lower face (bottomOffset 0) or a
// thickness below it (bottomOffset 2). The structure and its preload are the same: so is its buckling factor. About
// the surface of the grid points, the moment of the membrane force over the second variation of the bending measure
// and of the kinks made the factors 0.35 % and 80 % low.
//
// The remainder of the coupling (section 3.8): the same for a thick plate 200 × 100 of [0/90/0], 12 thick, a
// thickness below its plies (bottomOffset 12, its middle 18 from the grid points). The moment space did not hold the
// moment of every membrane strain of the grid surface, and those strains kept the stiffness A − B D⁻¹ Bᵀ, 1/28 of A
// at this distance: the plate buckled in the plane of the grid surface along its free sides, at 36 % of the factor of
// the plate (F1 of the report of 19 December 2026; −64 % on 4 × 2 elements).
//
// The plane of the plate is held at two corners (x and y at the first, y at the second), or with `heldSides` also
// along its loaded sides (y).
function offsetPlateBuckling(bottom, { nx = 4, ny = 4, a = 40, b = 40, plies = [45, -45, 0, 90, 90, 0, -45, 45]
  .map((angle) => [0.25, angle]), material = "OrthoMat2D;1;140000.;10000.;0.3;5000.;5000.;3000.;1.6E-9",
heldSides = false } = {}) {
  const thickness = plies.reduce((sum, [t]) => sum + t, 0);
  const middle = bottom === null ? 0 : bottom + thickness / 2;
  const node = (i, j) => 1 + i + j * (nx + 1), records = [];
  for (let j = 0; j <= ny; ++j)
    for (let i = 0; i <= nx; ++i) records.push(`Node;${node(i, j)};;${real((a * i) / nx)};${real((b * j) / ny)};0.`);
  for (let j = 0; j < ny; ++j)
    for (let i = 0; i < nx; ++i)
      records.push(`ShellQuad4;${1 + i + j * nx};1;${[node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)]
        .join(";")};0.`);
  const across = [], along = [], all = [], sides = [];
  for (let j = 0; j <= ny; ++j)
    for (let i = 0; i <= nx; ++i) {
      if (i === 0 || i === nx) across.push(node(i, j));
      if ((i === 0 || i === nx) && j > 0) sides.push(node(i, j));
      if (j === 0 || j === ny) along.push(node(i, j));
      all.push(node(i, j));
    }
  records.push(material,
    `CompProp;1;${bottom === null ? "" : real(bottom)};;;;0.;;;` +
      plies.map(([t, angle]) => `1;${real(t)};${real(angle)};Yes`).join(";"),
    `SinglePointConstrList;1;34;${across.join(";")}`, `SinglePointConstrList;1;35;${along.join(";")}`,
    `SinglePointConstrList;1;6;${all.join(";")}`, `SinglePointConstr;1;${node(0, 0)};12;0.`,
    `SinglePointConstr;1;${node(nx, 0)};2;0.`, "LanczosEigenMethod;3;;;1");
  if (heldSides) records.push(`SinglePointConstrList;1;2;${sides.join(";")}`);
  // 1 N/mm along x at the middle of the plies: the couple (0, 0, e) × F at the grid points
  for (let j = 0; j <= ny; ++j) {
    const share = (b / ny) * (j === 0 || j === ny ? 0.5 : 1);
    for (const [i, sign] of [[0, 1], [nx, -1]]) {
      records.push(`PointForceLoad;2;${node(i, j)};;${real(share)};${real(sign)};0.;0.`);
      if (middle !== 0) records.push(`PointMomentLoad;2;${node(i, j)};;${real(share * middle)};0.;${real(sign)};0.`);
    }
  }
  return run("buckling", records, ["SinglePointConstrSelection;1", "SubcaseStart;1", "StaticLoadSelection;2",
    "SubcaseStart;2", "StaticSubcaseSelection;1", "EigenMethodSelection;3"]);
}

const firstFactor = (result) => result.eigenvalues.at(-1).rows[0].eigenvalue;
const offsetPlate = (bottom, options) => firstFactor(offsetPlateBuckling(bottom, options));
const offSurfaceWarnings = (result) =>
  result.diagnostics.filter((d) => d.code === "buckling-material-off-grid-surface");
const THICK = { nx: 4, ny: 2, a: 200, b: 100, plies: [[4, 0], [4, 90], [4, 0]] };

for (const [what, bottom] of [["at its lower face", 0], ["a thickness below its plies", 2]])
  test(`a plate of mixed shells whose reference surface is ${what} buckles as the same plate about its middle`,
    () => within(offsetPlate(bottom), offsetPlate(null), 1e-4, `reference surface ${what}`));

test("a thick plate of mixed shells whose reference surface is a thickness below its plies buckles as the same plate " +
  "about its middle", () => {
  within(offsetPlate(12, THICK), offsetPlate(null, THICK), 1e-4, "reference surface 12 below the plies");
});

// The gradient of the middle surface as the element measures it (section 9): its strain the strain e + z κ̃ that the
// energy holds, its rotation the one compatible with it. Formed point by point from u + z β, this term met strains
// and rotations that cost the element nothing, and the grid surface buckled in its plane. An isotropic plate
// 200 × 100, 12 thick, with the middle of its material 1.5 thicknesses from its grid points (bottomOffset 12): 43 %
// low on 4 × 2 elements before the kinks of its middle surface entered that term (43 to 45 % on 8 × 4 and 16 × 8).
test("an isotropic thick plate of mixed shells whose material is 1.5 thicknesses from its grid points buckles as the " +
  "same plate about its middle", () => {
  const isotropic = { ...THICK, plies: [[12, 0]],
    material: "OrthoMat2D;1;140000.;140000.;0.3;53846.;53846.;53846.;1.6E-9" };
  within(offsetPlate(12, isotropic), offsetPlate(null, isotropic), 1e-4, "material 18 from the grid points");
});

// The [0/90/0] plate with the middle of its plies 2.5 thicknesses from its grid points (bottomOffset 24): 37 % low on
// 4 × 2 elements with the kinks lifted into the point by point gradient, its factors gathered at a value that
// refinement did not change.
test("a thick plate of mixed shells whose plies are 2.5 thicknesses from its grid points buckles as the same plate " +
  "about its middle", () => {
  within(offsetPlate(24, THICK), offsetPlate(null, THICK), 1e-4, "middle of the plies 30 from the grid points");
});

// A section soft across the load, one ply at 0° 12 thick, its middle 3 thicknesses from its grid points (bottomOffset
// 30), its plane held along its loaded sides: 56 % low on 4 × 2 elements with the kinks lifted into the point by point
// gradient (61 to 62 % on 8 × 4 and 16 × 8 with its plane held along its middle line).
test("a plate of one ply at 0° whose material is 3 thicknesses from its grid points buckles as the same plate about " +
  "its middle", () => {
  const ply = { ...THICK, plies: [[12, 0]], heldSides: true };
  within(offsetPlate(30, ply), offsetPlate(null, ply), 1e-4, "material 36 from the grid points");
});

// A support of a grid point holds the material of an offset shell in its plane through the change of the director at
// the point (section 9): a plane held at points buckles at factors that fall as the mesh is refined (the ply at 0°
// with its middle 1.5 thicknesses from its grid points, held at two corners: 7.9 % low on 4 × 2 elements, 11 %, 19 %
// and 26 % on 8 × 4, 16 × 8 and 32 × 16). A buckling analysis of mixed shells whose material is off the surface of
// their grid points is warned (buckling-material-off-grid-surface), once, with their count and the first of them; not
// that of a laminate centred on it.
test("a buckling analysis warns of mixed shells whose material is off the surface of their grid points", () => {
  const [warning, ...more] = offSurfaceWarnings(offsetPlateBuckling(0));
  assert.ok(warning && more.length === 0, "one warning");
  assert.equal(warning.severity, "warning");
  assert.match(warning.message, /found 16 off it \(ShellQuad4 1: middle 1\.? from that surface for a thickness 2\.?\)/);
  assert.match(warning.message, /a plane held at points buckles at factors that fall as the mesh is refined/);
  assert.equal(offSurfaceWarnings(offsetPlateBuckling(null)).length, 0, "a laminate centred on its grid points");
});

// A clamped plate 2 × 1 of [30/-45/10], 0.45 thick, compressed along x (bug 10 and F5 of the report of 19 December
// 2026). Measured with the normal of the deformed surface, the bending and the kinks turned the moments of the
// preload of this laminate, which couples membrane and bending, against the slope of the deflection, which the shear
// of a thick shell turns without turning its fibres: on cells smaller than the thickness the factors fell as the mesh
// was refined, to negative ones (the third 11 % below that of 4 × 2 cells on 8 × 4, the second and third 2.09 and
// 2.86 on 16 × 8, 1.22 and −1.58 on 24 × 12, where ClassicFormulation converges to 4.44 and 5.04). Measured with the
// director (ShellNonlinear.hpp) the first three factors on 8 × 4 cells (0.25 for a thickness of 0.45) are those of
// 4 × 2 cells to 2e-3.
function coupledPlateFactors(nx, ny) {
  const node = (i, j) => 1 + i + j * (nx + 1), records = [];
  for (let j = 0; j <= ny; ++j)
    for (let i = 0; i <= nx; ++i) records.push(`Node;${node(i, j)};;${real((2 * i) / nx)};${real(j / ny)};0.`);
  for (let j = 0; j < ny; ++j)
    for (let i = 0; i < nx; ++i)
      records.push(`ShellQuad4;${1 + i + j * nx};1;${[node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)]
        .join(";")};0.`);
  const plies = [[0.1, 30], [0.2, -45], [0.15, 10]].map(([t, a]) => `1;${real(t)};${real(a)};Yes`);
  records.push("OrthoMat2D;1;140000.;10000.;0.3;5000.;5000.;3000.;1.6E-9", `CompProp;1;;;;;0.;;;${plies.join(";")}`,
    `SinglePointConstrList;1;123456;${[...Array(ny + 1).keys()].map((j) => node(0, j)).join(";")}`,
    "LanczosEigenMethod;3;;;3");
  for (let j = 0; j <= ny; ++j)
    records.push(`PointForceLoad;2;${node(nx, j)};;${real(((j === 0 || j === ny ? 0.5 : 1) * 200) / ny)};-1.;0.;0.`);
  const result = run("buckling", records, ["SinglePointConstrSelection;1", "SubcaseStart;1", "StaticLoadSelection;2",
    "SubcaseStart;2", "StaticSubcaseSelection;1", "EigenMethodSelection;3"]);
  return Array.from(result.eigenvalues.at(-1).rows, (row) => row.eigenvalue);
}

test("the buckling factors of a clamped plate of a coupled laminate hold on cells smaller than its thickness", () => {
  const coarse = coupledPlateFactors(4, 2), fine = coupledPlateFactors(8, 4);
  for (let m = 0; m < 3; ++m)
    assert.ok(Math.abs(fine[m] / coarse[m] - 1) < 2e-3, `factor ${m + 1}: ${fine[m]} on 8 × 4, ${coarse[m]} on 4 × 2`);
});

// A shape that bends a straight line of the mesh (bug 9 of the report of 19 December 2026). A clamped plate 2 × 1 of
// [30/-45/10], loaded at its free end; the design moves one grid point of its free edge y = 0 across the edge. The
// control point of an edge sat over the middle of the chord on a straight edge and at a ratio of the two end slopes
// as soon as the edge bent by any amount: the edges took another parametrisation at once, and the gradient along the
// shape was 55 times the derivative on 4 × 2 elements, 485 times on 8 × 4. The ratio now fades below a turn of the
// edge of 0.02 rad (SurfaceReconstruction::endSlopeBulge): the gradient is that of the central differences.
function bentEdgePlate(n) {
  const [nx, ny] = [2 * n, n], node = (i, j) => 1 + i + j * (nx + 1), records = [];
  for (let j = 0; j <= ny; ++j)
    for (let i = 0; i <= nx; ++i) records.push(`Node;${node(i, j)};;${real((2 * i) / nx)};${real(j / ny)};0.`);
  for (let j = 0; j < ny; ++j)
    for (let i = 0; i < nx; ++i)
      records.push(`ShellQuad4;${1 + i + j * nx};1;${[node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)]
        .join(";")};0.`);
  const plies = [[0.1, 30], [0.2, -45], [0.15, 10]].map(([t, a]) => `1;${real(t)};${real(a)};Yes`);
  records.push("OrthoMat2D;1;140000.;10000.;0.3;5000.;5000.;3000.;1.6E-9", `CompProp;1;;;;;0.;;;${plies.join(";")}`,
    `SinglePointConstrList;1;123456;${[...Array(ny + 1).keys()].map((j) => node(0, j)).join(";")}`,
    "DesignVar;11;S;0.;-1.;1.", `DesignNodeMove;11;${node(nx / 2, 0)};0;1.;0.;1.;0.`);
  for (let j = 0; j <= ny; ++j) records.push(`PointForceLoad;2;${node(nx, j)};;1.;3.;1.;2.`);
  return { tip: node(nx, ny / 2), text: ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1",
    "SinglePointConstrSelection;1", "StaticLoadSelection;2", "[model]", ...records, ""].join("\n") };
}

for (const n of [2, 4])
  test(`the gradient along a shape that bends a straight edge of mixed shells is the derivative, ${2 * n} x ${n}`,
    () => {
      const plate = bentEdgePlate(n);
      oor.writeFile("/work/review-mixed-shape.oos", plate.text);
      const deck = oor.readModel("/work/review-mixed-shape.oos", { strict: true });
      try {
        const problem = solver.optimizationFromReader(oor, deck,
          { responses: [{ id: 10, type: "Displacement", attributeA: 3, targets: [plate.tip] }] }, {}, MIXED);
        try {
          const valueAt = (x) => {
            const point = problem.evaluate([x]);
            try { return point.values().responses[0].values[0]; } finally { point.delete(); }
          };
          const point = problem.evaluate([0]);
          let gradient;
          try { gradient = point.gradients().responses[0].values[0]; } finally { point.delete(); }
          const h = 1e-4;
          within(gradient, (valueAt(h) - valueAt(-h)) / (2 * h), 5e-4, "gradient along the shape");
        } finally { problem.delete(); }
      } finally { deck.delete(); }
    });

// Two plates 100 × 80 of [0/90] glued face to face by the point tie, free, meshed alike (M7 of the report of
// 19 December 2026).
// The relations of the edges and of the inside of the glued cells are sums over the points of a rule, and where the
// cells face each other most of their terms are zero, computed as rounding errors. Kept, they coupled every dependent
// DOF to hundreds of others, and their elimination filled the matrices: the memory of the normal modes was 5.0 times
// that of the two plates apart on 3 × 2 cells, 8.7 times on 8 × 6, and the modes of 20 × 16 cells took 27 times the
// time of the plate in one shell. GlueConstraints drops them (ROUND_OFF_SHARE, docs/mixed-hybrid-formulation-spec.md
// section 5.10): 2.1 times on 3 × 2 cells, 2.2 times on 8 × 6.
function stackedPlatesMemory(nx, ny, isGlued) {
  const node = (i, j, first) => first + 1 + i + j * (nx + 1), records = [], lower = [], upper = [];
  for (let j = 0; j <= ny; ++j)
    for (let i = 0; i <= nx; ++i)
      records.push(`Node;${node(i, j, 0)};;${real((100 * i) / nx)};${real((80 * j) / ny)};0.`,
        `Node;${node(i, j, 1000)};;${real((100 * i) / nx)};${real((80 * j) / ny)};1.`);
  for (let j = 0; j < ny; ++j)
    for (let i = 0; i < nx; ++i) {
      const cell = 1 + i + j * nx;
      for (const [first, property, list] of [[0, 1, lower], [1000, 2, upper]]) {
        records.push(`ShellQuad4;${first + cell};${property};` +
          [node(i, j, first), node(i + 1, j, first), node(i + 1, j + 1, first), node(i, j + 1, first)].join(";"));
        list.push(first + cell);
      }
    }
  records.push("OrthoMat2D;1;140000.;10000.;0.3;5000.;5000.;3000.;1.6E-9",
    "CompProp;1;;;;;0.;;;1;0.5;0.;Yes;1;0.5;90.;Yes", "CompProp;2;;;;;0.;;;1;0.5;90.;Yes;1;0.5;0.;Yes",
    `ContactElemSurface;11;${lower.join(";")}`, `ContactElemSurface;12;${upper.join(";")}`,
    "ContactBody;1;ThreeDimensional;Deformable;11", "ContactBody;2;ThreeDimensional;Deformable;12",
    "ContactTable;5;;;1;;;Secondary;2;1.05;;;;1;Primary;1", "LanczosEigenMethod;3;;;3",
    "Parameter;GlueMethod;PointTie");
  const result = run("modes", records, [...(isGlued ? ["ContactSelection;5"] : []), "EigenMethodSelection;3"]);
  if (isGlued)
    assert.ok(result.diagnostics.some((d) => d.code === "glued-pair"), "the pair is glued");
  return result.report.peakBudgetBytes;
}

test("two plates of mixed shells glued face to face take the memory of the plates apart within three times", () => {
  const glued = stackedPlatesMemory(3, 2, true), apart = stackedPlatesMemory(3, 2, false);
  assert.ok(glued <= 3 * apart, `${glued} bytes glued, ${apart} apart`);
});
