// Buckling under the whole preload, not its axial force alone. Closed forms (S. P. Timoshenko and J. M. Gere, "Theory of
// Elastic Stability", 2nd edition, McGraw-Hill, 1961, chapters 5 and 6), EI the weak bending stiffness, GJ the torsional
// one, both formulations:
// - lateral buckling of a cantilever strip under a tip force (4.0126·√(EI·GJ)/L²) and of a strip on forks under a
//   uniform moment (π·√(EI·GJ)/L), in bars;
// - the same uniform moment in shells and solids with one element through the depth, whose bending preload lies within
//   the element;
// - a column loaded off its axis, its bars offset from their grid points;
// - the right-angle frame, where the moments cross the corner (J. H. Argyris et al., Computer Methods in Applied
//   Mechanics and Engineering 20, 1979, pp. 105-124): a tip force, and end moments of either sign.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { solver } from "../helpers/runtime.mjs";
import { real, withModel } from "../helpers/static-models.mjs";

const FORMULATIONS = ["ClassicFormulation", "MixedHybridFormulation"];

// The load factors of a buckling deck: subcase 1 the preload (load set 2), subcase 2 the method 6.
function factorsOf(bulk, formulation, modes = 2) {
  const text = ["[executive]", "SolutionSequence;105", "[case]", "SinglePointConstrSelection;1", "SubcaseStart;1",
    "StaticLoadSelection;2", "SubcaseStart;2", "EigenMethodSelection;6", "StaticSubcaseSelection;1", "[model]", ...bulk,
    `LanczosEigenMethod;6;;;${modes}`, `Parameter;ElementFormulation;${formulation}`, "Parameter;GeometryDeclarations;Given", ""].join("\n");
  return withModel(text, (model) => {
    const rows = solver.run(model, "buckling").eigenvalues.at(-1).rows;
    return rows.map((row) => row.eigenvalue).sort((a, b) => Math.abs(a) - Math.abs(b));
  });
}
function within(actual, expected, tolerance, what) {
  assert.ok(Math.abs(actual - expected) <= tolerance * Math.abs(expected), `${what}: ${actual}, expected ${expected}`);
}

// A steel strip (units: N, m) along X, 10 × 100 mm, its depth along Z.
const STRIP = { E: 2.1e11, nu: 0.3, length: 2, width: 0.01, depth: 0.1 };
STRIP.G = STRIP.E / (2 * (1 + STRIP.nu));
STRIP.area = STRIP.width * STRIP.depth;
STRIP.strong = (STRIP.width * STRIP.depth ** 3) / 12;
STRIP.weak = (STRIP.depth * STRIP.width ** 3) / 12;
STRIP.torsion = (STRIP.depth * STRIP.width ** 3 / 3) * (1 - (0.63 * STRIP.width) / STRIP.depth);
STRIP.root = Math.sqrt(STRIP.E * STRIP.weak * STRIP.G * STRIP.torsion);
const MATERIAL = `IsoMat;1;${real(STRIP.E)};;${STRIP.nu}`;

// The strip in `count` bars, with the offset of their axis from the grid points along Z.
function stripOfBars(card, count, offset = 0) {
  const { length, area, strong, weak, torsion } = STRIP;
  const records = [MATERIAL, card === "Bar2"
    ? `BarProp;1;1;${area};${strong};${weak};${torsion}` : `BeamProp;1;1;${area};${strong};${weak};;${torsion}`];
  for (let i = 0; i <= count; ++i) records.push(`Node;${i + 1};;${real((length * i) / count)};0.;${real(-offset)}`);
  for (let i = 0; i < count; ++i)
    records.push(`${card};${i + 1};1;${i + 1};${i + 2};0.;;0.;1.` +
      (offset === 0 ? "" : `;;;;0.;0.;${offset};0.;0.;${offset}`));
  return records;
}

for (const formulation of FORMULATIONS)
  for (const card of ["Bar2", "Beam2"]) {
    test(`${formulation}: lateral buckling of a strip in ${card}`, () => {
      const count = 20, end = count + 1;
      const strip = stripOfBars(card, count);
      const tip = factorsOf([...strip, "SinglePointConstrList;1;123456;1", `PointForceLoad;2;${end};;1.;0.;0.;-1.`],
        formulation);
      within(Math.abs(tip[0]), (4.0126 * STRIP.root) / STRIP.length ** 2, 3e-3, "tip force");
      within(tip[1], -tip[0], 1e-6, "the tip force of the other sign");
      const moment = factorsOf([...strip, "SinglePointConstrList;1;1234;1", `SinglePointConstrList;1;234;${end}`,
        "PointMomentLoad;2;1;;1.;0.;1.;0.", `PointMomentLoad;2;${end};;1.;0.;-1.;0.`], formulation);
      within(Math.abs(moment[0]), (Math.PI * STRIP.root) / STRIP.length, 2e-3, "uniform moment");
    });

    // Equal eccentricities e of both end forces in the strong plane, on forks: (P_y − P)·(P_φ − P) = P²·e²/r², with
    // P_y = π²·EI/L², P_φ = GJ/r² and r² the polar radius of gyration (Timoshenko and Gere, section 5.6).
    test(`${formulation}: a column of ${card} offset from its grid points`, () => {
      const count = 20, end = count + 1, e = 0.04;
      const polar = (STRIP.strong + STRIP.weak) / STRIP.area;
      const euler = (Math.PI ** 2 * STRIP.E * STRIP.weak) / STRIP.length ** 2;
      const twist = (STRIP.G * STRIP.torsion) / polar;
      const a = 1 - e ** 2 / polar, b = euler + twist;
      const expected = (b - Math.sqrt(b ** 2 - 4 * a * euler * twist)) / (2 * a);
      const factors = factorsOf([...stripOfBars(card, count, e), "SinglePointConstrList;1;1234;1",
        `SinglePointConstrList;1;234;${end}`, "Parameter;MaxDiagonalRatio;1.e12",
        "PointForceLoad;2;1;;1.;1.;0.;0.", `PointForceLoad;2;${end};;1.;-1.;0.;0.`], formulation);
      within(factors.find((f) => f > 0), expected, 2e-3, "load factor");
    });
  }

// The strip in shells in its plane or in solids, one element through the depth, under a uniform moment given by the
// forces of a linear stress at each end. The exact value is that of the bar, whose section keeps its shape. The classic
// solids have their mid-side nodes: the 8-node hexahedron alone in the section is too stiff in torsion.
function stripOfSurfaces(kind, count, isQuadratic) {
  const { length, width, depth } = STRIP;
  const records = [MATERIAL];
  const lines = kind === "ShellQuad4" ? [[0, 0], [0, 1]] : [[0, 0], [1, 0], [1, 1], [0, 1]];
  const node = (i, k) => 1 + i * lines.length + k;
  // The mid-side nodes: those of the sides of each section, then those of the lines along the strip.
  const side = (i, k) => 10001 + i * lines.length + k, along = (i, k) => 20001 + i * lines.length + k;
  const place = (id, x, y, z) => records.push(
    `Node;${id};;${real((length * x) / count)};${real(width * y)};${real(depth * z)}`);
  if (isQuadratic)
    for (let i = 0; i <= count; ++i)
      lines.forEach(([y, z], k) => {
        const [y2, z2] = lines[(k + 1) % 4];
        place(side(i, k), i, (y + y2) / 2, (z + z2) / 2);
        if (i < count) place(along(i, k), i + 0.5, y, z);
      });
  for (let i = 0; i <= count; ++i)
    lines.forEach(([y, z], k) => records.push(
      `Node;${node(i, k)};;${real((length * i) / count)};${real(kind === "ShellQuad4" ? 0 : width * y)};` +
      `${real(depth * z)}`));
  for (let i = 0; i < count; ++i)
    records.push(kind === "ShellQuad4"
      ? `ShellQuad4;${i + 1};1;${node(i, 0)};${node(i + 1, 0)};${node(i + 1, 1)};${node(i, 1)}`
      : `SolidHexa;${i + 1};1;${lines.map((_, k) => node(i, k)).join(";")};` +
        `${lines.map((_, k) => node(i + 1, k)).join(";")}` +
        (isQuadratic ? `;${[side, along, (s, k) => side(s + 1, k)].flatMap((of) => [0, 1, 2, 3].map((k) => of(i, k)))
          .join(";")}` : ""));
  records.push(kind === "ShellQuad4" ? `ShellProp;1;1;${width};1;;1` : "SolidProp;1;1");
  // Fork: the end sections hold Y, and their lower line Z; the first one holds X at one point,
  // free to turn about Z.
  const ends = [0, count];
  for (const i of ends) {
    records.push(`SinglePointConstrList;1;2;${lines.map((_, k) => node(i, k)).join(";")}`);
    lines.forEach(([, z], k) => { if (z === 0) records.push(`SinglePointConstrList;1;3;${node(i, k)}`); });
  }
  records.push(`SinglePointConstrList;1;1;${node(0, 0)}`);
  const share = 1 / depth / (lines.length / 2);
  ends.forEach((i, side) => lines.forEach(([, z], k) => records.push(
    `PointForceLoad;2;${node(i, k)};;${share};${real((side === 0 ? 1 : -1) * (z === 0 ? 1 : -1))};0.;0.`)));
  return records;
}
for (const formulation of FORMULATIONS)
  for (const kind of ["ShellQuad4", "SolidHexa"])
    test(`${formulation}: lateral buckling of a strip of one ${kind} through the depth`, () => {
      const isClassic = formulation === "ClassicFormulation", isSolid = kind === "SolidHexa";
      const count = isClassic ? (isSolid ? 12 : 40) : 4;
      const factors = factorsOf(stripOfSurfaces(kind, count, isClassic && isSolid), formulation);
      within(Math.abs(factors[0]), (Math.PI * STRIP.root) / STRIP.length, 0.07, "uniform moment");
    });

// The right-angle frame: two legs of 240 mm, a strip of 30 × 0.6 mm whose depth lies in the plane of the frame.
const FRAME = { E: 71240, nu: 0.31, leg: 240, depth: 30, thickness: 0.6 };
function frameOfBars(count, halfAngle) {
  const { E, nu, leg, depth, thickness } = FRAME;
  const records = [`IsoMat;1;${real(E)};;${nu}`, `BarProp;1;1;${depth * thickness};${(thickness * depth ** 3) / 12};` +
    `${(depth * thickness ** 3) / 12};${(depth * thickness ** 3) / 3}`];
  const first = [-Math.sin(halfAngle), -Math.cos(halfAngle)], second = [Math.sin(halfAngle), -Math.cos(halfAngle)];
  for (let i = 0; i <= 2 * count; ++i) {
    const direction = i < count ? first : second;
    const s = (leg * Math.abs(count - i)) / count;
    records.push(`Node;${i + 1};;${real(s * direction[0])};${real(s * direction[1])};0.`);
  }
  for (let i = 0; i < 2 * count; ++i) {
    const [x, y] = i < count ? first : second;
    records.push(`Bar2;${i + 1};1;${i + 1};${i + 2};${real(-y)};;${real(x)};0.`);
  }
  return records;
}
for (const formulation of FORMULATIONS) {
  test(`${formulation}: the right-angle frame under a tip force`, () => {
    const count = 10, end = 2 * count + 1;
    // Across the second leg, along the first one, away from the clamped end.
    const s = Math.SQRT1_2;
    const factors = factorsOf([...frameOfBars(count, Math.PI / 4), "SinglePointConstrList;1;123456;1",
      `PointForceLoad;2;${end};;1.;${s};${s};0.`], formulation);
    within(factors.find((f) => f > 0), 1.088, 2e-3, "tip force");
  });
  // Under equal end moments each leg is the strip under a uniform moment: ±π·√(EI·GJ)/L whatever the angle. The two
  // signs have the same modulus, and the preload couples them through an indefinite differential stiffness.
  for (const angle of [60, 90, 150])
    test(`${formulation}: a frame of ${angle} degrees under end moments`, () => {
      const { E, nu, leg, depth, thickness } = FRAME;
      const count = 14, end = 2 * count + 1;
      const bending = (E * depth * thickness ** 3) / 12;
      const torsion = ((E / (2 * (1 + nu))) * depth * thickness ** 3) / 3;
      const factors = factorsOf([...frameOfBars(count, (angle * Math.PI) / 360), "SinglePointConstrList;1;12345;1",
        `SinglePointConstrList;1;2345;${end}`, "PointMomentLoad;2;1;;1.;0.;0.;1.",
        `PointMomentLoad;2;${end};;1.;0.;0.;-1.`], formulation);
      const expected = (Math.PI * Math.sqrt(bending * torsion)) / leg;
      within(Math.abs(factors[0]), expected, 5e-3, "end moments");
      within(factors[1], -factors[0], 1e-6, "end moments of the other sign");
    });
}
