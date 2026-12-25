// Shells on curved surfaces, checked against an independent description of the same structure.
//
// Differential stiffness: a strip bent into an arc of radius R, clamped at one end and loaded at the other, bends
// before it buckles. Its axial force varies along it, by M / R per unit length of arc. Where the normals are shared,
// ShellQuad4 and ShellTria3 take their membrane strains at their two faces, which the directors curve while the
// element stays flat (document section 5): the resultant N of those strains differs from the axial force by M / R,
// and the differential stiffness takes the force that the reference surface carries instead (section 12). The
// buckling factor is then that of the same strip of ShellQuad8, curved elements of another formulation, and that of
// the facets with their own normals, whose strains are those of the flat element. With N, the factor of an arc of
// 1.5 rad was 6.7 times too high, and its prestressed modes did not fall.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";
import { real } from "../helpers/static-models.mjs";

function within(actual, expected, tolerance, what) {
  assert.ok(Math.abs(actual - expected) <= tolerance * Math.abs(expected), `${what}: ${actual}, expected ${expected}`);
}

function run(analysis, records, control, options = {}) {
  const solution = { statics: 101, modes: 103, buckling: 105 }[analysis];
  oor.writeFile("/work/review-shells.oos", ["[executive]", `SolutionSequence;${solution}`, "[case]", ...control,
    "[model]", ...records, ""].join("\n"));
  const deck = oor.readModel("/work/review-shells.oos", { strict: true });
  let model;
  try {
    model = solver.modelFromReader(oor, deck, options);
    return solver.run(model, analysis);
  } finally { model?.delete(); deck.delete(); }
}

// A strip of width 1 bent into an arc of radius 1.2 and of 1.5 rad in the XZ plane (units: N, mm, MPa), clamped at
// its first end, a force −X at the other (load set 2); out of its plane it cannot move. `cells` along the arc.
const ARC = { radius: 1.2, span: 1.5, width: 1, thickness: 0.045, young: 70000, density: 2.7e-9 };
function arc(card, { cells = 16, force = 1, ownNormals = false } = {}) {
  const { radius, span, width } = ARC;
  const isQuadratic = card === "ShellQuad8", step = isQuadratic ? 2 : 1;
  const ids = new Map(), records = [];
  const node = (i, j) => {
    const key = `${i},${j}`;
    if (!ids.has(key)) {
      const angle = (span * i) / (cells * step);
      ids.set(key, ids.size + 1);
      records.push(`Node;${ids.size};;${[radius * Math.sin(angle), (width * j) / step,
        radius * Math.cos(angle) - radius].map(real).join(";")}`);
      records.push(`SinglePointConstrList;1;${i === 0 ? 123456 : 246};${ids.size}`);
    }
    return ids.get(key);
  };
  let element = 0;
  for (let i = 0; i < cells; ++i) {
    const [a, b, c, d] = [[0, 0], [1, 0], [1, 1], [0, 1]].map(([x, y]) => [(i + x) * step, y * step]);
    if (card === "ShellTria3") {
      records.push(`ShellTria3;${++element};1;${[a, b, c].map((p) => node(...p)).join(";")}`);
      records.push(`ShellTria3;${++element};1;${[a, c, d].map((p) => node(...p)).join(";")}`);
    } else if (isQuadratic) {
      const corners = [a, b, c, d];
      const sides = corners.map((p, k) => [(p[0] + corners[(k + 1) % 4][0]) / 2, (p[1] + corners[(k + 1) % 4][1]) / 2]);
      records.push(`ShellQuad8;${++element};1;${[...corners, ...sides].map((p) => node(...p)).join(";")}`);
    } else
      records.push(`${card};${++element};1;${[a, b, c, d].map((p) => node(...p)).join(";")}`);
  }
  const tip = [...ids.entries()].filter(([key]) => Number(key.split(",")[0]) === cells * step).map(([, id]) => id);
  const share = tip.length === 3 ? [1 / 6, 4 / 6, 1 / 6] : [0.5, 0.5];
  tip.forEach((id, k) => records.push(`PointForceLoad;2;${id};;${real(force * share[k])};-1.;0.;0.`));
  records.push(`ShellProp;1;1;${real(ARC.thickness)};1;;1`, `IsoMat;1;${real(ARC.young)};;0.;${real(ARC.density)}`,
    "LanczosEigenMethod;6;;;1");
  if (ownNormals) records.push("Parameter;ShellNormalAngle;0.");
  return records;
}
const BUCKLING = ["SinglePointConstrSelection;1", "SubcaseStart;1", "StaticLoadSelection;2", "SubcaseStart;2",
  "StaticSubcaseSelection;1", "EigenMethodSelection;6"];
const factorOf = (records) => run("buckling", records, BUCKLING).eigenvalues.at(-1).rows[0].eigenvalue;

for (const card of ["ShellQuad4", "ShellTria3"]) {
  test(`buckling of a curved strip of ${card} in bending: that of ShellQuad8, and of its facets with their own normals`,
    () => {
      const shared = factorOf(arc(card, { cells: 32 }));
      within(shared, factorOf(arc("ShellQuad8", { cells: 16 })), 3e-3, `${card} against ShellQuad8`);
      within(shared, factorOf(arc(card, { cells: 32, ownNormals: true })), 3e-3,
        `${card}, shared normals against its own`);
    });

  test(`the first mode of a curved strip of ${card} falls with the compression that buckles it`, () => {
    const critical = factorOf(arc(card));
    const prestressed = ["SinglePointConstrSelection;1", "SubcaseStart;1", "StaticLoadSelection;2", "SubcaseStart;2",
      "StaticSubcaseSelection;1", "EigenMethodSelection;6"];
    const first = (force) => run("modes", arc(card, { force }), prestressed).eigenvalues.at(-1).rows[0].cycles;
    // Under a fixed preload the first root of K + λ K_σ falls as √(1 − P / P_cr) where the first mode and the first
    // buckling mode are alike, as on this strip (within a few per cent at 90 % of P_cr).
    const ratio = first(0.9 * critical) / first(1e-9 * critical);
    within(ratio, Math.sqrt(0.1), 0.15, `${card}: f / f0 at 90 % of the critical load`);
  });
}

// A laminate is where its plies are, whatever surface its grid points describe. A plate whose reference surface is
// its lower skin (bottomOffset 0) and the same plate centred on its grid points have the same modes, free, and the
// same buckling factor, simply supported and compressed on its middle surface (the edge forces carried to the grid
// points with the moment of their distance): the mass and the differential stiffness are formed on the middle surface
// of the laminate (EdgeShearShellFamily::Data::atMiddle). With the lumped mass at the reference surface the first
// frequencies fell by up to 10 %, and the buckling factor by 4 % (84 % with the reference surface a thickness away).
// The supports are the same in both only where they act the same at both surfaces: on a free plate, and through the
// rotations about the edges held (a support at a skin that leaves them free is another support).
function plate(card, { bottom = "", count = 6, supported = false } = {}) {
  const records = [], node = (i, j) => 1 + i + (count + 1) * j;
  for (let j = 0; j <= count; ++j)
    for (let i = 0; i <= count; ++i)
      records.push(`Node;${node(i, j)};;${real((200 * i) / count)};${real((100 * j) / count)};0.`);
  let element = 0;
  for (let j = 0; j < count; ++j)
    for (let i = 0; i < count; ++i)
      if (card === "ShellQuad4") {
        const corners = [node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)];
        records.push(`ShellQuad4;${++element};1;${corners.join(";")}`);
      } else
        records.push(`ShellTria3;${++element};1;${node(i, j)};${node(i + 1, j)};${node(i + 1, j + 1)}`,
          `ShellTria3;${++element};1;${node(i, j)};${node(i + 1, j + 1)};${node(i, j + 1)}`);
  records.push(`CompProp;1;${bottom};;;;0.;;;1;4.;0.;;1;4.;90.;;1;4.;0.`,
    "OrthoMat2D;1;140000.;10000.;0.3;5000.;5000.;3000.;1.6E-9", "LanczosEigenMethod;6;;;9");
  if (!supported)
    return records;
  const across = [], along = [], all = [];
  for (let j = 0; j <= count; ++j) across.push(node(0, j), node(count, j));
  for (let i = 0; i <= count; ++i) along.push(node(i, 0), node(i, count));
  for (let k = 1; k <= (count + 1) ** 2; ++k) all.push(k);
  records.push(`SinglePointConstrList;1;34;${across.join(";")}`, `SinglePointConstrList;1;35;${along.join(";")}`,
    `SinglePointConstrList;1;6;${all.join(";")}`, `SinglePointConstrList;1;12;${node(0, 0)}`,
    `SinglePointConstrList;1;2;${node(count, 0)}`);
  const arm = bottom === "" ? 0 : Number(bottom) + 6; // the middle of the 12 of the laminate from the grid points
  for (let j = 0; j <= count; ++j) {
    const share = (100 / count) * (j === 0 || j === count ? 0.5 : 1);
    for (const [i, sign] of [[0, 1], [count, -1]]) {
      records.push(`PointForceLoad;2;${node(i, j)};;${real(share)};${real(sign)};0.;0.`);
      if (arm !== 0) records.push(`PointMomentLoad;2;${node(i, j)};;${real(share * arm)};0.;${real(sign)};0.`);
    }
  }
  return records;
}
for (const card of ["ShellQuad4", "ShellTria3"])
  test(`a laminate of ${card} whose reference surface is a skin has the modes and the buckling of the laminate centred`,
    () => {
      // the elastic roots of the free plate, after its six rigid motions
      const modes = (bottom) => run("modes", plate(card, { bottom }), ["SubcaseStart;1", "EigenMethodSelection;6"])
        .eigenvalues[0].rows.slice(6).map((r) => r.eigenvalue);
      const centred = modes(""), skin = modes("0.");
      skin.forEach((value, k) => within(value, centred[k], 1e-5, `${card}: mode ${k + 7}`));
      within(factorOf(plate(card, { bottom: "0.", supported: true })), factorOf(plate(card, { supported: true })), 1e-5,
        `${card}: buckling factor`);
    });

// A free ring of plies across its axis (their fibres around it) under a rise: the plies expand along their fibres by
// α1 ΔT, and the ring of the middle of the laminate by α1 ΔT R. Its laminate is off its reference surface by e (a
// bottomOffset): the free dilatation is the homothety of the middle surface. With that of the reference surface, the
// ring took a strain e/R times the mean dilatation of the plies, 30 times α1 ΔT: 29 % on the radius for e/R = 1 %.
test("a free ring of ShellQuad4 whose laminate is off its reference surface expands as the ring of its middle", () => {
  const AROUND = 48, MIDDLE = 10, E = 0.1, RISE = 100, ALPHA1 = -0.5e-6, THICKNESS = 0.2;
  const records = [], node = (i, j) => 1 + (i % AROUND) + AROUND * j, held = [];
  for (let j = 0; j < 2; ++j)
    for (let i = 0; i < AROUND; ++i) {
      const angle = (2 * Math.PI * i) / AROUND, radius = MIDDLE - E;
      records.push(`Node;${node(i, j)};7;${real(radius)};${real((360 * i) / AROUND)};${real(0.5 * j)};7`);
      if (j === 0) held.push(node(i, j));
    }
  for (let i = 0; i < AROUND; ++i)
    records.push(`ShellQuad4;${i + 1};1;${node(i, 0)};${node(i + 1, 0)};${node(i + 1, 1)};${node(i, 1)};;8`);
  records.push("CylindricalFrameByPoints;7;0;0.;0.;0.;0.;0.;1.;1.;0.;0.",
    "RectFrameByPoints;8;0;0.;0.;0.;1.;0.;0.;0.;0.;1.",
    `OrthoMat2D;1;140000.;10000.;0.3;5000.;5000.;3000.;;${ALPHA1};3.E-5`,
    `CompProp;1;${real(E - THICKNESS / 2)};;;;0.;;;1;${real(THICKNESS)};90.;Yes`,
    `SinglePointConstrList;1;2;${[...Array(2 * AROUND).keys()].map((k) => k + 1).join(";")}`,
    `SinglePointConstrList;1;3;${held.join(";")}`, `DefaultTemperatureLoad;5;${real(RISE)}`);
  const result = run("statics", records, ["SinglePointConstrSelection;1", "SubcaseStart;1",
    "TemperatureSelection;5;TemperatureLoadPart", "DisplacementOutput;All"]);
  const table = result.nodalTables.find((t) => t.kind === "displacements");
  // the radial component, in the cylindrical displacement system of the grid point
  within(table.values[6 * table.ids.indexOf(1)], ALPHA1 * RISE * MIDDLE, 3e-3, "radial expansion");
});

// Glued shells. A skin glued on the face of a solid by the grid points of its middle surface, half its thickness from
// the face, ties the point of its shell that is on the face: u_s − θ_s × d = u_P (GlueConstraints, "the tie"). The
// sandwich then bends as the one whose skins have their grid points on the faces of the core and their laminate
// above them (bottomOffset). Without the rotation of the skin, its lever arm was lost: a sandwich of a soft core 0.8
// thick and skins 0.1 thick was 26 % too flexible. Two sheets laid on one another are glued with the default
// tolerance: the gap that counts is that between their surfaces, the distance of their middle surfaces less their
// half thicknesses (GlueSearch), as the contact search of the model measures it.
function sandwich({ onFaces }) {
  const N = 4, LAYERS = 2, SIDE = 20, CORE = 0.8, SKIN = 0.1, records = [];
  const grid = (i, j, k) => 1 + i + (N + 1) * j + (N + 1) ** 2 * k, skin = (o, i, j) => o + 1 + i + (N + 1) * j;
  const solids = [], shells = [];
  for (let k = 0; k <= LAYERS; ++k)
    for (let j = 0; j <= N; ++j)
      for (let i = 0; i <= N; ++i)
        records.push(`Node;${grid(i, j, k)};;${real((SIDE * i) / N)};${real((SIDE * j) / N)};` +
          real(SKIN + (CORE * k) / LAYERS));
  let element = 0;
  for (let k = 0; k < LAYERS; ++k)
    for (let j = 0; j < N; ++j)
      for (let i = 0; i < N; ++i) {
        const corners = [grid(i, j, k), grid(i + 1, j, k), grid(i + 1, j + 1, k), grid(i, j + 1, k),
          grid(i, j, k + 1), grid(i + 1, j, k + 1), grid(i + 1, j + 1, k + 1), grid(i, j + 1, k + 1)];
        records.push(`SolidHexa;${++element};1;${corners.join(";")}`);
        solids.push(element);
      }
  const skins = [[500, SKIN / 2, SKIN, -SKIN], [600, SKIN + CORE + SKIN / 2, SKIN + CORE, 0]];
  for (const [o, middle, face, bottom] of skins) {
    for (let j = 0; j <= N; ++j)
      for (let i = 0; i <= N; ++i)
        records.push(`Node;${skin(o, i, j)};;${real((SIDE * i) / N)};${real((SIDE * j) / N)};` +
          real(onFaces ? face : middle));
    for (let j = 0; j < N; ++j)
      for (let i = 0; i < N; ++i) {
        const corners = [skin(o, i, j), skin(o, i + 1, j), skin(o, i + 1, j + 1), skin(o, i, j + 1)];
        records.push(`ShellQuad4;${o + 1 + i + N * j};${o};${corners.join(";")}`);
        shells.push(o + 1 + i + N * j);
      }
    records.push(`CompProp;${o};${onFaces ? real(bottom) : ""};;;;;;;2;0.05;0.;;2;0.05;90.`);
    const edge = [];
    for (let j = 0; j <= N; ++j) edge.push(skin(o, 0, j), skin(o, N, j));
    for (let i = 1; i < N; ++i) edge.push(skin(o, i, 0), skin(o, i, N));
    const all = [...Array((N + 1) ** 2).keys()].map((k) => o + 1 + k);
    records.push(`SinglePointConstrList;1;3;${edge.join(";")}`, `SinglePointConstrList;1;6;${all.join(";")}`);
  }
  records.push("IsoMat;1;50000.;;0.3", "SolidProp;1;1", "OrthoMat2D;2;2.5E+7;1.E+6;0.25;5.E+5;5.E+5;2.E+5",
    `SinglePointConstrList;1;12;${skin(500, 0, 0)}`, `SinglePointConstrList;1;2;${skin(500, N, 0)}`,
    `ContactElemSurface;11;${solids.join(";")}`, "ContactBody;1;ThreeDimensional;Deformable;11",
    `ContactElemSurface;12;${shells.join(";")}`, "ContactBody;2;ThreeDimensional;Deformable;12",
    "ContactTable;5;;;1;;;Secondary;2;;;;;1;Primary;1", `PointForceLoad;2;${skin(600, N / 2, N / 2)};;1.;0.;0.;-1.`);
  const result = run("statics", records, ["SinglePointConstrSelection;1", "ContactSelection;5", "SubcaseStart;1",
    "StaticLoadSelection;2", "DisplacementOutput;All"]);
  const table = result.nodalTables.find((t) => t.kind === "displacements");
  return table.values[6 * table.ids.indexOf(grid(N / 2, N / 2, LAYERS / 2)) + 2];
}
test("a skin glued on a solid by its middle surface bends as one whose grid points are on the face", () => {
  within(sandwich({ onFaces: false }), sandwich({ onFaces: true }), 2e-2, "deflection of the middle of the core");
});

test("two sheets laid on one another are glued with the default tolerance", () => {
  const records = [], node = (i, j, o = 0) => o + 1 + i + 5 * j, lower = [], upper = [];
  for (let j = 0; j <= 2; ++j)
    for (let i = 0; i <= 4; ++i)
      records.push(`Node;${node(i, j)};;${real(0.25 * i)};${real(0.25 * j)};0.`,
        `Node;${node(i, j, 1000)};;${real(0.25 * i)};${real(0.25 * j)};0.06`);
  let element = 0;
  for (let j = 0; j < 2; ++j)
    for (let i = 0; i < 4; ++i) {
      ++element;
      records.push(`ShellQuad4;${element};1;${node(i, j)};${node(i + 1, j)};${node(i + 1, j + 1)};${node(i, j + 1)}`,
        `ShellQuad4;${1000 + element};2;` +
          [node(i, j, 1000), node(i + 1, j, 1000), node(i + 1, j + 1, 1000), node(i, j + 1, 1000)].join(";"));
      lower.push(element); upper.push(1000 + element);
    }
  records.push("OrthoMat2D;1;140000.;10000.;0.3;5000.;5000.;3000.", "CompProp;1;;;;;;;;1;0.06;0.",
    "CompProp;2;;;;;;;;1;0.06;0.",
    `ContactElemSurface;11;${lower.join(";")}`, `ContactElemSurface;12;${upper.join(";")}`,
    "ContactBody;1;ThreeDimensional;Deformable;11", "ContactBody;2;ThreeDimensional;Deformable;12",
    `SinglePointConstrList;1;123456;${[0, 1, 2].map((j) => node(0, j)).join(";")}`);
  for (let j = 0; j <= 2; ++j) records.push(`PointForceLoad;2;${node(4, j)};;0.01;0.;0.;1.`);
  const deflection = (tolerance) => {
    const result = run("statics", [...records, `ContactTable;5;;;1;;;Secondary;2;${tolerance};;;;1;Primary;1`],
      ["SinglePointConstrSelection;1", "ContactSelection;5", "SubcaseStart;1", "StaticLoadSelection;2",
        "DisplacementOutput;All"]);
    assert.ok(result.diagnostics.some((d) => d.code === "glued-pair"), "the pair is glued");
    const table = result.nodalTables.find((t) => t.kind === "displacements");
    return table.values[6 * table.ids.indexOf(node(4, 1)) + 2];
  };
  within(deflection(""), deflection("0.061"), 1e-9, "default tolerance against one above the distance of the middles");
});

// Two sheets of 0.06 laid on one another (their middle surfaces at z = 0 and 0.06), clamped at x = 0 and loaded at the
// other end. The grid points of each sheet stand at the height `lower.z` or `upper.z`; `offset` (of the elements),
// `bottom` (of the laminate) and `isTurned` (the normal down) say where the material is from there.
function laidSheets({ lower, upper, order = [2, 1], options = {}, extra = [] }) {
  const records = [...extra], bodies = [];
  const node = (sheet, i, j) => 1000 * sheet + 1 + i + 5 * j;
  [lower, upper].forEach(({ z, offset = "", bottom = "", isTurned = false }, sheet) => {
    const ids = [];
    for (let j = 0; j <= 2; ++j)
      for (let i = 0; i <= 4; ++i)
        records.push(`Node;${node(sheet, i, j)};;${real(0.25 * i)};${real(0.25 * j)};${real(z)}`);
    for (let j = 0; j < 2; ++j)
      for (let i = 0; i < 4; ++i) {
        ids.push(1000 * sheet + 1 + ids.length);
        const corners = [node(sheet, i, j), node(sheet, i + 1, j), node(sheet, i + 1, j + 1), node(sheet, i, j + 1)];
        if (isTurned) corners.reverse();
        records.push(`ShellQuad4;${ids.at(-1)};${sheet + 1};${corners.join(";")};;;`
          + (offset === "" ? "" : real(offset)));
      }
    records.push(`CompProp;${sheet + 1};${bottom === "" ? "" : real(bottom)};;;;;;;1;0.06;0.`);
    bodies.push(`ContactElemSurface;${11 + sheet};${ids.join(";")}`,
      `ContactBody;${sheet + 1};ThreeDimensional;Deformable;${11 + sheet}`);
  });
  const clamped = [0, 1].flatMap((sheet) => [0, 1, 2].map((j) => node(sheet, 0, j)));
  records.push(...bodies, "OrthoMat2D;1;140000.;10000.;0.3;5000.;5000.;3000.", "Parameter;GlueMethod;PointTie",
    `ContactTable;5;;;1;;;Secondary;${order[0]};;;;;1;Primary;${order[1]}`,
    `SinglePointConstrList;1;123456;${clamped.join(";")}`);
  for (let j = 0; j <= 2; ++j) records.push(`PointForceLoad;2;${node(0, 4, j)};;0.01;0.;0.;1.`);
  const result = run("statics", records, ["SinglePointConstrSelection;1", "ContactSelection;5", "SubcaseStart;1",
    "StaticLoadSelection;2", "DisplacementOutput;All"], options);
  const table = result.nodalTables.find((t) => t.kind === "displacements");
  const pair = result.diagnostics.find((d) => d.code === "glued-pair");
  return { deflections: [0, 1].map((sheet) => table.values[6 * table.ids.indexOf(node(sheet, 4, 1)) + 2]),
    tied: Number(/: (\d+) grid points tied/.exec(pair.text)[1]), diagnostics: result.diagnostics };
}

const LAID_SHEETS = [
  ["elements offset towards one another", { lower: { z: -0.2, offset: 0.2 }, upper: { z: 0.31, offset: -0.25 } }],
  ["elements offset the same way", { lower: { z: -0.2, offset: 0.2 }, upper: { z: -0.14, offset: 0.2 } }],
  ["an offset along a normal that points down",
    { lower: { z: -0.2, offset: -0.2, isTurned: true }, upper: { z: 0.06 } }],
  ["laminates that stand on their grid points",
    { lower: { z: 0.03, bottom: -0.06 }, upper: { z: 0.03, bottom: 0 } }],
  ["a laminate off its grid points in an offset element",
    { lower: { z: 0 }, upper: { z: 0.4, offset: -0.4, bottom: 0.03 } }]];

const offsetWarnings = (joint) => joint.diagnostics.filter((d) => d.code === "glue-offset-secondary");

test("two sheets laid on one another are glued wherever their grid points are across them", () => {
  const reference = laidSheets({ lower: { z: 0 }, upper: { z: 0.06 } });
  assert.equal(reference.tied, 12);
  for (const [name, sheets] of LAID_SHEETS)
    for (const order of [[2, 1], [1, 2]]) {
      const joint = laidSheets({ ...sheets, order });
      assert.equal(joint.tied, reference.tied, `${name}: the grid points tied`);
      assert.equal(offsetWarnings(joint).length, 0, name);
      joint.deflections.forEach((value, sheet) => within(value, reference.deflections[sheet], 1e-6,
        `${name}, body ${order[0]} secondary, sheet ${sheet + 1}`));
    }
});

// The elements of this formulation do not read the rotations of the grid points: the tie takes the rotation of the
// normal fibre of the offset sheet from their own unknowns. Tied by its grid points alone, a sheet whose grid points
// are 0.25 from its middle surface slipped on the other one (2.5 times the deflection).
for (const [name, sheets] of LAID_SHEETS)
  test(`offset sheets are glued by their surfaces, MixedHybridFormulation: ${name}`, () => {
    const options = { elementFormulation: "MixedHybridFormulation", formulationGeometry: {} };
    const reference = laidSheets({ lower: { z: 0 }, upper: { z: 0.06 }, options });
    const joint = laidSheets({ ...sheets, options });
    assert.equal(joint.tied, reference.tied, "the grid points tied");
    assert.equal(offsetWarnings(joint).length, 0);
    joint.deflections.forEach((value, sheet) =>
      within(value, reference.deflections[sheet], 2e-3, `the deflection of sheet ${sheet + 1}`));
  });

// In ClassicFormulation the tie reads the rotations of the grid points: where a rigid element makes them dependent, it
// holds the grid points instead, and the sheet slips when they are outside of it.
test("an offset sheet whose rotations another relation makes dependent is warned", () => {
  const rotationsHeld = [];
  for (let j = 0; j <= 2; ++j)
    for (let i = 1; i <= 4; ++i)
      rotationsHeld.push(`RigidBodyMulti;${9000 + i + 5 * j};1;${1 + i + 5 * j};123456;DependentDofs;1;` +
        `${1001 + i + 5 * j};456`);
  const upper = { z: 0.31, offset: -0.25 };
  const [warning] = offsetWarnings(laidSheets({ lower: { z: 0 }, upper, extra: rotationsHeld }));
  assert.equal(warning?.severity, "warning");
  assert.match(warning.text, /12 tied grid points of offset shells/);
  assert.equal(offsetWarnings(laidSheets({ lower: { z: 0 }, upper: { z: 0.06 }, extra: rotationsHeld })).length, 0);
});

test("two sheets apart are not glued because their grid points are near one another", () => {
  const joint = laidSheets({ lower: { z: 0, offset: -0.1 }, upper: { z: 0.06, offset: 0.1 } });
  assert.equal(joint.tied, 0);
  assert.ok(Math.abs(joint.deflections[1]) < 1e-9 * Math.abs(joint.deflections[0]), "the upper sheet is not carried");
});

// The glue holds the primary surface at the secondary grid points only: a secondary mesh much coarser than the primary
// one gives way between them. Two plates of 2 × 1, 6 × 3 cells glued face to face, one way and the other.
test("a glued pair whose secondary mesh is much coarser than the primary one is warned", () => {
  const plate = (offset, element, property, z, nx, ny) => {
    const node = (i, j) => offset + 1 + i + (nx + 1) * j;
    const records = [];
    for (let j = 0; j <= ny; ++j)
      for (let i = 0; i <= nx; ++i) records.push(`Node;${node(i, j)};;${real(2 * i / nx)};${real(j / ny)};${real(z)}`);
    const ids = [];
    for (let j = 0; j < ny; ++j)
      for (let i = 0; i < nx; ++i) {
        ids.push(element + ids.length);
        const corners = [node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)];
        records.push(`ShellQuad4;${ids.at(-1)};${property};${corners.join(";")}`);
      }
    return { records, ids, edge: Array.from({ length: ny + 1 }, (_, j) => node(0, j)), tip: node(nx, 0) };
  };
  const said = (primary, secondary) => {
    const lower = plate(0, 1, 1, 0, ...primary);
    const upper = plate(1000, 1001, 1, 0.1, ...secondary);
    const result = run("statics", [...lower.records, ...upper.records, "IsoMat;1;70000.;;0.3", "ShellProp;1;1;0.1;1;;1",
      `ContactElemSurface;11;${lower.ids.join(";")}`, `ContactElemSurface;12;${upper.ids.join(";")}`,
      "ContactBody;1;ThreeDimensional;Deformable;11", "ContactBody;2;ThreeDimensional;Deformable;12",
      "ContactTable;5;;;1;;;Secondary;2;0.12;;;;1;Primary;1",
      `SinglePointConstrList;1;123456;${lower.edge.join(";")}`, `PointForceLoad;2;${lower.tip};;1.;0.;0.;1.`],
    ["SinglePointConstrSelection;1", "ContactSelection;5", "SubcaseStart;1", "StaticLoadSelection;2"]);
    assert.ok(result.diagnostics.some((d) => d.code === "glued-pair"), "the pair is glued");
    return result.diagnostics.filter((d) => d.code === "glue-coarse-secondary");
  };
  const [warning] = said([6, 3], [2, 1]);
  assert.equal(warning?.severity, "warning");
  assert.match(warning.text, /3 times those of the primary surface/);
  assert.equal(said([2, 1], [6, 3]).length, 0, "the finer surface secondary");
  assert.equal(said([6, 3], [4, 2]).length, 0, "a ratio of 1.5");
});

// Tsai-Wu: an interaction term F12 above √(F11 F22) opens the envelope. Along a stress the criterion never reaches, the
// strength ratio is that of no failure (1e20), not 1/b, and the model is warned of the term.
test("the strength ratio of a stress an open Tsai-Wu envelope never reaches is that of no failure", () => {
  // A ply along x under σ1 = −1000, σ2 = 40: a = −1.82, b = 0.93, b² + 4a < 0.
  const records = ["Node;1;;0.;0.;0.", "Node;2;;1.;0.;0.", "Node;3;;0.;1.;0.", "Node;4;;1.;1.;0.",
    "ShellQuad4;1;1;1;2;4;3;0.",
    "OrthoMat2D;1;140000.;10000.;0.3;5000.;5000.;3000.;;;;;2000.;1200.;50.;200.;80.;;3.E-5",
    "CompProp;1;;;;TsaiWu;;;;1;0.2;0.;Yes", "Parameter;StrengthRatioCompositeStress;Yes",
    "SinglePointConstrList;1;123456;1", "SinglePointConstrList;1;3456;2;3;4",
    "PointForceLoad;2;2;;1.;-100.;-4.;0.", "PointForceLoad;2;4;;1.;-100.;4.;0.", "PointForceLoad;2;3;;1.;100.;4.;0.",
    "PointForceLoad;2;1;;1.;100.;-4.;0."];
  const result = run("statics", records, ["SinglePointConstrSelection;1", "StressOutput;All", "SubcaseStart;1",
    "StaticLoadSelection;2"]);
  const ratios = result.elementTables.find((t) => t.kind === "strengthRatios" && t.elementType.includes("Composite"));
  assert.ok(ratios, "the table of the strength ratios");
  assert.equal(ratios.values[0], 1e20);
  assert.ok(result.diagnostics.some((d) => d.code === "open-failure-envelope"), "the warning of the open envelope");
});
