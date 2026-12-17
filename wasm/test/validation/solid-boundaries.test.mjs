// The boundaries of the solids: the skin of a faceted mesh, the connections and the forces at the grid points of their
// faces, their junction with shells, and what the run says of them (docs/mixed-hybrid-formulation-spec.md, sections 3.6,
// 4.4 and 7).
//
// Run: node --test wasm/test/validation/solid-boundaries.test.mjs

import assert from "node:assert/strict";
import { oor, solver, test } from "./support.mjs";
import { displacement, real } from "../helpers/static-models.mjs";

const YOUNG = 210000, NU = 0.3, DENSITY = 7.85e-9;
const MIXED = ["Parameter;ElementFormulation;MixedHybridFormulation", "Parameter;GeometryDeclarations;Given"];
const SOLIDS = ["SolidHexa", "SolidTetra", "SolidPenta", "SolidPyramid"];
// The faces of a hexahedron (corners 1-4 and 5-8 its opposite faces), turning about their outward normals.
const FACES = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]];

// A structured mesh of nx × ny × nz cells whose grid points are place(u, v, w), u, v, w in [0, 1]: hexahedra, two
// pentahedra, six tetrahedra on one diagonal, or six pyramids on the centre of each cell.
function block(card, [nx, ny, nz], place) {
  const points = [], elements = [], ids = new Map();
  const node = (point) => {
    const key = point.map((x) => Math.round(x * 1e6)).join(",");
    if (!ids.has(key)) { points.push(point); ids.set(key, points.length); }
    return ids.get(key);
  };
  for (let i = 0; i < nx; ++i)
    for (let j = 0; j < ny; ++j)
      for (let k = 0; k < nz; ++k) {
        const c = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]
          .map(([a, b, d]) => node(place((i + a) / nx, (j + b) / ny, (k + d) / nz)));
        if (card === "SolidHexa") elements.push(c);
        else if (card === "SolidPenta")
          elements.push([c[0], c[1], c[2], c[4], c[5], c[6]], [c[0], c[2], c[3], c[4], c[6], c[7]]);
        else if (card === "SolidTetra")
          for (const [a, b] of [[1, 2], [2, 3], [3, 7], [7, 4], [4, 5], [5, 1]]) elements.push([c[0], c[a], c[b], c[6]]);
        else {
          const centre = node([0, 1, 2].map((x) => c.reduce((sum, g) => sum + points[g - 1][x], 0) / 8));
          for (const face of FACES) elements.push([...face.map((x) => c[x]).reverse(), centre]);
        }
      }
  return { card, points, elements, node, at: (test) => points.flatMap((x, i) => (test(x) ? [i + 1] : [])) };
}
const box = (a, b, c) => (u, v, w) => [a * u, b * v, c * w];

function recordsOf(mesh, { mixed = true, density = DENSITY } = {}) {
  return [...mesh.points.map((x, i) => `Node;${i + 1};;${x.map(real).join(";")}`),
    ...mesh.elements.map((e, i) => `${mesh.card};${i + 1};1;${e.join(";")}`), "SolidProp;1;1",
    `IsoMat;1;${real(YOUNG)};;${NU};${density ?? ""}`, ...(mixed ? MIXED : [])];
}

function withDeck(solution, control, records, action) {
  oor.writeFile("/work/solids.oos", ["[executive]", `SolutionSequence;${solution}`, "[case]", ...control, "[model]",
    ...records, ""].join("\n"));
  const deck = oor.readModel("/work/solids.oos", { strict: true });
  try { return action(deck); } finally { deck.delete(); }
}
function solve(analysis, control, records, options = {}, reading = {}) {
  return withDeck({ statics: 101, modes: 103 }[analysis], control, records, (deck) => {
    const model = solver.modelFromReader(oor, deck, reading);
    try { return solver.run(model, analysis, options); } finally { model.delete(); }
  });
}
const FREE = ["SubcaseStart;1", "EigenMethodSelection;6"];
const METHOD = "LanczosEigenMethod;6;;;8";
const LOADED = ["SinglePointConstrSelection;1", "DisplacementOutput;All", "SinglePointConstrForceOutput;All",
  "MultiPointConstrForceOutput;All", "SubcaseStart;1", "StaticLoadSelection;2"];
const frequencies = (run) => Array.from(run.eigenvalues[0].rows, (row) => row.cycles);
const codes = (run) => run.diagnostics.map((d) => d.code);
const noteOf = (run, code) => run.diagnostics.find((d) => d.code === code);

// ---- the skin of a faceted mesh

// The volume of the polyhedron of the grid points of a quarter of a tube of radii a and b and length l in n facets.
const tubeVolume = (a, b, l, n) => (l * n * Math.sin(Math.PI / 2 / n) * (b * b - a * a)) / 2;

for (const card of SOLIDS)
  test(`a faceted tube of ${card} has the volume of its polyhedron`, () => {
    // Facets of 22.5, 30 and 45 degrees, folds by the angle of the model. The rims of the flat ends were read as
    // circles between quadrilaterals (a mass 0.09 to 0.16 % too large), and thin layers were folded by them.
    for (const [facets, layers] of [[4, 1], [4, 3], [3, 3], [2, 1], [2, 3]]) {
      const tube = block(card, [layers, facets, 1], (u, v, w) =>
        [(80 + 20 * u) * Math.cos((v * Math.PI) / 2), (80 + 20 * u) * Math.sin((v * Math.PI) / 2), 60 * w]);
      const run = solve("modes", FREE, [...recordsOf(tube), METHOD, "Parameter;WeightReferenceNode;0"]);
      const mass = DENSITY * tubeVolume(80, 100, 60, facets);
      assert.ok(Math.abs(run.gridPointWeight.masses[0] / mass - 1) < 1e-11,
        `${facets} facets, ${layers} layers: mass ${run.gridPointWeight.masses[0] / mass} of the polyhedron's`);
    }
  });

test("a smooth tube of SolidHexa follows its circles", () => {
  // The same mesh with a fold angle above that of its facets: the ring between two circles, to the fit of the curves.
  const tube = block("SolidHexa", [2, 4, 1], (u, v, w) =>
    [(80 + 20 * u) * Math.cos((v * Math.PI) / 2), (80 + 20 * u) * Math.sin((v * Math.PI) / 2), 60 * w]);
  const run = solve("modes", FREE, [...recordsOf(tube), METHOD, "Parameter;WeightReferenceNode;0",
    "Parameter;ShellNormalAngle;23."]);
  const mass = DENSITY * (Math.PI / 4) * (100 ** 2 - 80 ** 2) * 60;
  assert.ok(Math.abs(run.gridPointWeight.masses[0] / mass - 1) < 1e-6, `${run.gridPointWeight.masses[0] / mass}`);
});

// ---- the connections

// The 40 × 20 × 20 block, free, with a mass at the middle of its end face held by `link` on its grid points.
function weighted(card, cells, { link = "RigidInterpolation", mixed = true, legs = () => true, options = {} } = {}) {
  const mesh = block(card, cells, box(40, 20, 20));
  const grids = mesh.at((x) => Math.abs(x[0] - 40) < 1e-9 && legs(x)), reference = mesh.points.length + 1;
  const count = mesh.elements.length;
  const run = solve("modes", FREE, [...recordsOf(mesh, { mixed }), METHOD, `Node;${reference};;40.;10.;10.`,
    link === "RigidBodyStar" ? `${link};${count + 1};${reference};123456;${grids.join(";")}`
      : `${link};${count + 1};${reference};123456;1;1.;123;${grids.length};${grids.join(";")}`,
    `PointMassInertia;${count + 2};${reference};;1.e-4`], options);
  return { run, first: frequencies(run).find((f) => f > 1), zeros: frequencies(run).filter((f) => Math.abs(f) < 1) };
}

// The first frequency in ClassicFormulation on 24 × 12 × 12 SolidHexa: 33 078 (32 302 on 8 × 4 × 4).
const INTERPOLATED = 33078;

for (const card of SOLIDS)
  test(`a RigidInterpolation on a face of ${card} in MixedHybridFormulation holds the face, not its grid points`, () => {
    // The forces it gives the grid points were concentrated forces: 9 924 to 13 408 on these meshes.
    for (const cells of [[2, 1, 1], [4, 2, 2]]) {
      const { run, first, zeros } = weighted(card, cells);
      assert.equal(zeros.length, 6);
      assert.ok(Math.abs(first / INTERPOLATED - 1) < 0.035, `${cells}: ${first}`);
      assert.ok(!codes(run).includes("interpolation-on-solid-points"));
    }
  });

test("a RigidInterpolation on points of solids of MixedHybridFormulation is said", () => {
  // Two corners of the face on a diagonal, and one more: no face is whole.
  const { run } = weighted("SolidHexa", [2, 1, 1], { legs: (x) => x[1] + x[2] < 30 });
  const note = noteOf(run, "interpolation-on-solid-points");
  assert.equal(note?.severity, "warning");
  assert.match(note.message, /^3 of the 3 grid points/);
  assert.equal(run.diagnostics.filter((d) => d.code === "interpolation-on-solid-points").length, 1);
  const classic = weighted("SolidHexa", [2, 1, 1], { mixed: false, legs: (x) => x[1] + x[2] < 30 });
  assert.ok(!codes(classic.run).includes("interpolation-on-solid-points"));
});

// A thick tube, clamped at one end, its bore held by a RigidInterpolation over half of its
// length, loaded at the reference grid point; `grids` in a cylindrical displacement system when `cylindrical`.
function bearing(card, { cylindrical = false } = {}) {
  const tube = block(card, [1, 8, 4], (u, v, w) =>
    [(10 + 10 * u) * Math.cos(2 * Math.PI * v), (10 + 10 * u) * Math.sin(2 * Math.PI * v), 40 * w]);
  const legs = tube.at((x) => Math.abs(Math.hypot(x[0], x[1]) - 10) < 1e-6 && x[2] < 20.1);
  const reference = tube.points.length + 1, count = tube.elements.length;
  const records = recordsOf(tube).map((r) => (cylindrical && r.startsWith("Node;") ? `${r};7` : r));
  return { tube, reference, records: [...records, "CylindricalFrameByPoints;7;;0.;0.;0.;0.;0.;1.;1.;0.;0.",
    "Parameter;ShellNormalAngle;46.", `Node;${reference};;0.;0.;-5.`,
    `RigidInterpolation;${count + 1};${reference};123456;1;1.;123;${legs.length};${legs.join(";")}`,
    `SinglePointConstrList;1;123;${tube.at((x) => Math.abs(x[2] - 40) < 1e-9).join(";")}`,
    `PointForceLoad;2;${reference};;1.;100.;30.;50.`, `PointMomentLoad;2;${reference};;1.;200.;-100.;300.`] };
}

test("a RigidInterpolation on the bore of a tube keeps its resultants and its rigid motions", () => {
  for (const card of ["SolidHexa", "SolidTetra"]) {
    const model = bearing(card);
    const run = solve("statics", LOADED, model.records);
    const places = [...model.tube.points, [0, 0, -5]];
    const totals = (kind) => {
      const table = run.nodalTables.find((t) => t.kind === kind), sum = new Array(6).fill(0);
      table.ids.forEach((id, row) => {
        const [x, y, z] = places[id - 1], f = table.values.subarray(row * 6, row * 6 + 6);
        [f[0], f[1], f[2], y * f[2] - z * f[1] + f[3], z * f[0] - x * f[2] + f[4], x * f[1] - y * f[0] + f[5]]
          .forEach((value, k) => { sum[k] += value; });
      });
      return sum;
    };
    // The reactions balance the loads, and the forces of the connection balance each other.
    const loads = [100, 30, 50, 200 + 5 * 30, -100 - 5 * 100, 300];
    totals("singlePointConstrForces").forEach((value, k) =>
      assert.ok(Math.abs(value + loads[k]) < 1e-7, `${card}, reaction ${k + 1}: ${value}`));
    totals("multiPointConstrForces").forEach((value, k) =>
      assert.ok(Math.abs(value) < 1e-7, `${card}, connection ${k + 1}: ${value}`));
    // The displacement systems of the grid points change nothing.
    const turned = bearing(card, { cylindrical: true });
    const other = solve("statics", LOADED, turned.records);
    for (let c = 0; c < 6; ++c) {
      const value = displacement(run, model.reference, c);
      assert.ok(Math.abs(displacement(other, turned.reference, c) - value) < 1e-9 * Math.abs(value) + 1e-15,
        `${card}, component ${c + 1}`);
    }
  }
});

test("a RigidInterpolation on solids of MixedHybridFormulation is condensed as on the full path", () => {
  const model = bearing("SolidHexa");
  withDeck(101, LOADED, model.records, (deck) => {
    const built = solver.modelFromReader(oor, deck, { condensation: true });
    try {
      const full = solver.run(built, "statics"), condensed = solver.run(built, "statics", { condensation: "all" });
      assert.ok(condensed.condensation);
      for (let c = 0; c < 6; ++c) {
        const value = displacement(full, model.reference, c);
        assert.ok(Math.abs(displacement(condensed, model.reference, c) / value - 1) < 1e-8,
          `component ${c + 1}: ${displacement(condensed, model.reference, c)}, full path ${value}`);
      }
    } finally { built.delete(); }
  });
});

test("a RigidInterpolation grows with the curved face it holds", () => {
  // A free quarter of a thick tube, heated, and the element on its bore with the same expansion: one homothety, at the
  // reference grid point too, and no stress. The curve of the faces between the grid points grows with them.
  const ALPHA = 1.2e-5, RISE = 100;
  const tube = block("SolidHexa", [1, 2, 1], (u, v, w) =>
    [(10 + 10 * u) * Math.cos((v * Math.PI) / 2), (10 + 10 * u) * Math.sin((v * Math.PI) / 2), 20 * w]);
  const legs = tube.at((x) => Math.abs(Math.hypot(x[0], x[1]) - 10) < 1e-6), reference = tube.points.length + 1;
  const held = (...p) => tube.at((x) => Math.hypot(...x.map((value, k) => value - p[k])) < 1e-9)[0];
  const run = solve("statics", ["SinglePointConstrSelection;1", "DisplacementOutput;All", "SubcaseStart;1",
    "TemperatureSelection;3;TemperatureLoadPart"],
  [...recordsOf(tube).map((r) => (r.startsWith("IsoMat;") ? `${r};${ALPHA};20.` : r)), "DefaultTemperatureLoad;3;120.",
    "Parameter;ShellNormalAngle;46.", `Node;${reference};;3.;1.;25.`,
    `RigidInterpolation;90;${reference};123456;1;1.;123;${legs.length};${legs.join(";")};ThermalExpansion;${ALPHA};20.`,
    `SinglePointConstrList;1;123;${held(10, 0, 0)}`, `SinglePointConstrList;1;23;${held(20, 0, 0)}`,
    `SinglePointConstrList;1;2;${held(10, 0, 20)}`]);
  const places = [...tube.points, [3, 1, 25]];
  places.forEach((x, i) => [x[0] - 10, x[1], x[2], 0, 0, 0].forEach((arm, c) => {
    const value = displacement(run, i + 1, c), exact = ALPHA * RISE * arm;
    assert.ok(Math.abs(value - exact) < 1e-10, `grid point ${i + 1}, component ${c + 1}: ${value}, exact ${exact}`);
  }));
});

test("the shape gradient of a moving RigidInterpolation on solids of MixedHybridFormulation is the analysis'", () => {
  // The end face of a block held by the element: its reference grid point moves across it, then one corner of the
  // face along its side, with which the tractions of the element change.
  const mesh = block("SolidHexa", [2, 1, 1], box(2, 1, 1));
  const grids = mesh.at((x) => x[0] === 2), reference = mesh.points.length + 1;
  const corner = mesh.at((x) => x[0] === 2 && x[1] === 1 && x[2] === 1)[0];
  const records = (move) => [...recordsOf(mesh), `Node;${reference};;2.5;0.4;0.5`,
    `RigidInterpolation;90;${reference};123456;1;1.;123;${grids.length};${grids.join(";")}`,
    `SinglePointConstrList;1;123;${mesh.at((x) => x[0] === 0).join(";")}`,
    `PointForceLoad;2;${reference};;1000.;0.3;1.;0.5`, "DesignVar;1;MOVE;0.;-0.1;0.1", move,
    `DesignRespStructural;10;TIP;Displacement;;;2;;${reference}`];
  for (const move of [`DesignNodeMove;1;${reference};0;1.;0.;1.;0.`, `DesignNodeMove;1;${corner};0;1.;0.;1.;0.`])
    withDeck(101, LOADED, records(move), (deck) => {
      const problem = solver.optimizationFromReader(oor, deck, {});
      try {
        const point = problem.evaluate([0]);
        try {
          const native = point.gradients().responses[0].values[0];
          const step = 1e-4, at = (x) => {
            const moved = problem.evaluate([x]);
            try { return moved.values().responses[0].values[0]; } finally { moved.delete(); }
          };
          const numerical = (at(step) - at(-step)) / (2 * step);
          assert.ok(Math.abs(native - numerical) <= 1e-5 * Math.abs(numerical),
            `${move}: ${native}, differences ${numerical}`);
        } finally { point.delete(); }
      } finally { problem.delete(); }
    });
});

// ---- the forces at the grid points of the faces

for (const card of SOLIDS)
  test(`forces at the corners of the faces of ${card} are the tractions they stand for`, () => {
    // The consistent forces of a uniform stress on the skin of a skewed block held at three points: the strain is
    // uniform, on one element as on several, whichever faces are loaded.
    const stresses = [[[100, 0, 0], [0, 0, 0], [0, 0, 0]], [[-50, 0, 0], [0, -50, 0], [0, 0, -50]],
      [[100, 30, -20], [30, -40, 10], [-20, 10, 60]]];
    for (const cells of [[1, 1, 1], [3, 2, 1]])
      for (const stress of stresses) {
        const mesh = block(card, cells, (u, v, w) => [40 * u + 7 * v, 20 * v, 20 * w]);
        const forces = new Map();
        // The area vectors of the six sides, a cell each (a quadrilateral, or two triangles that share its diagonal).
        const [nx, ny, nz] = cells;
        const skin = new Map();
        const facesOf = { SolidHexa: FACES, SolidPyramid: [[0, 3, 2, 1], [0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]],
          SolidPenta: [[0, 2, 1], [3, 4, 5], [0, 1, 4, 3], [1, 2, 5, 4], [2, 0, 3, 5]],
          SolidTetra: [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]] }[card];
        for (const element of mesh.elements)
          for (const face of facesOf) {
            const grids = face.map((k) => element[k]), key = [...grids].sort((a, b) => a - b).join(",");
            if (skin.has(key)) skin.delete(key); else skin.set(key, { grids, element });
          }
        assert.equal(skin.size, 2 * (nx * ny + ny * nz + nz * nx) * (card === "SolidTetra" ? 2 : 1) +
          (card === "SolidPenta" ? 2 * nx * ny : 0));
        const x = (g) => mesh.points[g - 1], minus = (a, b) => a.map((v, k) => v - b[k]);
        const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
        const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        for (const { grids, element } of skin.values()) {
          let area = grids.length === 3 ? cross(minus(x(grids[1]), x(grids[0])), minus(x(grids[2]), x(grids[0])))
            : cross(minus(x(grids[2]), x(grids[0])), minus(x(grids[3]), x(grids[1])));
          const centre = [0, 1, 2].map((k) => element.reduce((sum, g) => sum + x(g)[k], 0) / element.length);
          area = area.map((v) => v * (dot(area, minus(x(grids[0]), centre)) < 0 ? -0.5 : 0.5));
          for (const g of grids) {
            const sum = forces.get(g) ?? [0, 0, 0];
            forces.set(g, sum.map((v, k) => v + dot(stress[k], area) / grids.length));
          }
        }
        const held = (p) => mesh.at((q) => Math.hypot(...minus(q, p)) < 1e-9)[0];
        const run = solve("statics", LOADED, [...recordsOf(mesh),
          ...[...forces].filter(([, f]) => Math.hypot(...f) > 1e-9)
            .map(([g, f]) => `PointForceLoad;2;${g};;1.;${f.map((v) => real(Number(v.toPrecision(15)))).join(";")}`),
          `SinglePointConstrList;1;123;${held([0, 0, 0])}`, `SinglePointConstrList;1;23;${held([40, 0, 0])}`,
          `SinglePointConstrList;1;3;${held([7, 20, 0])}`]);
        assert.ok(codes(run).includes("forces-read-over-faces") && !codes(run).includes("point-forces-on-solids"));
        // the strain of the stress, and the displacement that has it and is held as the block is
        const trace = stress[0][0] + stress[1][1] + stress[2][2];
        const strain = (a, b) => ((1 + NU) * stress[a][b] - (a === b ? NU * trace : 0)) / YOUNG;
        const exact = ([X, Y, Z]) => {
          const e = (a, b) => strain(a, b);
          // u = e x + ω × x, with v = w = 0 along the x axis and w = 0 at (7, 20, 0)
          const wz = -e(0, 1), wy = e(0, 2), wx = -(7 * (e(0, 2) - wy) + 20 * e(1, 2)) / 20;
          return [e(0, 0) * X + (e(0, 1) - wz) * Y + (e(0, 2) + wy) * Z,
            (e(0, 1) + wz) * X + e(1, 1) * Y + (e(1, 2) - wx) * Z,
            (e(0, 2) - wy) * X + (e(1, 2) + wx) * Y + e(2, 2) * Z];
        };
        const largest = Math.max(...mesh.points.flatMap((p) => exact(p).map(Math.abs)));
        mesh.points.forEach((p, i) => exact(p).forEach((value, c) =>
          assert.ok(Math.abs(displacement(run, i + 1, c) - value) < 1e-9 * largest,
            `${cells}, stress ${stress}, grid point ${i + 1}, ${c + 1}: ${displacement(run, i + 1, c)}, exact ${value}`)));
      }
  });

// ---- what the run says

test("solids numbered inside out, and solids without density, are said", () => {
  const mesh = block("SolidHexa", [2, 1, 1], box(2, 1, 1));
  const [first, second] = mesh.elements, reversed = { ...mesh, elements: [[...first.slice(4), ...first.slice(0, 4)], second] };
  for (const mixed of [true, false]) {
    const right = solve("modes", FREE, [...recordsOf(mesh, { mixed }), METHOD]);
    assert.ok(!codes(right).includes("solid-numbering-reversed"));
    const wrong = solve("modes", FREE, [...recordsOf(reversed, { mixed }), METHOD]);
    const note = noteOf(wrong, "solid-numbering-reversed");
    assert.equal(note?.severity, "warning");
    assert.match(note.message, /^1 of the 2 solids .*SolidHexa 1\)/);
    frequencies(right).slice(6).forEach((f, k) =>
      assert.ok(Math.abs(frequencies(wrong)[k + 6] / f - 1) < 1e-8, "the same solid"));
    // Free and without mass: the answer is that nothing vibrates, and why.
    const massless = solve("modes", FREE, [...recordsOf(mesh, { mixed, density: null }), METHOD]);
    assert.equal(massless.eigenvalues[0].rows.length, 0);
    assert.match(noteOf(massless, "no-normal-mode").message, /no element of the model has a mass/);
  }
});

// A coarse cube beside one of n × n × n cells, with the same grid points where `shared` says so among the corners of
// their common face.
function cubes(card, n, shared = () => true) {
  const coarse = block(card, [1, 1, 1], box(1, 1, 1)), fine = block(card, [n, n, n], (u, v, w) => [1 + u, v, w]);
  const points = [...coarse.points];
  const ids = fine.points.map((x) => {
    const same = coarse.points.findIndex((p) => p.every((value, k) => Math.abs(value - x[k]) < 1e-9));
    if (same >= 0 && shared(x)) return same + 1;
    points.push(x);
    return points.length;
  });
  return { ...coarse, points, elements: [...coarse.elements, ...fine.elements.map((e) => e.map((g) => ids[g - 1]))] };
}

test("meshes of solids that do not match along their common face are said", () => {
  for (const mixed of [true, false])
    for (const card of ["SolidHexa", "SolidTetra"]) {
      const statics = (mesh) => solve("statics", LOADED, [...recordsOf(mesh, { mixed }),
        `SinglePointConstrList;1;123;${mesh.points.flatMap((x, i) => (x[0] === 0 ? [i + 1] : [])).join(";")}`,
        ...mesh.points.flatMap((x, i) => (x[0] === 2 ? [`PointForceLoad;2;${i + 1};;1.;1.;0.;0.`] : []))]);
      const open = noteOf(statics(cubes(card, 2)), "solid-faces-not-joined");
      assert.equal(open?.severity, "warning", `${card}, ${mixed}`);
      assert.match(open.message, /^(5|8) faces of solids/);
      assert.ok(!codes(statics(cubes(card, 1))).includes("solid-faces-not-joined"), "meshes that match");
      // A crack: the same mesh on both sides, open at one corner of the face.
      const isClosed = (x) => x[1] === 0 || x[2] === 0;
      assert.ok(!codes(statics(cubes(card, 1, isClosed))).includes("solid-faces-not-joined"), "a crack");
    }
});

test("a shell on an edge of solids is a hinge in ClassicFormulation and a clamp in MixedHybridFormulation", () => {
  const model = (mixed, covered) => {
    const mesh = block("SolidHexa", [2, 2, 2], box(40, 20, 20)), shells = [];
    const strip = (x0, x1, z) => {
      for (const y of [0, 10])
        shells.push([[x0, y, z], [x1, y, z], [x1, y + 10, z], [x0, y + 10, z]].map((p) => mesh.node(p)));
    };
    const solids = mesh.elements.length;
    // a plate from the upper edge of the end face, continued on the top of the block when `covered`
    strip(40, 60, 20);
    if (covered) strip(20, 40, 20);
    return solve("modes", FREE, [...recordsOf(mesh, { mixed }), METHOD, "ShellProp;2;1;2.;1;;1",
      ...shells.map((s, i) => `ShellQuad4;${solids + i + 1};2;${s.join(";")}`)]);
  };
  const zeros = (run) => frequencies(run).filter((f) => Math.abs(f) < 1).length;
  const hinge = model(false, false);
  assert.equal(zeros(hinge), 7);
  const note = noteOf(hinge, "shell-hinged-on-solids");
  assert.equal(note?.severity, "warning");
  assert.match(note.message, /^2 edges of shells/);
  const clamp = model(true, false);
  assert.equal(zeros(clamp), 6);
  assert.equal(noteOf(clamp, "shell-clamped-on-solids")?.severity, "information");
  const joined = model(false, true);
  assert.equal(zeros(joined), 6);
  assert.ok(!codes(joined).includes("shell-hinged-on-solids"));
});
