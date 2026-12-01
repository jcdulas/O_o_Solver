// Validation of the shells of the mixed hybrid formulation on flattened triangles
// (docs/mixed-hybrid-formulation-spec.md, section 4.4): triangles whose three grid points are nearly along one line
// of a curved surface, whose plane is then not the tangent plane, and thin triangles. Each case goes through the
// whole path (model file, reader, modelFromReader, run) and is compared with a closed-form or converged value that
// regular meshes of the formulation give to five digits.
//
// The meshes are those of the unit square of the parameters (s, t), mapped on the surface:
// - rows: rows of isosceles triangles, the grid points of one row at the middles of those of the next, so that every
//   triangle has an angle near 160 to 170 degrees; `along` says which parameter their long sides follow;
// - cap: 8 x 8 cells cut along a diagonal, one grid point moved to a hundredth of its distance from the middle of the
//   diagonal it faces (a triangle of 179 degrees on the surface);
// - needle: the same grid point moved along a mesh line to a hundredth of a cell from its neighbour;
// - outline: a grid point of the outline moved along it to a hundredth of a cell from its neighbour.
//
// Run: node --test wasm/test/validation/flattened-triangles.test.mjs   (Node.js 24; needs ../O_o_Model/build/wasm/dist)

import assert from "node:assert/strict";
import { MIXED, real, runModel, nodal, innerEdges, surfaceRecords, test } from "./support.mjs";

const RADIANS = Math.PI / 180;

// ---- meshes of the unit square ------------------------------------------------------------------------------------

// `rows` rows of triangles along the first parameter, each of `cells` triangles whose long sides run along the
// second; with `along` = "s" the two parameters are exchanged. Returns { points: [[s, t]] by grid point (1-based IDs
// in order), triangles: [[g1, g2, g3]] } with the triangles counter-clockwise in (s, t).
function rowsMesh(cells, rows, along = "t") {
  const points = [];
  const rowGrids = [];
  for (let j = 0; j <= rows; ++j) {
    const places = j % 2 === 0 ? Array.from({ length: cells + 1 }, (_, i) => i / cells)
      : [0, ...Array.from({ length: cells }, (_, i) => (i + 0.5) / cells), 1];
    rowGrids.push(places.map((t) => points.push(along === "t" ? [j / rows, t] : [t, j / rows])));
  }
  const triangles = [];
  for (let j = 0; j < rows; ++j) {
    const [even, odd] = j % 2 === 0 ? [rowGrids[j], rowGrids[j + 1]] : [rowGrids[j + 1], rowGrids[j]];
    for (let i = 0; i <= cells; ++i) {
      if (j % 2 === 0) {
        if (i < cells) triangles.push([even[i], odd[i + 1], even[i + 1]]);
        triangles.push([even[i], odd[i], odd[i + 1]]);
      } else {
        triangles.push([odd[i], even[i], odd[i + 1]]);
        if (i < cells) triangles.push([odd[i + 1], even[i], even[i + 1]]);
      }
    }
  }
  // exchanging the parameters turns the triangles the other way
  return { points, triangles: along === "t" ? triangles : triangles.map(([a, b, c]) => [a, c, b]) };
}

// n x n cells cut along the diagonal from their first corner; `move(points, id)` may move grid points, id(i, j)
// being the grid point at (i / n, j / n).
function cutCells(n, move = () => undefined) {
  const id = (i, j) => 1 + i * (n + 1) + j;
  const points = [];
  for (let i = 0; i <= n; ++i) for (let j = 0; j <= n; ++j) points.push([i / n, j / n]);
  move(points, id);
  const triangles = [];
  for (let i = 0; i < n; ++i)
    for (let j = 0; j < n; ++j)
      triangles.push([id(i, j), id(i + 1, j), id(i + 1, j + 1)], [id(i, j), id(i + 1, j + 1), id(i, j + 1)]);
  return { points, triangles };
}

const CELLS = 8;
const SMALL = 0.01;
const MESHES = {
  "rows along s": () => rowsMesh(2, 16, "s"),
  "rows along t": () => rowsMesh(2, 16, "t"),
  // the grid point (5, 4) next to the middle (4.5, 4.5) of the diagonal of the cell (4, 4)
  cap: () => cutCells(CELLS, (points, id) => {
    points[id(5, 4) - 1] = [(4.5 + 0.5 * SMALL) / CELLS, (4.5 - 0.5 * SMALL) / CELLS];
  }),
  // the grid point (5, 4) next to the grid point (4, 4), along s and along t
  "needle along s": () => cutCells(CELLS, (points, id) => { points[id(5, 4) - 1] = [(4 + SMALL) / CELLS, 4 / CELLS]; }),
  "needle along t": () => cutCells(CELLS, (points, id) => { points[id(4, 5) - 1] = [4 / CELLS, (4 + SMALL) / CELLS]; }),
  // the grid point (4, 0) of the side t = 0 next to the grid point (5, 0), and the same on the side s = 0
  "outline along s": () => cutCells(CELLS, (points, id) => { points[id(4, 0) - 1] = [(5 - SMALL) / CELLS, 0]; }),
  "outline along t": () => cutCells(CELLS, (points, id) => { points[id(0, 4) - 1] = [0, (5 - SMALL) / CELLS]; }),
};

// The model file of a mesh on the surface `position(s, t)`: its Node and ShellTria3 records, every inner edge
// declared smooth when `declared`, else the fold angle of the model deciding (Parameter;GeometryDeclarations;Given).
function meshRecords({ points, triangles }, position, declared) {
  const records = points.map(([s, t], g) => `Node;${g + 1};;${position(s, t).map(real).join(";")}`);
  triangles.forEach((grids, e) => records.push(`ShellTria3;${e + 1};1;${grids.join(";")}`));
  return [...records, ...(declared ? surfaceRecords({ smoothEdges: innerEdges(triangles) })
    : ["Parameter;GeometryDeclarations;Given"])];
}

const HEADER = ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
  "StaticLoadSelection;2", "DisplacementOutput;All", "[model]"];
const deck = (records) => [...HEADER, ...records].join("\n") + "\n";
const hold = (components, grid) => `SinglePointConstrList;1;${[...new Set(components)].sort().join("")};${grid}`;

// ---- the roof of Scordelis and Lo --------------------------------------------------------------------------------

// A quarter of the roof (radius 25, length 50, 40 degrees each side of the crown, thickness 0.25, E = 4.32e8, ν = 0,
// weight 90 per unit area), on diaphragms at its ends and free along its sides: s along the axis from the middle to
// the diaphragm, t along the circle from the crown to the free edge. The sag of the middle of the free edge of a
// Kirchhoff section is 0.300592 on every regular mesh of the formulation (A. C. Scordelis, K. S. Lo, Computer
// analysis of cylindrical shells, ACI Journal 61, 1964, gives 0.3086 with the shallow shell theory; R. H. MacNeal,
// R. L. Harder, A proposed standard set of problems to test finite element accuracy, 1985, 0.3024).
const ROOF_SAG = 0.300592;
const roofPoint = (s, t) => [25 * s, 25 * Math.sin(40 * RADIANS * t), 25 * Math.cos(40 * RADIANS * t)];

function roofSag(mesh, options, declared = true) {
  const records = [...meshRecords(mesh, roofPoint, declared), "ShellProp;1;1;0.25;1", "IsoMat;1;4.32e8;;0.;360.",
    "GravityLoad;2;;1.;0.;0.;-1."];
  mesh.points.forEach(([s, t], g) => {
    // the diaphragm holds the displacements in its plane; the middle section and the crown are symmetry planes
    const held = `${s === 1 ? "23" : ""}${s === 0 ? "156" : ""}${t === 0 ? "246" : ""}`;
    if (held) records.push(hold(held, g + 1));
  });
  const corner = 1 + mesh.points.findIndex(([s, t]) => s === 0 && t === 1);
  return -nodal(runModel(deck(records), options), "displacements", corner)[2];
}

// Measured: 1.0000 times that sag on every mesh (the classic shells give 0.25 to 1.17 on the same meshes).
for (const [name, mesh] of Object.entries(MESHES))
  test(`flattened triangles: the roof of Scordelis and Lo, ${name}`, () => {
    const sag = roofSag(mesh(), MIXED);
    assert.ok(Math.abs(sag / ROOF_SAG - 1) < 1e-3, `sag ${sag} against ${ROOF_SAG}`);
  });

// ---- a cylinder under internal pressure --------------------------------------------------------------------------

// A quarter of a ring of a cylinder of radius 1 and axis x between symmetry planes, under the internal pressure p:
// the radial displacement is p R² (1 − ν²) / (E t) everywhere (a membrane state: any bending is an error of the
// geometry). Radius over thickness 1000: a normal read 0.1 degree off shows as an error of several per cent.
const RING = { thickness: 0.001, young: 7.0e10, poisson: 0.3, pressure: 1.0e5 };
const ringPoint = (s, t) => [s, Math.sin(90 * RADIANS * t), Math.cos(90 * RADIANS * t)];

function ringRadialRange(mesh, declared) {
  const records = [...meshRecords(mesh, ringPoint, declared), `ShellProp;1;1;${real(RING.thickness)};1;;1`,
    `IsoMat;1;${real(RING.young)};;${real(RING.poisson)};0.`,
    `ShellPressureLoad;2;${real(RING.pressure)};1;Through;${mesh.triangles.length}`];
  mesh.points.forEach(([s, t], g) => {
    const held = `${s === 0 || s === 1 ? "156" : ""}${t === 0 ? "246" : ""}${t === 1 ? "345" : ""}`;
    if (held) records.push(hold(held, g + 1));
  });
  const run = runModel(deck(records), MIXED);
  const exact = RING.pressure * (1 - RING.poisson ** 2) / (RING.young * RING.thickness);
  const ratios = mesh.points.map(([s, t], g) => {
    const [, uy, uz] = nodal(run, "displacements", g + 1);
    const [, ny, nz] = ringPoint(s, t);
    return (uy * ny + uz * nz) / exact;
  });
  return [Math.min(...ratios), Math.max(...ratios)];
}

// Rows of triangles of 161 degrees along the circles, 11 degrees each: their planes lean by 17 degrees from the
// cylinder, one way and the other by turns. With their own planes, the fold angle deciding, the reading refused this
// mesh and took rows twice as thin as folded (radial displacements from -1.4 to 2.2 times the exact one at a radius
// over thickness of 100); rows four times as thin were refused with every edge declared smooth.
for (const [name, mesh, declared] of [
  ["rows along the circles, edges declared smooth", () => rowsMesh(8, 64, "t"), true],
  ["rows along the circles, the fold angle deciding", () => rowsMesh(8, 64, "t"), false],
  ["rows along the axis, the fold angle deciding", () => rowsMesh(8, 64, "s"), false],
  ["one triangle of 179 degrees, the fold angle deciding", MESHES.cap, false],
  // A thin triangle three elements from a corner of the outline: the quadric fitted at the grid points next to the
  // corner, which its grid points do not determine, took the weight there (radial displacements from -0.7 to 3.4
  // times the exact one with a grid point at a tenth of a cell from its neighbour).
  ["a thin triangle near a corner of the outline", () => cutCells(CELLS, (points, id) => {
    points[id(5, 4) - 1] = [(4 + 0.1) / CELLS, 4 / CELLS];
  }), true],
])
  test(`flattened triangles: a cylinder under pressure, ${name}`, () => {
    const [least, largest] = ringRadialRange(mesh(), declared);
    assert.ok(least > 0.999 && largest < 1.001, `radial displacement over the exact one: ${least} to ${largest}`);
  });
