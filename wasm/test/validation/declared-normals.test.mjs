// Validation of the normals declared for the shells of the mixed hybrid formulation
// (docs/mixed-hybrid-formulation-spec.md, section 4.4): surfaces that the reading of the mesh does not reach, meshed
// irregularly, computed with the normals read from the mesh and with the normals of the surface declared at the grid
// points, as a preprocessor that meshed a known geometry writes them: one `ShellNormal` record for each grid point.
// Each case goes through the whole path (model file, reader, modelFromReader, run). The reference is a regular mesh
// twice as fine with declared normals. The `formulationGeometry.normals` option of the program is checked by the
// fast suite.
//
// Run: node --test wasm/test/validation/declared-normals.test.mjs   (Node.js 24; needs ../O_o_Model/build/wasm/dist)

import assert from "node:assert/strict";
import { MIXED, real, runModel, nodal, innerEdges, surfaceRecords, test } from "./support.mjs";

const QUARTER_TURN = 0.5 * Math.PI;
// A shell of thickness 0.01 on surfaces whose radii are of the order of 1, under a pressure.
const [THICKNESS, YOUNG, POISSON, PRESSURE] = [0.01, 7.0e10, 0.3, 1.0e5];
// How far the grid points inside an irregular mesh are moved in each parameter, in cells.
const DISTORTION = 0.3;
// The cells per side of the meshes compared, of the coarse ones, and of the reference.
const [CELLS, COARSE_CELLS, REFERENCE_CELLS] = [16, 8, 32];

// The surfaces: the point at the parameters (a, b) of the unit square, and the unit normal at a point of the surface.
const SURFACES = {
  // A torus of radii 3 and 1, a third of a quarter turn about its axis and a quarter turn of its tube; its axis is at
  // x = -3 so that the patch is near the origin.
  torus: {
    point(a, b) {
      const [phi, theta] = [QUARTER_TURN * a / 3, QUARTER_TURN * b];
      const r = 3 + Math.cos(theta);
      return [r * Math.cos(phi) - 3, r * Math.sin(phi), Math.sin(theta)];
    },
    normal([x, y, z]) {
      const rho = Math.hypot(x + 3, y);
      return unit([(x + 3) * (1 - 3 / rho), y * (1 - 3 / rho), z]);
    },
  },
  // A doubly sinusoidal surface over a square of a quarter of its period: its curvatures change sign across it.
  wave: {
    point(a, b) {
      const [x, y] = [QUARTER_TURN * a, QUARTER_TURN * b];
      return [x, y, 0.3 * Math.sin(x) * Math.sin(y)];
    },
    normal: ([x, y]) => unit([-0.3 * Math.cos(x) * Math.sin(y), -0.3 * Math.sin(x) * Math.cos(y), 1]),
  },
};

function unit(v) {
  const length = Math.hypot(...v);
  return v.map((c) => c / length);
}

// A number of [-1, 1] that depends on (i, j, salt) alone, without any regularity from one grid point to the next.
function scatter(i, j, salt) {
  const s = Math.sin(12.9898 * i + 78.233 * j + 37.719 * salt) * 43758.5453;
  return 2 * (s - Math.floor(s)) - 1;
}

// The model file of a patch of `surface` clamped on its outline under the pressure, in n x n cells of quadrilaterals
// or of triangles, its inner grid points moved on the surface by up to DISTORTION of a cell when `irregular` (but
// those of the probes); the inner edges are declared smooth. Returns the text, the records of the normals of the
// surface at the grid points, and the probes: the grid points at the centre and at the four quarter points.
function patch(surface, shape, n, irregular) {
  const node = (i, j) => 1 + j * (n + 1) + i;
  const quarter = n / 4;
  const lines = ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    "StaticLoadSelection;2", "DisplacementOutput;All", "[model]"];
  const normals = [];
  for (let j = 0; j <= n; ++j)
    for (let i = 0; i <= n; ++i) {
      const isInner = i > 0 && i < n && j > 0 && j < n;
      const isProbe = i % quarter === 0 && j % quarter === 0;
      const move = irregular && isInner && !isProbe ? DISTORTION : 0;
      const x = SURFACES[surface].point((i + move * scatter(i, j, 1)) / n, (j + move * scatter(i, j, 2)) / n);
      lines.push(`Node;${node(i, j)};;${x.map(real).join(";")}`);
      normals.push(`ShellNormal;${node(i, j)};;${SURFACES[surface].normal(x).map(real).join(";")}`);
      if (!isInner) lines.push(`SinglePointConstrList;1;123456;${node(i, j)}`);
    }
  const elements = [];
  for (let j = 0; j < n; ++j)
    for (let i = 0; i < n; ++i) {
      const q = [node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)];
      if (shape === "ShellTria3") elements.push([q[0], q[1], q[2]], [q[0], q[2], q[3]]);
      else elements.push(q);
    }
  elements.forEach((grids, e) => lines.push(`${shape};${e + 1};1;${grids.join(";")}`));
  lines.push(...surfaceRecords({ smoothEdges: innerEdges(elements) }), `ShellProp;1;1;${real(THICKNESS)};1;;1`,
    `IsoMat;1;${real(YOUNG)};;${real(POISSON)};0.`,
    `ShellPressureLoad;2;${real(PRESSURE)};1;Through;${elements.length}`);
  const probes = [[2, 2], [1, 1], [3, 1], [3, 3], [1, 3]].map(([i, j]) => node(i * quarter, j * quarter));
  return { text: lines.join("\n") + "\n", normals: normals.join("\n") + "\n", probes };
}

// The displacements of the probes of a patch, with the normals of the surface declared or read from the mesh.
function probeDisplacements(surface, shape, n, irregular, declared) {
  const { text, normals, probes } = patch(surface, shape, n, irregular);
  const run = runModel(declared ? text + normals : text, MIXED);
  return probes.map((id) => nodal(run, "displacements", id).slice(0, 3));
}

// The largest difference of the displacements of the probes, over the largest displacement of the reference.
function difference(values, reference) {
  const scale = Math.max(...reference.map((u) => Math.hypot(...u)));
  return Math.max(...values.map((u, k) => Math.hypot(...u.map((c, d) => c - reference[k][d])))) / scale;
}

// What the declared normals are asked on the irregular meshes of CELLS cells per side: the displacements within this
// of the reference, and at least this many times nearer than with the normals read from the mesh. The meshes of
// COARSE_CELLS cells per side are recorded: the declared normals must do no harm there.
const DECLARED_CRITERION = 5e-4;
const LEAST_GAIN = 5;

// The displacements of the probes of the reference of a surface, computed once.
const references = new Map();
function referenceOf(surface) {
  if (!references.has(surface))
    references.set(surface, probeDisplacements(surface, "ShellQuad4", REFERENCE_CELLS, false, true));
  return references.get(surface);
}

// The errors the documentation gives, to the three digits this test writes: with the normals read from the mesh and
// with the declared normals. They are quoted by docs/comparing-solvers.md (curved shells), docs/getting-started.md,
// section 4.4 of docs/mixed-hybrid-formulation-spec.md, docs/examples/declared_normals.py and python/tests/smoke.py
// (the first row, through the Python interface): a change that moves one gives them the new value.
const DOCUMENTED = {
  "torus ShellQuad4 16 irregular": ["9.33e-3", "2.70e-4"],
  "torus ShellQuad4 8 irregular": ["1.05e-1", "3.34e-3"],
  "torus ShellQuad4 16 regular": ["1.02e-6", "1.02e-6"],
  "torus ShellTria3 16 irregular": ["5.37e-3", "2.90e-4"],
  "torus ShellTria3 8 irregular": ["8.23e-2", "3.53e-3"],
  "torus ShellTria3 16 regular": ["1.94e-4", "2.38e-5"],
  "wave ShellQuad4 16 irregular": ["7.46e-4", "7.60e-5"],
  "wave ShellQuad4 8 irregular": ["4.52e-3", "1.11e-3"],
  "wave ShellQuad4 16 regular": ["6.43e-4", "1.48e-5"],
  "wave ShellTria3 16 irregular": ["2.33e-3", "4.30e-5"],
  "wave ShellTria3 8 irregular": ["1.87e-2", "6.68e-4"],
  "wave ShellTria3 16 regular": ["5.44e-4", "4.67e-6"],
};

// The errors of the displacements of a patch with the normals read from the mesh and with the declared normals,
// written in the output of the test and checked against those the documentation gives.
function errorsOf(t, surface, shape, n, irregular) {
  const reference = referenceOf(surface);
  const fromMesh = difference(probeDisplacements(surface, shape, n, irregular, false), reference);
  const declared = difference(probeDisplacements(surface, shape, n, irregular, true), reference);
  const written = [fromMesh.toExponential(2), declared.toExponential(2)];
  t.diagnostic(`     displacements: ${written[0]} with the normals read from the mesh, ` +
    `${written[1]} with the declared normals`);
  const key = `${surface} ${shape} ${n} ${irregular ? "irregular" : "regular"}`;
  assert.deepEqual(written, DOCUMENTED[key], `the errors of ${key} that the documentation gives`);
  return { fromMesh, declared };
}

for (const surface of Object.keys(SURFACES)) {
  for (const shape of ["ShellQuad4", "ShellTria3"]) {
    const mesh = (n, kind) => `patch of a ${surface} under pressure, ${n} x ${n} ${kind} ${shape}`;
    test(`${mesh(CELLS, "irregular")}: the declared normals against the normals read`, (t) => {
      const { fromMesh, declared } = errorsOf(t, surface, shape, CELLS, true);
      assert.ok(declared <= DECLARED_CRITERION, `declared normals: ${declared} (criterion ${DECLARED_CRITERION})`);
      assert.ok(declared * LEAST_GAIN <= fromMesh, `gain: ${fromMesh} to ${declared}`);
    });
    test(`${mesh(COARSE_CELLS, "irregular")}: the declared normals do no harm`, (t) => {
      const { fromMesh, declared } = errorsOf(t, surface, shape, COARSE_CELLS, true);
      assert.ok(declared <= fromMesh, `declared normals: ${declared}, read: ${fromMesh}`);
    });
    test(`${mesh(CELLS, "regular")}: the declared normals do no harm`, (t) => {
      const { fromMesh, declared } = errorsOf(t, surface, shape, CELLS, false);
      assert.ok(declared <= Math.max(fromMesh, 1e-4), `declared normals: ${declared}, read: ${fromMesh}`);
    });
  }
}
