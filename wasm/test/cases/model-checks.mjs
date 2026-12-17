// Models whose results would look computed and be wrong, or that were refused for no reason of theirs:
// - a material that stores no energy, or a negative one, is refused; a Poisson's ratio above 0.5 is told;
// - a force that the automatic constraint of singular components takes is told, and so are weak translations it holds;
// - the six components of one grid point hold a plate of MixedHybridFormulation under moments as under forces;
// - moments at both grid points of outline edges are read there as a bending moment along them;
// - isostatic supports hold their grid points and not the edges between them, in MixedHybridFormulation;
// - re-entrant corners are refused; warped shells, coincident shells and impossible sections are told.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { oor, solver } from "../helpers/runtime.mjs";
import { displacement, real } from "../helpers/static-models.mjs";

const YOUNG = 2e11, NU = 0.3;
// The deflections of a thin plate held at one grid point keep some seven digits.
const close = (actual, expected, message) =>
  assert.ok(Math.abs(actual - expected) < 1e-6, `${message}: ${actual} expected ${expected}`);

function deck(records, { solution = 101, control = [] } = {}) {
  return ["[executive]", `SolutionSequence;${solution}`, "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
    ...(solution === 101 ? ["StaticLoadSelection;2"] : []), "DisplacementOutput;All", ...control, "[model]",
    ...records, ""].join("\n");
}
function run(text, { analysis = "statics", formulation, condensation } = {}) {
  oor.writeFile("/work/checks.oos", text);
  const model = oor.readModel("/work/checks.oos", { strict: true });
  let snapshot;
  try {
    snapshot = solver.modelFromReader(oor, model,
      { ...(formulation ? { elementFormulation: formulation, formulationGeometry: {} } : {}),
        ...(condensation ? { condensation: { units: "automatic", maxUnitBytes: 200000 } } : {}) });
    return solver.run(snapshot, analysis, condensation ? { condensation: { units: "all" } } : {});
  } finally { snapshot?.delete(); model.delete(); }
}
const MIXED = { formulation: "MixedHybridFormulation" };
const codes = (result) => result.diagnostics.map((d) => d.code);
const isoMat = (young = YOUNG, nu = NU, shear = "") => `IsoMat;1;${real(young)};${shear};${real(nu)}`;

// A cantilever of one element along X under a unit force across its tip.
const SECTION = [1e-2, 1e-5, 1e-5, 1e-5];
const bar = ({ material = isoMat(), section = SECTION, extra = [], card = "Bar2", property = "BarProp" } = {}) => [
  "Node;1;;0.;0.;0.", "Node;2;;1.;0.;0.", `${card};1;1;1;2;0.;;1.;0.`, `${property};1;1;${section.map(real).join(";")}`,
  material, "SinglePointConstrList;1;123456;1", ...extra];
const TIP_FORCE = "PointForceLoad;2;2;;1.;0.;1.;0.";

// A square of one shell, held along x = 0, under two forces across it.
const SQUARE = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]];
const square = ({ corners = SQUARE, material = isoMat(), extra = [] } = {}) => [
  ...corners.map((x, i) => `Node;${i + 1};;${x.map(real).join(";")}`), "ShellQuad4;1;1;1;2;3;4",
  "ShellProp;1;1;0.1;1;;1", material, "SinglePointConstrList;1;123456;1", "SinglePointConstrList;1;123456;4",
  "PointForceLoad;2;2;;1.;0.;0.;1.", "PointForceLoad;2;3;;1.;0.;0.;1.", ...extra];

for (const [name, records] of [["ShellQuad4", square], ["Bar2", (o) => [...bar(o), TIP_FORCE]]])
  test(`${name}: a material that is no stiffness is refused`, () => {
    for (const [young, nu] of [[0, NU], [-YOUNG, NU], [YOUNG, -1.2], [YOUNG, -1]])
      assert.throws(() => run(deck(records({ material: isoMat(young, nu) }))), /IsoMat 1/, `E ${young}, nu ${nu}`);
  });

test("a Poisson's ratio that a plane stress cannot take is refused, one above 0.5 is told", () => {
  // E = 2e11 and G = 4e10 give a ratio of 1.5.
  assert.throws(() => run(deck(square({ material: "IsoMat;1;2.e11;4.e10" }))), /poissonRatio between -1 and 1/);
  assert.ok(codes(run(deck(square({ material: isoMat(YOUNG, 0.6) })))).includes("poisson-ratio-above-half"));
  assert.ok(!codes(run(deck(square()))).includes("poisson-ratio-above-half"));
  // A bar takes its two moduli as they are.
  const twoModuli = run(deck([...bar({ material: "IsoMat;1;2.e11;4.e10" }), TIP_FORCE]));
  assert.ok(!codes(twoModuli).includes("poisson-ratio-above-half"));
});

test("the deflection of a very slender bar held by the automatic constraint is told, and a threshold frees it", () => {
  const depth = 1e-5;
  const section = [depth ** 2, depth ** 4 / 12, depth ** 4 / 12, 0.14 * depth ** 4];
  const held = run(deck([...bar({ section }), TIP_FORCE]));
  assert.equal(displacement(held, 2, 1), 0);
  assert.ok(codes(held).includes("automatic-support-loaded"));
  assert.ok(codes(held).includes("weak-translation-held"));
  const free = run(deck([...bar({ section, extra: ["Parameter;PivotZeroThreshold;1.E-14"] }), TIP_FORCE]));
  assert.ok(Math.abs(displacement(free, 2, 1) * 3 * YOUNG * section[1] - 1) < 1e-6);
  for (const code of ["automatic-support-loaded", "weak-translation-held"]) assert.ok(!codes(free).includes(code));
});

test("a load on a component without stiffness is told, a component left alone is not", () => {
  const rod = ["Node;1;;0.;0.;0.", "Node;2;;1.;0.;0.", "Rod2;1;1;1;2", "RodProp;1;1;1.e-2", isoMat(),
    "SinglePointConstrList;1;123456;1"];
  assert.ok(!codes(run(deck([...rod, "PointForceLoad;2;2;;1.;1.;0.;0."]))).includes("automatic-support-loaded"));
  const across = run(deck([...rod, "PointForceLoad;2;2;;1.;1.;1.;0."]));
  const note = across.diagnostics.find((d) => d.code === "automatic-support-loaded");
  assert.equal(note.id, 2);
  assert.match(note.message, /component 2/);
});

test("a negative stiffness is not held as a missing one", () => {
  const rod = ["Node;1;;0.;0.;0.", "Node;2;;1.;0.;0.", "Rod2;1;1;1;2", "RodProp;1;1;1.e-2", isoMat(),
    "SinglePointConstrList;1;123456;1", "SpringDofInline;2;-1.e3;2;2", "PointForceLoad;2;2;;1.;1.;1.;0."];
  assert.throws(() => run(deck(rod)), /not positive definite/);
});

// A plate of n × m shells of unit sides, thickness 0.01, under the bending moment M per length on its sides x = 0 and
// x = 1, written as the consistent moments of their grid points; the inner grid points moved by `shift`.
const MOMENT = 100, THICKNESS = 0.01;
const CURVATURE = MOMENT / ((YOUNG * THICKNESS ** 3) / 12);
function bentPlate(n, m, supports, shift = 0, loads) {
  const id = (i, j) => 1 + i + j * (n + 1);
  const records = ["ShellProp;1;1;0.01;1;;1", isoMat(), ...supports(id, n, m)];
  for (let j = 0; j <= m; ++j)
    for (let i = 0; i <= n; ++i) {
      const inside = i > 0 && i < n && j > 0 && j < m;
      records.push(`Node;${id(i, j)};;${real(i / n + (inside ? shift : 0))};${real(j / m - (inside ? shift : 0))};0.`);
      if (i < n && j < m) records.push(`ShellQuad4;${id(i, j)};1;${id(i, j)};${id(i + 1, j)};${id(i + 1, j + 1)};${id(i, j + 1)}`);
    }
  const moment = (node, value) => `PointMomentLoad;2;${node};;${real(value)};0.;1.;0.`;
  if (loads) return [...records, ...loads(id, moment)];
  for (let j = 0; j <= m; ++j) {
    const share = (MOMENT / m) * (j === 0 || j === m ? 0.5 : 1);
    records.push(moment(id(n, j), share), moment(id(0, j), -share));
  }
  return records;
}
const atOnePoint = (id) => [`SinglePointConstrList;1;123456;${id(0, 0)}`];
const onThreePoints = (id, n, m) => [`SinglePointConstrList;1;123;${id(0, 0)}`, `SinglePointConstrList;1;23;${id(n, 0)}`,
  `SinglePointConstrList;1;3;${id(0, m)}`];

for (const options of [{}, MIXED])
  test(`${options.formulation ?? "ClassicFormulation"}: a plate held at one grid point bends under moments`, () => {
    // Free sides: the curvature M/D(1 − ν²)... of a strip, −ν times it across; w = −κ x²/2 + ν κ y²/2 from the corner.
    for (const [n, m, shift] of [[1, 1, 0], [3, 3, 0.05]]) {
      const result = run(deck(bentPlate(n, m, atOnePoint, shift)), options);
      const far = (n + 1) * (m + 1);
      close(displacement(result, far, 2) / ((-CURVATURE * (1 - NU)) / 2), 1, `deflection ${n} x ${m}`);
      close(displacement(result, far, 4) / CURVATURE, 1, `rotation ${n} x ${m}`);
      close(displacement(result, far, 3) / (NU * CURVATURE), 1, `rotation across ${n} x ${m}`);
    }
  });

test("moments along an outline are read along its edges, one alone stays at its grid point", () => {
  const along = run(deck(bentPlate(3, 3, onThreePoints, 0.05)), MIXED);
  assert.ok(codes(along).includes("moments-read-along-edges"));
  assert.ok(!codes(along).includes("point-moments-on-shells"));
  for (const [node, sign] of [[1, -1], [4, 1], [5, -1], [8, 1]])
    close((displacement(along, node, 4) * 2) / CURVATURE, sign, `rotation at grid point ${node}`);
  const alone = run(deck(bentPlate(2, 2, atOnePoint, 0, (id, moment) => [moment(id(2, 2), 1)])), MIXED);
  assert.ok(codes(alone).includes("point-moments-on-shells"));
  assert.ok(!codes(alone).includes("moments-read-along-edges"));
});

test("a shell with a re-entrant corner is refused, a warped one is told", () => {
  const moved = (corner, x) => SQUARE.map((c, i) => (i === corner ? x : c));
  for (const at of [0.3, 0.48])
    assert.throws(() => run(deck(square({ corners: moved(2, [at, at, 0]) }))), /node3 re-entrant/);
  assert.ok(!codes(run(deck(square({ corners: moved(2, [1, 1, 0.1]) })))).includes("shell-warped"));
  assert.ok(codes(run(deck(square({ corners: moved(2, [1, 1, 1]) })))).includes("shell-warped"));
});

test("coincident shells add up in ClassicFormulation, which says so", () => {
  const one = run(deck(square())), two = run(deck(square({ extra: ["ShellQuad4;2;1;2;3;4;1"] })));
  close((2 * displacement(two, 2, 2)) / displacement(one, 2, 2), 1, "twice the stiffness");
  assert.ok(codes(two).includes("shells-coincident"));
  assert.ok(!codes(one).includes("shells-coincident"));
});

// Isostatic supports of one element: six components whose reactions the loads alone give. The edges between them are
// free to bend, and the reactions act along them as the forces at the grid points do.
// A square of one ShellQuad4, or of two ShellTria3, whose grid points move in axes turned by `turn` degrees about z.
function isostatic(supports, loads, { turn = 0, triangles = false, extra = [] } = {}) {
  const c = Math.cos((turn * Math.PI) / 180), s = Math.sin((turn * Math.PI) / 180);
  return deck([`RectFrameByPoints;7;;0.;0.;0.;0.;0.;1.;${real(c)};${real(s)};0.`,
    ...SQUARE.map((x, i) => `Node;${i + 1};;${x.map(real).join(";")};${turn ? 7 : ""}`),
    ...(triangles ? ["ShellTria3;1;1;1;2;3", "ShellTria3;2;1;1;3;4"] : ["ShellQuad4;1;1;1;2;3;4"]),
    "ShellProp;1;1;0.1;1;;1", `${isoMat()};7800.`,
    ...supports.map(([components, node]) => `SinglePointConstrList;1;${components};${node}`), ...loads, ...extra],
  { control: ["SinglePointConstrForceOutput;All"] });
}
const force = (node, value, [x, y, z]) => `PointForceLoad;2;${node};;${real(value)};${real(x)};${real(y)};${real(z)}`;
const moment = (node, value, [x, y, z]) => `PointMomentLoad;2;${node};;${real(value)};${real(x)};${real(y)};${real(z)}`;
const reactions = (result) => result.nodalTables.find((t) => t.kind === "singlePointConstrForces");
// Whether the normal of a face points out of the element, whose centre is the mean of its corners.
function outward(corners, face) {
  const [a, b, c] = face.map((n) => corners[n - 1]), centre = [0, 1, 2].map((k) => corners.reduce((t, x) => t + x[k], 0) / 4);
  const [u, v, w] = [b, c, centre].map((x) => x.map((value, k) => value - a[k]));
  return (u[1] * v[2] - u[2] * v[1]) * w[0] + (u[2] * v[0] - u[0] * v[2]) * w[1] + (u[0] * v[1] - u[1] * v[0]) * w[2] < 0;
}
const FLAT = [[123, 1], [23, 2], [3, 4]], ROOT = [[123, 1], [13, 4], [3, 2]];

for (const options of [{}, { turn: 35 }, { triangles: true }]) {
  const label = JSON.stringify(options);
  test(`isostatic supports let the edges of one element bend (${label})`, () => {
    const ends = [[1, -1], [4, -1], [2, 1], [3, 1]];
    const curvature = 1 / ((YOUNG * 0.1 ** 3) / 12);
    const bent = run(isostatic(FLAT, ends.map(([node, sign]) => moment(node, sign / 2, [0, 1, 0])), options), MIXED);
    // The slopes of the two ends of the unit side are ± half its curvature, and w = 0 at the four corners.
    const c = Math.cos(((options.turn ?? 0) * Math.PI) / 180), s = Math.sin(((options.turn ?? 0) * Math.PI) / 180);
    const slopes = [displacement(bent, 3, 3), displacement(bent, 3, 4)];
    close((s * slopes[0] + c * slopes[1]) / curvature, 0.5, "slope along the bending");
    close((c * slopes[0] - s * slopes[1]) / curvature, NU / 2, "slope across it");
    assert.ok(Math.abs(displacement(bent, 3, 2)) < 1e-9 * curvature);
  });
  if (options.turn) continue;
  test(`the reactions of isostatic supports act along the edge between them (${label})`, () => {
    // Pulled by the side x = 1 and held by two corners of the side x = 0: uniform tension, F L / E A.
    const pulled = run(isostatic(ROOT, [2, 3].map((node) => force(node, 1, [1, 0, 0])), options), MIXED);
    close(displacement(pulled, 2, 0) * YOUNG * 0.05, 1, "stretch");
    close(displacement(pulled, 3, 0) * YOUNG * 0.05, 1, "stretch");
    const held = reactions(pulled);
    for (const node of [1, 4]) close(held.values[6 * held.ids.indexOf(node)], -1, `reaction of ${node}`);
    // Bent in its plane by the same side: u_x = κ x (y − 1/2), the chord of the side x = 1 moved by −κ/2.
    const turned = run(isostatic(ROOT, [force(2, -1, [1, 0, 0]), force(3, 1, [1, 0, 0])], options), MIXED);
    const bending = 1 / ((YOUNG * 0.1) / 12);
    close(displacement(turned, 3, 0) / bending, 0.5, "end section");
    close(displacement(turned, 3, 1) / bending, -0.5, "deflection in the plane");
  });
}

test("the reactions along an edge are the same on the condensed path", () => {
  // Two plates of 2 x 2 shells joined by a fine spring at two places, each condensed; the supports of the first on
  // one of its edges and a grid point beside it.
  const n = 2, id = (plate, i, j) => 100 * plate + 1 + i + (n + 1) * j, records = ["ShellProp;1;1;0.1;1;;1", `${isoMat()};7800.`];
  for (const plate of [0, 1])
    for (let j = 0; j <= n; ++j)
      for (let i = 0; i <= n; ++i) {
        records.push(`Node;${id(plate, i, j)};;${real(plate + i / n)};${real(j / n)};0.`);
        if (i < n && j < n)
          records.push(`ShellQuad4;${id(plate, i, j)};1;${id(plate, i, j)};${id(plate, i + 1, j)};${id(plate, i + 1, j + 1)};${id(plate, i, j + 1)}`);
      }
  for (let j = 0; j <= n; ++j)
    for (let c = 1; c <= 5; ++c) records.push(`SpringDofInline;${1000 + 10 * j + c};1.e9;${id(0, n, j)};${c};${id(1, 0, j)};${c}`);
  records.push(...[[123, id(0, 0, 0)], [13, id(0, 0, 1)], [3, id(0, 1, 0)]].map(([c, g]) => `SinglePointConstrList;1;${c};${g}`),
    "GravityLoad;2;;9.81;0.3;0.;-1.", force(id(1, n, n), 1e3, [1, 0.2, 1]));
  const [full, condensed] = [false, true].map((condensation) => run(deck(records), { ...MIXED, condensation }));
  assert.equal(condensed.condensation.path, "condensed");
  for (const g of [id(0, 1, 1), id(1, n, n)])
    for (const c of [0, 1, 2]) close(displacement(condensed, g, c) / displacement(full, g, c), 1, `grid point ${g}, ${c + 1}`);
});

test("each body of a model has its own isostatic supports, a load at a support goes to it", () => {
  const second = [...SQUARE.map(([x, y, z], i) => `Node;${i + 11};;${real(x + 3)};${real(y)};${real(z)}`),
    "ShellQuad4;2;1;11;12;13;14", ...FLAT.map(([c, n]) => `SinglePointConstrList;1;${c};${n + 10}`)];
  const two = run(isostatic(FLAT, [force(3, 1, [0, 0, 1]), force(13, 2, [0, 0, 1])], { extra: second }), MIXED);
  const one = run(isostatic(FLAT, [force(3, 1, [0, 0, 1])]), MIXED);
  close(displacement(two, 3, 2) / displacement(one, 3, 2), 1, "first body");
  close(displacement(two, 13, 2) / displacement(one, 3, 2), 2, "second body");
  const direct = run(isostatic(FLAT, [force(2, 1, [0, 0, 1])]), MIXED);
  assert.ok(Math.abs(displacement(direct, 3, 2)) < 1e-12 * displacement(one, 3, 2));
});

test("with a spring to the ground the supports are read along the edges, not with one between two grid points", () => {
  const slope = (extra) => displacement(run(isostatic(FLAT, [[1, -1], [4, -1], [2, 1], [3, 1]].map(([node, sign]) =>
    moment(node, sign / 2, [0, 1, 0])), { extra }), MIXED), 3, 4);
  const free = slope([]);
  assert.ok(Math.abs(slope(["SpringDofInline;9;1.e-3;3;3"]) / free - 1) > 1e-3);
  // Between two grid points at one place a spring sees no rigid motion.
  assert.ok(Math.abs(slope(["Node;9;;1.;1.;0.", "SpringDofInline;9;1.e3;3;3;9;3"]) / free - 1) < 1e-9);
});

test("isostatic supports let the faces of one solid bend, and stretch it as a whole", () => {
  const block = (cards, corners, supports, loads) => run(deck([...corners.map((x, i) =>
    `Node;${i + 1};;${x.map(real).join(";")}`), ...cards, "SolidProp;1;1", isoMat(),
  ...supports.map(([c, n]) => `SinglePointConstrList;1;${c};${n}`), ...loads]), MIXED);
  const cube = [...SQUARE, ...SQUARE.map(([x, y]) => [x, y, 1])];
  // A pressure linear in z on the sides x = 0 and x = 1, σx = −P (2z − 1): pure bending, κ = 2P/E, w = κ x (1 − x)/2.
  const P = 1e6, linear = (node, opposite) => `FacePressureLoad;2;1;${real(-P)};${real(-P)};${real(P)};${real(P)};${node};${opposite}`;
  const bent = block(["SolidHexa;1;1;1;2;3;4;5;6;7;8"], cube, FLAT, [linear(1, 8), linear(2, 7)]);
  assert.ok(Math.abs(displacement(bent, 3, 2)) < 1e-6 * P / YOUNG, `${displacement(bent, 3, 2)}`);
  // A prism pulled along its axis, held by the three corners of its base.
  const prism = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 2], [1, 0, 2], [0, 1, 2]];
  const pulled = block(["SolidPenta;1;1;1;2;3;4;5;6"], prism, [[123, 1], [23, 2], [3, 3]], [`FacePressureLoad;2;1;${real(-P)};;;;4`]);
  for (const node of [4, 5, 6]) close((displacement(pulled, node, 2) * YOUNG) / (2 * P), 1, `stretch at ${node}`);
});

test("a self-balanced pressure on one solid takes nothing of its isostatic supports", () => {
  // Every face of a tetrahedron under one pressure: the base, whose three corners are supports, included.
  const corners = [[0, 0, 0], [1.1, 0.1, 0], [0.2, 0.9, 0.1], [0.3, 0.2, 1]], P = 1e6;
  const faces = [[1, 2, 3], [1, 2, 4], [2, 3, 4], [1, 3, 4]].map((face) =>
    `PointsPressureLoad;2;${real(P)};${(outward(corners, face) ? [...face].reverse() : face).join(";")}`);
  const result = run(deck([...corners.map((x, i) => `Node;${i + 1};;${x.map(real).join(";")}`), "SolidTetra;1;1;1;2;3;4",
    "SolidProp;1;1", isoMat(), ...FLAT.map(([c, n]) => `SinglePointConstrList;1;${c};${n === 4 ? 3 : n}`), ...faces]), MIXED);
  // The strain of each edge from the first corner, whatever the body turns: −P (1 − 2ν) / E.
  for (const node of [2, 3, 4]) {
    const x = corners[node - 1], length = Math.hypot(...x);
    const strain = x.reduce((sum, value, c) => sum + value * displacement(result, node, c), 0) / length ** 2;
    close((-strain * YOUNG) / (P * (1 - 2 * NU)), 1, `shrinking of the edge to ${node}`);
  }
});

test("the gradients of one element on isostatic supports follow the reactions along its edges", () => {
  // Variables: the thickness (it moves the weight), then a corner moved in the plane (it moves the arms and the edges).
  const text = isostatic(ROOT, [force(3, 1, [0.4, 0.3, 1]), force(2, 1, [1, 0, 0]), "GravityLoad;2;;1.E-5;0.;1.;-1."], {
    extra: ["DesignVar;1;T;0.1;0.05;0.2", "DesignVar;2;X;0.;-0.3;0.3", "DesignPropRelationLinear;1;ShellProp;1;thickness;;;;1;1.",
      "DesignNodeMove;2;4;0;1.;0.3;1.;0."] });
  oor.writeFile("/work/isostatic-design.oos", text);
  const read = oor.readModel("/work/isostatic-design.oos", { strict: true });
  let problem;
  try {
    problem = solver.optimizationFromReader(oor, read, { responses: [1, 2, 3].map((attributeA) =>
      ({ id: attributeA, type: "Displacement", attributeA, targets: [3] })) }, {},
    { elementFormulation: "MixedHybridFormulation", formulationGeometry: {} });
    const x = [0.12, 0.05], point = problem.evaluate(x);
    try {
      const expected = x.map((value, v) => [1, -1].map((sign) => {
        const moved = problem.evaluate(x.map((other, k) => other + (k === v ? sign * 1e-4 : 0)));
        try { return moved.values().responses.map((r) => r.values[0]); } finally { moved.delete(); }
      })).map(([up, down]) => up.map((value, r) => (value - down[r]) / 2e-4));
      for (const method of ["direct", "adjoint"])
        point.gradients({ method }).responses.forEach((response, r) => response.values.forEach((value, v) =>
          assert.ok(Math.abs(value - expected[v][r]) < 1e-4 * Math.abs(expected[v][r]),
            `${method}, response ${r + 1}, variable ${v + 1}: ${value}, differences ${expected[v][r]}`)));
      // The second derivatives of the deflection, against differences of its gradient.
      const hessian = point.hessian({ responses: { 3: [1] } });
      x.forEach((value, v) => {
        const [up, down] = [1, -1].map((sign) => {
          const moved = problem.evaluate(x.map((other, k) => other + (k === v ? sign * 1e-3 : 0)));
          try { return moved.gradients().responses[2].values; } finally { moved.delete(); }
        });
        up.forEach((slope, k) => {
          const second = (slope - down[k]) / 2e-3, scale = Math.max(...Array.from(hessian).map(Math.abs));
          assert.ok(Math.abs(hessian[2 * v + k] - second) < 1e-3 * scale, `second derivative ${v + 1}, ${k + 1}: ` +
            `${hessian[2 * v + k]}, differences ${second}`);
        });
      });
    } finally { point.delete(); }
  } finally { problem?.delete(); read.delete(); }
});

test("a section that no shape has is told", () => {
  const told = (options) => codes(run(deck([...bar(options), TIP_FORCE]))).includes("section-beyond-bounds");
  // A disc of radius 0.1: J = I1 + I2 and A² = 2π (I1 + I2), the two bounds.
  const disc = [Math.PI * 1e-2, (Math.PI * 1e-4) / 4, (Math.PI * 1e-4) / 4, (Math.PI * 1e-4) / 2];
  assert.ok(!told({ section: disc }));
  assert.ok(told({ section: [...disc.slice(0, 3), 1.1 * disc[3]] }));
  // The thickness of a plate taken for the area: every value that follows is one field late.
  const beam = { card: "Beam2", property: "BeamProp" };
  const section = [1e-2, 8.333e-6, 8.333e-6, 0, 1.406e-5]; // a square of side 0.1
  assert.ok(!told({ ...beam, section }));
  assert.ok(told({ ...beam, section: [0.3, ...section] }));
});

test("the values of a section written one field early or late are told", () => {
  const told = (options) => {
    try {
      return run(deck([...bar(options), TIP_FORCE])).diagnostics.filter((d) => d.code.startsWith("section-"));
    } catch (error) { return [error]; }
  };
  const rectangle = (b, h) => [b * h, (b * h ** 3) / 12, (h * b ** 3) / 12, 0, (Math.max(b, h) * Math.min(b, h) ** 3 *
    (1 - (0.63 * Math.min(b, h)) / Math.max(b, h))) / 3];
  const tube = (r, t) => [2 * Math.PI * r * t, Math.PI * r ** 3 * t, Math.PI * r ** 3 * t, 0, 2 * Math.PI * r ** 3 * t];
  const beam = { card: "Beam2", property: "BeamProp", material: `${isoMat()};7800.` };
  for (const section of [rectangle(0.1, 0.1), rectangle(0.05, 0.2), rectangle(0.3, 0.01), tube(0.05, 0.003), tube(2, 0.004)])
    for (const given of [section, [...section, 780 * section[0]]]) {
      assert.deepEqual(told({ ...beam, section: given }), [], `${given}`);
      assert.ok(told({ ...beam, section: given.slice(1) }).length > 0, `${given} without its area`);
      for (const before of [0.01, 0.3, 1])
        assert.ok(told({ ...beam, section: [before, ...given] }).length > 0, `${given} after ${before}`);
    }
});
