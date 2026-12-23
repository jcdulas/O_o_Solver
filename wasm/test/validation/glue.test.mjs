// Validation of the glued contact of shells in the two element formulations, through the whole path (model file,
// reader, modelFromReader, run). Every model is synthetic.
//
// A grid point glued to a face of a shell follows the normal fibre of the shell at the point it is tied to
// (assembly/constraints/GlueConstraints): the translation of the sheet, its rotation about the axes of its plane (the
// rotations of the grid points in the ClassicFormulation) and its rotation in its plane, carried over the gap between
// the point and the face. With GlueOption 3 or 4 the rotations of the point are tied to that rotation too. In the
// MixedHybridFormulation, whose elements have unknowns along their edges, the edges between glued grid points are
// tied along their length the same way (their displacement, and with GlueOption 3 or 4 their rotation about
// themselves), and so are the interiors of the glued shells and the edges and the faces of the skin of glued solids.
//
// What is checked, 1 to 5 by the point tie (the model parameter GlueMethod = PointTie):
//   1. two plates glued face to face with a gap between their mid-surfaces follow a rigid motion (both formulations);
//   2. a strip made of two parts glued end to end by their rotations is the strip in one piece (both formulations);
//   3. a web glued on a skin by its rotations is the web meshed with the skin (both formulations);
//   4. what the glue says of the rotations it ties, and of those it cannot tie (the face of a solid);
//   5. small glued joints against their closed forms, in both formulations: a beam of two glued layers (with and
//      without a gap between them), a lap splice in bending and in tension, a web glued on a rigid skin, the first
//      frequency of a beam of two layers, a plate glued on a solid under a uniform strain, two blocks of solids
//      glued end to end;
//   6. the same joints held by an interface layer (GlueMethod = InterfaceLayer), against the same
//      closed forms, and the rigid motion of 1;
//   7. two plates of coarse and fine cells glued face to face, on their first frequency against the plate in one piece:
//      what the point tie loses between its points and the layer does not;
//   8. blocks of solids whose glued faces have curved mesh lines keep their six rigid body modes.
//
// A case that a formulation does not hold within its criterion keeps the criterion and is marked "todo" with what is
// measured.
//
// Run: node --test wasm/test/validation/glue.test.mjs   (Node.js 24; needs ../O_o_Model/build/wasm/dist)

import assert from "node:assert/strict";
import { CLASSIC, MIXED, nodal, prepared, real, runModel, surfaceRecords, test } from "./support.mjs";

const FORMULATIONS = [{ name: "ClassicFormulation", options: CLASSIC }, { name: "MixedHybridFormulation",
  options: MIXED }];
const ALUMINIUM = { young: 7.0e10, poisson: 0.3, density: 2700 };
const q = real;

const add = (a, b) => a.map((value, i) => value + b[i]);
const scale = (factor, a) => a.map((value) => factor * value);
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const norm = (a) => Math.hypot(...a);

// How the decks glue: by the point tie, or by an interface layer (byLayer). Always said, the default being that of the
// formulation.
let glueMethod = "PointTie";
function byLayer(make) {
  glueMethod = "InterfaceLayer";
  try { return make(); } finally { glueMethod = "PointTie"; }
}

// The cards of a model and the positions of its grid points.
class Deck {
  constructor() {
    this.cards = [];
    // The edges of the boxes of solids, which the model file declares sharp (pairs of grid point IDs).
    this.sharpEdges = [];
    this.positions = new Map();
  }

  node(id, position) {
    this.positions.set(id, position);
    this.cards.push(`Node;${id};;${position.map(real).join(";")}`);
    return id;
  }

  add(...fields) { this.cards.push(fields.join(";")); }

  // A plate of ShellQuad4 of nx × ny cells: the grid point (i, j) at origin + i·alongX + j·alongY (the vectors of one
  // cell), numbered after `first`, as its elements. Returns node(i, j), the elements and the grid points.
  plate({ first, nx, ny, origin, alongX, alongY, property }) {
    const node = (i, j) => first + 1 + i + (nx + 1) * j;
    for (let j = 0; j <= ny; ++j)
      for (let i = 0; i <= nx; ++i) this.node(node(i, j), add(origin, add(scale(i, alongX), scale(j, alongY))));
    const elements = [];
    for (let j = 0; j < ny; ++j)
      for (let i = 0; i < nx; ++i) {
        elements.push(first + 1 + i + nx * j);
        const corners = [node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)];
        this.add("ShellQuad4", elements.at(-1), property, ...corners);
      }
    const nodes = [];
    for (let j = 0; j <= ny; ++j) for (let i = 0; i <= nx; ++i) nodes.push(node(i, j));
    return { node, elements, nodes, nx, ny };
  }

  // A box of nx × ny × nz SolidHexa from x0 to x1 along X, `width` along Y and `height` along Z, its grid points and
  // elements numbered after `first`. Returns node(i, j, k), the elements, the grid points of the section i (face) and
  // the edges of the mesh along the twelve edges of the box (sharp). `place` moves the grid points of the box.
  box({ first, x0, x1, width, height, nx, ny, nz, property, place = (x) => x }) {
    const node = (i, j, k) => first + 1 + i + (nx + 1) * (j + (ny + 1) * k);
    for (let k = 0; k <= nz; ++k)
      for (let j = 0; j <= ny; ++j)
        for (let i = 0; i <= nx; ++i)
          this.node(node(i, j, k), place([x0 + (x1 - x0) * i / nx, width * j / ny, height * k / nz]));
    const elements = [];
    for (let k = 0; k < nz; ++k)
      for (let j = 0; j < ny; ++j)
        for (let i = 0; i < nx; ++i) {
          elements.push(first + 1 + i + nx * (j + ny * k));
          this.add("SolidHexa", elements.at(-1), property, node(i, j, k), node(i + 1, j, k), node(i + 1, j + 1, k),
            node(i, j + 1, k), node(i, j, k + 1), node(i + 1, j, k + 1), node(i + 1, j + 1, k + 1),
            node(i, j + 1, k + 1));
        }
    const sharp = [];
    for (const j of [0, ny])
      for (const k of [0, nz]) for (let i = 0; i < nx; ++i) sharp.push([node(i, j, k), node(i + 1, j, k)]);
    for (const i of [0, nx])
      for (const k of [0, nz]) for (let j = 0; j < ny; ++j) sharp.push([node(i, j, k), node(i, j + 1, k)]);
    for (const i of [0, nx])
      for (const j of [0, ny]) for (let k = 0; k < nz; ++k) sharp.push([node(i, j, k), node(i, j, k + 1)]);
    const face = (i) => {
      const ids = [];
      for (let k = 0; k <= nz; ++k) for (let j = 0; j <= ny; ++j) ids.push(node(i, j, k));
      return ids;
    };
    this.sharpEdges.push(...sharp);
    return { node, elements, face };
  }

  // The body `secondary` (its elements) glued on the body `primary` (its elements, or { property } for the skin of
  // the solids of a property), with the glue option `option` (1: the
  // translations, 3: the rotations too) and, when given, the distance within which a grid point is glued to a face
  // (the default: 2.5 % of the size of the faces).
  glue(primary, secondary, option, distance = "") {
    if (primary.property) this.add("ContactPropertyRegion", 1, primary.property);
    else this.add("ContactElemSurface", 1, ...primary);
    this.add("ContactElemSurface", 2, ...secondary);
    this.add("ContactBody", 1, "ThreeDimensional", "Deformable", 1);
    this.add("ContactBody", 2, "ThreeDimensional", "Deformable", 2);
    this.add(`ContactTable;1;;;;;;Secondary;2;${distance};;;;${option};;;;;;;;;;;;;;;;;;;;;;;;;Primary;1;1`);
    this.add("Parameter", "GlueMethod", glueMethod);
    this.isGlued = true;
  }

  // The model records, with the declarations of the geometry as a preprocessor writes them: the edges of the boxes
  // sharp (the MixedHybridFormulation reads them; the ClassicFormulation does not).
  model() {
    return prepared([...this.cards, ...surfaceRecords({ sharpEdges: this.sharpEdges })]);
  }

  // The text of a modal model of `count` modes on the supports of the set 1.
  modes(count) {
    return ["[executive]", "SolutionSequence;103", "[case]", ...(this.isGlued ? ["ContactSelection;1"] : []),
      "SubcaseStart;1", "SinglePointConstrSelection;1", "EigenMethodSelection;3", "[model]", ...this.model(),
      `LanczosEigenMethod;3;;;${count}`, ""].join("\n");
  }

  // The text of a static model of one subcase: the supports of the set 1, the loads of the set 2 (when given).
  statics(hasLoads = true) {
    return ["[executive]", "SolutionSequence;101", "[case]", "DisplacementOutput;All",
      ...(this.isGlued ? ["ContactSelection;1"] : []), "SubcaseStart;1", "SinglePointConstrSelection;1",
      ...(hasLoads ? ["StaticLoadSelection;2"] : []), "[model]", ...this.model(), ""].join("\n");
  }
}

const shellCards = (deck, properties, thickness = 0.002, poisson = ALUMINIUM.poisson) => {
  for (const property of properties) deck.add("ShellProp", property, 1, q(thickness), 1, "", 1);
  deck.add("IsoMat", 1, q(ALUMINIUM.young), "", q(poisson), q(ALUMINIUM.density));
};

// ---------------------------------------------------------------------------------------------------------------------
// 1. A rigid motion of two plates glued with a gap
//
// A plate of 0.3 × 0.2 m (3 × 2 cells) whose grid points are given the translations of a rigid motion
// u(x) = a + ω × x, and a smaller plate of 0.16 × 0.1 m (3 × 2 cells, its lines not those of the first) glued on it,
// its mid-surface 4 mm above (the sum of the half thicknesses of two sheets of 4 mm). The glued plate hangs on the
// glue alone: it must follow the motion, to the rounding of the solution (measured: 1.5e-16 and 4.5e-14). Tied by the
// translations of the face alone, a glued point 4 mm off its face missed the motion by ω times the gap (0.97 % of
// the largest translation here).

const RIGID = { translation: [1.0e-3, -2.0e-3, 3.0e-3], rotation: [0.01, -0.02, 0.015], gap: 0.004 };

for (const { name, options } of FORMULATIONS)
  test(`1. a plate glued 4 mm above another follows the rigid motion of that plate (${name})`, (t) => {
    const deck = new Deck();
    const lower = deck.plate({ first: 0, nx: 3, ny: 2, origin: [0, 0, 0], alongX: [0.1, 0, 0], alongY: [0, 0.1, 0],
      property: 1 });
    const upper = deck.plate({ first: 100, nx: 3, ny: 2, origin: [0.07, 0.04, RIGID.gap],
      alongX: [0.16 / 3, 0, 0], alongY: [0, 0.05, 0], property: 2 });
    shellCards(deck, [1, 2], 0.004);
    deck.glue(lower.elements, upper.elements, 1, q(1.5 * RIGID.gap));
    const motion = (x) => add(RIGID.translation, cross(RIGID.rotation, x));
    for (const id of lower.nodes)
      motion(deck.positions.get(id)).forEach((value, c) => deck.add("SinglePointConstr", 1, id, c + 1, q(value)));
    const run = runModel(deck.statics(false), options);
    const largest = Math.max(...upper.nodes.map((id) => norm(motion(deck.positions.get(id)))));
    let worst = 0;
    for (const id of upper.nodes) {
      const u = nodal(run, "displacements", id).slice(0, 3);
      worst = Math.max(worst, norm(u.map((value, c) => value - motion(deck.positions.get(id))[c])));
    }
    t.diagnostic(`the glued plate less the rigid motion: ${(worst / largest).toExponential(2)} of its largest ` +
      "translation");
    assert.ok(worst <= 1e-8 * largest, `${worst} for ${largest}`);
    assert.ok(run.diagnostics.some((d) => d.code === "glued-pair" && /12 grid points tied/.test(d.text)),
      JSON.stringify(run.diagnostics.map((d) => d.text)));
    // The gap is followed: nothing to warn of.
    assert.ok(!run.diagnostics.some((d) => d.code === "glue-gap-kept"), "no gap is kept");
  });

// ---------------------------------------------------------------------------------------------------------------------
// 2. A strip glued end to end
//
// A strip of 0.2 × 0.04 m, 2 mm thick, clamped at X = 0, in two parts that meet at X = 0.1: the first of 4 × 2 cells,
// the second of 4 × 3 (its grid points of the joint are not those of the first part). The second part is glued on
// the first by its rotations too (GlueOption 3): only its grid points of the joint lie on the first part, a single
// line of points. Three loads at the free end: a force across the strip (bending), two opposite forces at the
// corners (torsion), a force in its plane along Y. Against the strip in one piece of 8 × 2 cells.
//
// Tied by the translations alone, the single line of glued points is a hinge (a mechanism: no solution).

const STRIP = { length: 0.2, width: 0.04 };
const STRIP_LOADS = [{ name: "bending", forces: [[0, 0, 0.5], [0, 0, 0.5]] },
  { name: "torsion", forces: [[0, 0, 0.5], [0, 0, -0.5]] }, { name: "in its plane", forces: [[0, 5, 0], [0, 5, 0]] }];

// The displacement of the two corners of the free end under `load`, the strip in one piece or glued with `option`.
function stripCase(load, option, options) {
  const deck = new Deck();
  const half = STRIP.length / 2;
  let end;
  if (option === 0) {
    const whole = deck.plate({ first: 0, nx: 8, ny: 2, origin: [0, 0, 0], alongX: [STRIP.length / 8, 0, 0],
      alongY: [0, STRIP.width / 2, 0], property: 1 });
    deck.add("SinglePointConstrList", 1, 123456, ...[0, 1, 2].map((j) => whole.node(0, j)));
    end = [whole.node(8, 0), whole.node(8, 2)];
  } else {
    const first = deck.plate({ first: 0, nx: 4, ny: 2, origin: [0, 0, 0], alongX: [half / 4, 0, 0],
      alongY: [0, STRIP.width / 2, 0], property: 1 });
    const second = deck.plate({ first: 100, nx: 4, ny: 3, origin: [half, 0, 0], alongX: [half / 4, 0, 0],
      alongY: [0, STRIP.width / 3, 0], property: 1 });
    deck.add("SinglePointConstrList", 1, 123456, ...[0, 1, 2].map((j) => first.node(0, j)));
    deck.glue(first.elements, second.elements, option);
    end = [second.node(4, 0), second.node(4, 3)];
  }
  shellCards(deck, [1]);
  load.forces.forEach((force, k) => deck.add("PointForceLoad", 2, end[k], "", q(1), ...force.map(q)));
  const run = runModel(deck.statics(), options);
  return { run, corners: end.map((id) => nodal(run, "displacements", id).slice(0, 3)) };
}

for (const { name, options } of FORMULATIONS)
  test(`2. a strip in two parts glued end to end by their rotations is the strip in one piece (${name})`, (t) => {
    for (const load of STRIP_LOADS) {
      const [whole, glued] = [stripCase(load, 0, options), stripCase(load, 3, options)];
      const size = Math.max(...whole.corners.map(norm));
      const worst = Math.max(...whole.corners.map((u, k) => norm(u.map((value, c) => value - glued.corners[k][c]))));
      t.diagnostic(`${load.name}: the corners of the free end move by ${size.toExponential(4)}, the glued strip ` +
        `differs by ${(worst / size).toExponential(2)} of it`);
      // Measured: 9e-4 (bending), 5e-3 (torsion), 2e-3 (in its plane); 2e-5, 7e-3 and 2e-4 in the
      // MixedHybridFormulation.
      assert.ok(worst <= 0.03 * size, `${load.name}: ${worst} for ${size}`);
      assert.ok(glued.run.diagnostics.some((d) => d.code === "glued-pair" && /4 by their rotations too/.test(d.text)),
        JSON.stringify(glued.run.diagnostics.map((d) => d.text)));
      assert.ok(!glued.run.diagnostics.some((d) => d.code === "glue-rotations-not-tied"), "the rotations are tied");
    }
  });

// ---------------------------------------------------------------------------------------------------------------------
// 3. A web glued on a skin
//
// A skin of 0.2 × 0.2 m (4 × 4 cells, 2 mm), clamped along X = 0 and X = 0.2, and a web of 0.2 × 0.06 m standing on
// its middle line X = 0.1, pushed along X at its top: the web bends as a cantilever out of the skin, which it turns
// about the line of the joint. The web is meshed with the skin (its grid points of the joint are those of the skin),
// or it has its own grid points there (5 cells along the joint for the 4 of the skin) and is glued by its rotations.

function webCase(isGlued, options) {
  const deck = new Deck();
  const skin = deck.plate({ first: 0, nx: 4, ny: 4, origin: [0, 0, 0], alongX: [0.05, 0, 0], alongY: [0, 0.05, 0],
    property: 1 });
  const cells = isGlued ? 5 : 4;
  const height = 0.06;
  // The web: the grid point (i, k) at Y = 0.2·i/cells, Z = height·k/3; its first row is the joint.
  const web = (i, k) => (k === 0 && !isGlued ? skin.node(2, i) : 200 + 1 + i + (cells + 1) * k);
  const webElements = [];
  for (let k = isGlued ? 0 : 1; k <= 3; ++k)
    for (let i = 0; i <= cells; ++i) deck.node(web(i, k), [0.1, 0.2 * i / cells, height * k / 3]);
  for (let k = 0; k < 3; ++k)
    for (let i = 0; i < cells; ++i) {
      webElements.push(300 + 1 + i + cells * k);
      deck.add("ShellQuad4", webElements.at(-1), 2, web(i, k), web(i + 1, k), web(i + 1, k + 1), web(i, k + 1));
    }
  shellCards(deck, [1, 2]);
  const held = [];
  for (let j = 0; j <= 4; ++j) held.push(skin.node(0, j), skin.node(4, j));
  deck.add("SinglePointConstrList", 1, 123456, ...held);
  if (isGlued) deck.glue(skin.elements, webElements, 3);
  const top = Array.from({ length: cells + 1 }, (_, i) => web(i, 3));
  top.forEach((id, i) => deck.add("PointForceLoad", 2, id, "", q(1), q(10 / cells * (i === 0 || i === cells ? 0.5 : 1)),
    q(0), q(0)));
  const run = runModel(deck.statics(), options);
  return { run, push: top.reduce((sum, id) => sum + nodal(run, "displacements", id)[0], 0) / top.length };
}

for (const { name, options } of FORMULATIONS)
  test(`3. a web glued on a skin by its rotations is the web meshed with the skin (${name})`, (t) => {
    const [meshed, glued] = [webCase(false, options), webCase(true, options)];
    t.diagnostic(`the top of the web moves by ${meshed.push.toExponential(4)} meshed with the skin, ` +
      `${glued.push.toExponential(4)} glued (ratio ${(glued.push / meshed.push).toFixed(4)})`);
    // Measured: 1.0004; 0.9924 in the MixedHybridFormulation.
    assert.ok(Math.abs(glued.push / meshed.push - 1) <= 0.05, `${glued.push} for ${meshed.push}`);
    assert.ok(!glued.run.diagnostics.some((d) => d.code === "glue-rotations-not-tied"), "the rotations are tied");
  });

// ---------------------------------------------------------------------------------------------------------------------
// 4. What is said of the rotations
//
// A plate glued by its rotations too on the face of a solid, which has no rotation to give: the translations are
// tied (nine points on one face hold the plate) and the glue says that the rotations are not.

test("4. a plate glued by its rotations on the face of a solid has its translations tied, and is told so", () => {
  const deck = new Deck();
  const corners = [[0, 0], [0.1, 0], [0.1, 0.1], [0, 0.1]];
  [0, 0.05].forEach((z, layer) => corners.forEach(([x, y], k) => deck.node(1 + k + 4 * layer, [x, y, z])));
  deck.add("SolidHexa", 1, 3, 1, 2, 3, 4, 5, 6, 7, 8);
  deck.add("SolidProp", 3, 1);
  deck.add("SinglePointConstrList", 1, 123, 1, 2, 3, 4);
  const plate = deck.plate({ first: 100, nx: 2, ny: 2, origin: [0.02, 0.02, 0.05], alongX: [0.03, 0, 0],
    alongY: [0, 0.03, 0], property: 1 });
  shellCards(deck, [1]);
  deck.glue({ property: 3 }, plate.elements, 3);
  deck.add("PointForceLoad", 2, plate.node(1, 1), "", q(1), q(0), q(0), q(-10));
  const run = runModel(deck.statics(), CLASSIC);
  const texts = JSON.stringify(run.diagnostics.map((d) => `${d.code}: ${d.text}`));
  assert.ok(run.diagnostics.some((d) => d.code === "glued-pair" && /9 grid points tied by their translations \(0 by/
    .test(d.text)), texts);
  assert.ok(run.diagnostics.some((d) => d.code === "glue-rotations-not-tied" && /9 of the 9 tied grid points/
    .test(d.text)), texts);
});

// ---------------------------------------------------------------------------------------------------------------------
// 5. Small glued joints against their closed forms
//
// Strips of 200 × 40 mm, 2 mm thick, of a material without Poisson's ratio (ν = 0: the strips are beams), glued face
// to face on meshes whose grid points do not face each other (cells of 20 mm under cells of 16.7 × 13.3 mm). A glue
// that carries the shear between two layers one thickness apart makes one beam of them: the bending stiffness of the
// two layers together is E·b·(2t)³/12, eight times that of one layer and four times that of the two layers bending
// side by side.
//
// Each case gives the ratio of what a formulation finds to the closed form, as a diagnostic, and holds it within a
// criterion: 3 % for the deflections and the frequency on these meshes of ten cells (what the elements give on
// them, glued or not), tighter where the closed form is in the space of the elements. The "Measured" line of a case
// gives the ratios of the ClassicFormulation, then of the MixedHybridFormulation.
//
// The MixedHybridFormulation ties the grid points of the glued sheet, its edges between them and the inside of its
// elements, each point to its point of the face, with the rotation of the face read there (on an edge of the face,
// the rotation of that edge). Tied at their grid points alone, the layers of these cases slipped between them (1.28
// for the cantilever of case 2, 1.09 for the splice of case 5); with their edges carried along their chords, as
// between the grid points of a rigid element, the glued layer stayed straight on a layer that bends (0.72 for case
// 1, 0.40 for case 3); with the inside of the elements left free, cases 1, 2, 4 and 7 gave 1.0012, 1.0065, 1.0061
// and 0.9973.

const THEORY = { width: 0.04, thickness: 0.002, length: 0.2, young: ALUMINIUM.young };
THEORY.shear = THEORY.young / 2; // G with ν = 0
// The bending stiffness E·I of `layers` layers that bend as one, and the shear stiffness κ·G·A (κ = 5/6) of a
// section of `layers` layers.
const bendingStiffness = (layers) => THEORY.young * THEORY.width * (layers * THEORY.thickness) ** 3 / 12;
const shearStiffness = (layers) => (5 / 6) * THEORY.shear * THEORY.width * layers * THEORY.thickness;
const axialStiffness = THEORY.young * THEORY.width * THEORY.thickness; // E·b·t of one layer
const strip = (deck, first, { from, to, nx, ny, z, property = 1 }) => deck.plate({ first, nx, ny, origin: [from, 0, z],
  alongX: [(to - from) / nx, 0, 0], alongY: [0, THEORY.width / ny, 0], property });
const column = (plate, i) => Array.from({ length: plate.ny + 1 }, (_, j) => plate.node(i, j));
// A force `force` shared by the grid points of a line across a strip (half shares at its two ends).
const lineLoad = (deck, ids, force) => ids.forEach((id, k) => deck.add("PointForceLoad", 2, id, "", q(1),
  ...scale((k === 0 || k === ids.length - 1 ? 0.5 : 1) / (ids.length - 1), force).map(q)));
const meanOf = (run, ids, component) => ids.reduce((sum, id) => sum + nodal(run, "displacements", id)[component], 0) /
  ids.length;
const glueDistance = q(1.5 * THEORY.thickness);

// Two strips of the whole length glued one on the other, `gap` between their mid-surfaces: the lower one of 10 × 2
// cells, the upper one of 12 × 3.
function twoLayers(deck, gap) {
  const lower = strip(deck, 0, { from: 0, to: THEORY.length, nx: 10, ny: 2, z: 0 });
  const upper = strip(deck, 1000, { from: 0, to: THEORY.length, nx: 12, ny: 3, z: gap });
  shellCards(deck, [1], THEORY.thickness, 0);
  deck.glue(lower.elements, upper.elements, 1, glueDistance);
  return { lower, upper };
}

// The end deflection of the cantilever made of the two strips of twoLayers, under a unit force across at its end.
// `isUpperClamped`: the two layers are clamped; otherwise the lower one alone, and the upper one is held by the glue.
function cantileverDeflection(options, gap, isUpperClamped) {
  const deck = new Deck();
  const { lower, upper } = twoLayers(deck, gap);
  deck.add("SinglePointConstrList", 1, 123456, ...column(lower, 0), ...(isUpperClamped ? column(upper, 0) : []));
  lineLoad(deck, column(lower, 10), [0, 0, 1]);
  return meanOf(runModel(deck.statics(), options), column(lower, 10), 2);
}

// A lap splice: one strip from the clamp to x2 = 0.12 (6 × 2 cells), another from x1 = 0.08 to L = 0.2 (6 × 3
// cells), one thickness above, glued over their overlap; a unit force `force` on the end of the second.
// `isHeldInPlane`: every grid point is held across the strips and in rotation. Returns the mean translation along
// `component` of the line of grid points `readColumn` of the second strip.
function lapSplice(options, force, component, isHeldInPlane, readColumn) {
  const deck = new Deck();
  const lower = strip(deck, 0, { from: 0, to: 0.12, nx: 6, ny: 2, z: 0 });
  const upper = strip(deck, 1000, { from: 0.08, to: THEORY.length, nx: 6, ny: 3, z: THEORY.thickness });
  shellCards(deck, [1], THEORY.thickness, 0);
  deck.add("SinglePointConstrList", 1, 123456, ...column(lower, 0));
  if (isHeldInPlane)
    deck.add("SinglePointConstrList", 1, 345, ...lower.nodes.filter((id) => !column(lower, 0).includes(id)),
      ...upper.nodes);
  deck.glue(lower.elements, upper.elements, 1, glueDistance);
  lineLoad(deck, column(upper, 6), force);
  return meanOf(runModel(deck.statics(), options), column(upper, readColumn), component);
}

// Each case: its name, the closed form, the value of a formulation, and its criterion by formulation: the largest
// |value / theory − 1| (null: the formulation does not make this joint; with `todo`: the case keeps its criterion
// and is marked "todo" with what is measured).
const DEFLECTION = 0.03;
const THEORY_CASES = [
  {
    // A cantilever of two layers glued over their whole length, both clamped, loaded across at its end:
    //     δ = P·L³/(3·E·I) + P·L/(κ·G·A),   I and A those of the two layers together.
    // Measured: 1.0125, 1.0002.
    name: "1. a cantilever of two glued layers under an end force",
    theory: () => THEORY.length ** 3 / (3 * bendingStiffness(2)) + THEORY.length / shearStiffness(2),
    value: (options) => cantileverDeflection(options, THEORY.thickness, true),
    criterion: { ClassicFormulation: { limit: DEFLECTION }, MixedHybridFormulation: { limit: DEFLECTION } },
  },
  {
    // The same cantilever, the lower layer alone clamped: the upper one takes its moment from the glue over its
    // first cells (5 % allowed for that). Measured: 1.0392, 1.0032.
    name: "2. a cantilever of two glued layers, the upper one held by the glue alone",
    theory: () => THEORY.length ** 3 / (3 * bendingStiffness(2)) + THEORY.length / shearStiffness(2),
    value: (options) => cantileverDeflection(options, THEORY.thickness, false),
    criterion: { ClassicFormulation: { limit: 0.05 }, MixedHybridFormulation: { limit: 0.05 } },
  },
  {
    // The two layers glued on one mid-surface (no gap), both clamped: they bend side by side, each about its own
    // mid-surface, and the glue carries no shear:   δ = P·L³/(3·E·2·I₁) + P·L/(κ·G·A).
    // Measured: 0.9961, 1.0001.
    name: "3. a cantilever of two layers glued without a gap bends as two layers side by side",
    theory: () => THEORY.length ** 3 / (3 * 2 * bendingStiffness(1)) + THEORY.length / shearStiffness(2),
    value: (options) => cantileverDeflection(options, 0, true),
    criterion: { ClassicFormulation: { limit: 0.01 }, MixedHybridFormulation: { limit: 0.01 } },
  },
  {
    // The lap splice under a force across its end. The beam of three segments, I₂ = 8·I₁ over the overlap,
    // M = P·(L − x):
    //     δ = P/(3·E)·[(L³ − (L − x1)³)/I₁ + ((L − x1)³ − (L − x2)³)/I₂ + (L − x2)³/I₁]   (plus the shear terms).
    // Measured: 1.0222, 1.0038 (5 % allowed: the overlap is two cells long).
    name: "4. a lap splice of two strips under an end force",
    theory: () => {
      const [x1, x2, length] = [0.08, 0.12, THEORY.length];
      const [a, b, c] = [length ** 3 - (length - x1) ** 3, (length - x1) ** 3 - (length - x2) ** 3, (length - x2) ** 3];
      return (a + c) / (3 * bendingStiffness(1)) + b / (3 * bendingStiffness(2)) +
        (x1 + length - x2) / shearStiffness(1) + (x2 - x1) / shearStiffness(2);
    },
    value: (options) => lapSplice(options, [0, 0, 1], 2, false, 6),
    criterion: { ClassicFormulation: { limit: 0.05 }, MixedHybridFormulation: { limit: 0.05 } },
  },
  {
    // The same splice pulled along its length, every grid point kept in its plane: two bars in series, the overlap
    // of twice the section. The translation is read at x = 0.18, one cell before the loaded end (a force on a grid
    // point dents a sheet in its plane around the point, and the MixedHybridFormulation resolves that dent: the
    // loaded grid points move 0.045 where the bar gives 0.020 over the last cell):
    //     u(0.18) = P/(E·b·t)·(x1 + (x2 − x1)/2 + 0.18 − x2).
    // Measured: 1.0004, 1.0081 (the elements of degree four resolve the sheets at the ends of the overlap, which
    // the two bars do not have: 1 % allowed).
    name: "5. a lap splice of two strips pulled along its length",
    theory: () => (0.08 + 0.02 + 0.06) / axialStiffness,
    value: (options) => lapSplice(options, [1, 0, 0], 0, true, 5),
    criterion: { ClassicFormulation: { limit: 0.005 }, MixedHybridFormulation: { limit: 0.01 } },
  },
  {
    // A web of 60 × 60 mm standing on a skin held at every grid point, glued by its rotations and pushed across at
    // its top: the cantilever clamped at the joint,   δ = P·h³/(3·E·I) + P·h/(κ·G·A).
    // Measured: 1.0000 (the web is a strip of three cells under a constant shear force), 1.0086 (the inside of
    // the elements of the skin is not held by its grid points: 2 % allowed).
    name: "6. a web glued by its rotations on a rigid skin, pushed at its top",
    theory: () => {
      const [height, width] = [0.06, 0.06];
      return height ** 3 / (3 * THEORY.young * width * THEORY.thickness ** 3 / 12) +
        height / ((5 / 6) * THEORY.shear * width * THEORY.thickness);
    },
    value: (options) => {
      const deck = new Deck();
      const skin = deck.plate({ first: 0, nx: 2, ny: 2, origin: [0, 0, 0], alongX: [0.05, 0, 0], alongY: [0, 0.05, 0],
        property: 2 });
      const web = deck.plate({ first: 100, nx: 2, ny: 3, origin: [0.04, 0.02, 0], alongX: [0, 0.03, 0],
        alongY: [0, 0, 0.02], property: 1 });
      shellCards(deck, [1], THEORY.thickness, 0);
      // the skin 10 mm thick: holding its grid points does not hold the inside of an element of degree four
      deck.add("ShellProp", 2, 1, q(0.01), 1, "", 1);
      deck.add("SinglePointConstrList", 1, 123456, ...skin.nodes);
      deck.glue(skin.elements, web.elements, 3);
      const top = [0, 1, 2].map((i) => web.node(i, 3));
      lineLoad(deck, top, [1, 0, 0]);
      return meanOf(runModel(deck.statics(), options), top, 0);
    },
    criterion: { ClassicFormulation: { limit: 0.001 }, MixedHybridFormulation: { limit: 0.02 } },
  },
  {
    // The first frequency of a beam of two glued layers on two simple supports:
    //     f = (π/(2·L²))·√(E·I/(ρ·A)) = (π/(2·L²))·(2t)·√(E/(12·ρ)).
    // Measured: 0.9792, 0.9990.
    name: "7. the first frequency of a simply supported beam of two glued layers",
    theory: () => Math.PI / (2 * THEORY.length ** 2) * 2 * THEORY.thickness *
      Math.sqrt(THEORY.young / (12 * ALUMINIUM.density)),
    value: (options) => {
      const deck = new Deck();
      const { lower } = twoLayers(deck, THEORY.thickness);
      deck.add("SinglePointConstrList", 1, 123, ...column(lower, 0));
      deck.add("SinglePointConstrList", 1, 23, ...column(lower, 10));
      return runModel(deck.modes(3), options, "modes").eigenvalues[0].rows[0].cycles;
    },
    criterion: { ClassicFormulation: { limit: DEFLECTION }, MixedHybridFormulation: { limit: DEFLECTION } },
  },
];

for (const theoryCase of THEORY_CASES)
  for (const { name, options } of FORMULATIONS) {
    const criterion = theoryCase.criterion[name];
    if (criterion === null) continue;
    test(`5.${theoryCase.name} (${name})`, criterion.todo ? { todo: criterion.todo } : {}, (t) => {
      const [value, theory] = [theoryCase.value(options), theoryCase.theory()];
      t.diagnostic(`${value.toExponential(5)} for ${theory.toExponential(5)}: ratio ${(value / theory).toFixed(4)}`);
      assert.ok(Math.abs(value / theory - 1) <= criterion.limit, `${value} for ${theory}`);
    });
  }

// A plate glued on a face of a solid whose grid points are given a uniform strain, u_x = ε·x: the face holds a
// linear field, so the plate has it too, to the rounding of the solution (measured: 2.7e-16 and 1.4e-15).
for (const { name, options } of FORMULATIONS)
  test(`5.8. a plate glued on a solid under a uniform strain has that strain (${name})`, (t) => {
    const deck = new Deck();
    const strain = 1.0e-3;
    deck.box({ first: 0, x0: 0, x1: 0.1, width: 0.1, height: 0.05, nx: 1, ny: 1, nz: 1, property: 3 });
    deck.add("SolidProp", 3, 1);
    for (let id = 1; id <= 8; ++id)
      [strain * deck.positions.get(id)[0], 0, 0].forEach((value, c) => deck.add("SinglePointConstr", 1, id, c + 1,
        q(value)));
    const plate = deck.plate({ first: 100, nx: 2, ny: 2, origin: [0.02, 0.03, 0.05], alongX: [0.03, 0, 0],
      alongY: [0, 0.025, 0], property: 1 });
    shellCards(deck, [1], THEORY.thickness, 0);
    deck.glue({ property: 3 }, plate.elements, 1);
    const run = runModel(deck.statics(false), options);
    const worst = Math.max(...plate.nodes.map((id) => {
      const u = nodal(run, "displacements", id).slice(0, 3);
      return norm([u[0] - strain * deck.positions.get(id)[0], u[1], u[2]]);
    }));
    t.diagnostic(`the glued plate less the uniform strain: ${(worst / (strain * 0.1)).toExponential(2)} of the ` +
      "largest translation");
    assert.ok(worst <= 1e-8 * strain * 0.1, `${worst}`);
  });

// Two blocks of solids of 100 × 40 × 20 mm glued end to end, clamped at one end and loaded across at the other, on
// meshes of their sections that do not face each other: the cantilever of the two blocks together,
//     δ = P·L³/(3·E·I) + P·L/(κ·G·A).
// The glued block has the finer section twice, then the coarser one. Measured: 0.9952, 0.9958 and 1.0066 in the
// ClassicFormulation; 1.0024, 1.0012 and 1.0027 in the MixedHybridFormulation (1.17, 1.08 and 1.31 with the edges and
// the faces of the glued block following their grid points alone).
const BLOCKS = { length: 0.2, width: 0.04, height: 0.02 };
for (const [primarySection, gluedSection] of [[[1, 2], [2, 2]], [[2, 2], [3, 3]], [[3, 3], [2, 2]]])
  for (const { name, options } of FORMULATIONS)
    test(`5.9. two blocks of solids glued end to end bend as one beam, sections of ${primarySection.join(" × ")} ` +
      `and ${gluedSection.join(" × ")} cells (${name})`, (t) => {
      const { length, width, height } = BLOCKS;
      const deck = new Deck();
      deck.add("SolidProp", 3, 1);
      deck.add("SolidProp", 4, 1);
      deck.add("IsoMat", 1, q(ALUMINIUM.young), "", q(0), q(ALUMINIUM.density));
      const first = deck.box({ first: 0, x0: 0, x1: length / 2, width, height, nx: 4, ny: primarySection[0],
        nz: primarySection[1], property: 3 });
      const second = deck.box({ first: 10000, x0: length / 2, x1: length, width, height, nx: 4, ny: gluedSection[0],
        nz: gluedSection[1], property: 4 });
      deck.add("SinglePointConstrList", 1, 123, ...first.face(0));
      deck.glue({ property: 3 }, second.elements, 1);
      const end = second.face(4);
      end.forEach((id) => deck.add("PointForceLoad", 2, id, "", q(1), q(0), q(0), q(1 / end.length)));
      const run = runModel(deck.statics(), options);
      const theory = length ** 3 / (3 * ALUMINIUM.young * width * height ** 3 / 12) +
        length / ((5 / 6) * (ALUMINIUM.young / 2) * width * height);
      const value = meanOf(run, end, 2);
      t.diagnostic(`${value.toExponential(5)} for ${theory.toExponential(5)}: ratio ${(value / theory).toFixed(4)}`);
      assert.ok(Math.abs(value / theory - 1) <= 0.01, `${value} for ${theory}`);
    });

// ---------------------------------------------------------------------------------------------------------------------
// 6. The joints of section 5 held by an interface layer
//
// The layer (elements/glue/GlueLayerElement) is stiff but elastic, and holds the two surfaces over their common area:
// the same closed forms, within the same criteria but for two cases. GlueOption has no part in it: a web is held over
// the section of its edge.
//   - Case 2, the lower layer alone clamped: the closed form is that of the two layers clamped, which the point tie
//     nearly gives (the glued points beside the clamp hold the upper layer as the clamp would). Half of the root is
//     free: solids of degree four over the two layers (10 × 4 and 14 × 6 cells along and through them, refined at the
//     root) give 1.942e-4 and 1.944e-4 where both clamped they give the closed form, 1.786e-4. The layer is held
//     against the solids. Measured: 1.0040 and 1.0241 of it.
//   - Case 6: the web moves by the compliance of the layer under its edge too (1.0050 and 1.0054).

const HALF_CLAMPED_DEFLECTION = 1.944e-4;
const LAYER_CASES = {
  2: { theory: HALF_CLAMPED_DEFLECTION, limit: DEFLECTION },
  6: { limit: 0.01 },
};

for (const theoryCase of THEORY_CASES)
  for (const { name, options } of FORMULATIONS)
    test(`6.${theoryCase.name}, by an interface layer (${name})`, (t) => {
      const own = LAYER_CASES[theoryCase.name[0]];
      const [value, theory] = [byLayer(() => theoryCase.value(options)), own?.theory ?? theoryCase.theory()];
      const limit = own?.limit ?? theoryCase.criterion[name].limit;
      t.diagnostic(`${value.toExponential(5)} for ${theory.toExponential(5)}: ratio ${(value / theory).toFixed(4)}`);
      assert.ok(Math.abs(value / theory - 1) <= limit, `${value} for ${theory}`);
    });

// ---------------------------------------------------------------------------------------------------------------------
// 7. Meshes of different cells
//
// Two free plates of 100 × 80 × 1 mm glued face to face, 12 × 10 cells under 6 × 5, against the plate of 2 mm in one
// piece of 24 × 20 cells: their first bending frequency. The point tie holds the fine plate at the coarse grid points
// only; the layer holds it over its area, whichever plate is named first.

// The frequencies (Hz) of a deck without supports: the largest of its six rigid body modes, and the first other one.
function freeModes(deck, options) {
  const text = deck.modes(7).replace("SinglePointConstrSelection;1\n", "");
  const cycles = runModel(text, options, "modes").eigenvalues[0].rows
    .map((row) => Math.sqrt(Math.abs(row.eigenvalue)) / (2 * Math.PI));
  return { largestRigid: Math.max(...cycles.slice(0, 6)), first: cycles[6] };
}

function platesFrequency(options, { isWhole = false, isSwapped = false } = {}) {
  const deck = new Deck();
  const plate = (first, nx, ny, z) => deck.plate({ first, nx, ny, origin: [0, 0, z], alongX: [0.1 / nx, 0, 0],
    alongY: [0, 0.08 / ny, 0], property: 1 });
  shellCards(deck, [1], isWhole ? 0.002 : 0.001);
  if (isWhole) plate(0, 24, 20, 0);
  else {
    const bodies = [plate(0, 12, 10, 0).elements, plate(1000, 6, 5, 0.001).elements];
    if (isSwapped) bodies.reverse();
    deck.glue(...bodies, 1, q(0.00105));
  }
  const { largestRigid, first } = freeModes(deck, options);
  assert.ok(largestRigid <= 1e-3 * first, `six rigid body modes, the largest at ${largestRigid} Hz`);
  return first;
}

for (const { name, options } of FORMULATIONS)
  test(`7. a coarse plate glued on a fine one by an interface layer bends as one plate (${name})`, (t) => {
    const whole = platesFrequency(options, { isWhole: true });
    const tied = platesFrequency(options) / whole;
    const held = byLayer(() => platesFrequency(options)) / whole;
    const swapped = byLayer(() => platesFrequency(options, { isSwapped: true })) / whole;
    t.diagnostic(`first frequency over that of the plate in one piece: point tie ${tied.toFixed(4)}, interface layer ` +
      `${held.toFixed(4)}, ${swapped.toFixed(4)} with the two bodies exchanged`);
    assert.ok(Math.abs(held - 1) <= 0.05, `${held}`);
    assert.ok(Math.abs(swapped / held - 1) <= 1e-6, `${swapped} for ${held}`);
  });

// ---------------------------------------------------------------------------------------------------------------------
// 8. Solids whose glued faces have curved mesh lines
//
// The MixedHybridFormulation bends the lines of a mesh between its grid points where the surface or the lines turn, and
// a point of a facet of the model file is then another point of the element. The glue takes the point of the element's
// own face closest to it (elements/mixedHybrid/solid/FaceClosestPoint): read at the shape functions of the facet, the
// glue resisted three of the six rigid motions of the two joints below (817 and 26 Hz), without a word.
//   - two blocks end to end whose joint is flat, the mesh lines of the second kinked in it;
//   - two half rings one in the other, glued on their common cylinder, of the same cells.

const CURVED_JOINTS = [
  { name: "a flat joint with kinked mesh lines", deck: () => {
    const deck = new Deck();
    const [length, width, height, kink] = [0.1, 0.04, 0.02, 0.003];
    const first = deck.box({ first: 0, x0: 0, x1: length, width, height, nx: 1, ny: 3, nz: 2, property: 3 });
    deck.box({ first: 1000, x0: length, x1: 2 * length, width, height, nx: 1, ny: 3, nz: 2, property: 4,
      place: ([x, y, z]) => {
        const across = Math.sin(Math.PI * z / height);
        return [x, y + kink * Math.sin(Math.PI * y / width) * across,
          z + 0.6 * kink * Math.sin(2 * Math.PI * y / width) * across];
      } });
    deck.glue({ property: 4 }, first.elements, 1, q(1e-4));
    return { deck };
  } },
  { name: "two half rings one in the other", deck: () => {
    const deck = new Deck();
    const place = ([x, y, z]) => [x, (0.05 + z) * Math.sin(y / 0.04), (0.05 + z) * Math.cos(y / 0.04)];
    const ring = (first, property, bottom) => deck.box({ first, x0: 0, x1: 0.06, width: 0.04, height: 0.01, nx: 2,
      ny: 4, nz: 1, property, place: ([x, y, z]) => place([x, y, z + bottom]) });
    ring(0, 3, 0);
    const outer = ring(1000, 4, 0.01);
    deck.glue({ property: 3 }, outer.elements, 1, q(1e-3));
    return { deck };
  } },
];

for (const joint of CURVED_JOINTS)
  for (const { name, options } of FORMULATIONS)
    for (const [method, make] of [["the point tie", (f) => f()], ["an interface layer", byLayer]])
      test(`8. ${joint.name}: six rigid body modes by ${method} (${name})`, (t) => {
        const { deck } = make(joint.deck);
        for (const property of [3, 4]) deck.add("SolidProp", property, 1);
        deck.add("IsoMat", 1, q(ALUMINIUM.young), "", q(ALUMINIUM.poisson), q(ALUMINIUM.density));
        const { largestRigid, first } = freeModes(deck, options);
        t.diagnostic(`rigid body modes up to ${largestRigid.toExponential(2)} Hz, the next mode at ` +
          `${first.toFixed(1)} Hz`);
        assert.ok(largestRigid <= 1e-4 * first, `${largestRigid} for ${first}`);
      });
