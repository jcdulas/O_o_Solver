// The solids with some of their mid-side grid points, which join a mesh of linear solids to one of quadratic solids: a
// bar of two elements pulled at its end has the uniform stress of Hooke's law whatever mid-side points are given, and a
// side without its point stays straight.

import assert from "node:assert/strict";
import { test } from "../helpers/register.mjs";
import { solver } from "../helpers/runtime.mjs";
import { real, withModel } from "../helpers/static-models.mjs";

const E = 200000, NU = 0.3, STRESS = 100;
// The corners of a block and the pairs of corners of its sides, in the order of the mid-side points of the card.
const CORNERS = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
const SHAPES = {
  SolidHexa: { corners: [[0, 1, 2, 3, 4, 5, 6, 7]],
    sides: [[0, 1], [1, 2], [2, 3], [3, 0], [0, 4], [1, 5], [2, 6], [3, 7], [4, 5], [5, 6], [6, 7], [7, 4]] },
  SolidPenta: { corners: [[0, 1, 2, 4, 5, 6], [0, 2, 3, 4, 6, 7]],
    sides: [[0, 1], [1, 2], [2, 0], [0, 3], [1, 4], [2, 5], [3, 4], [4, 5], [5, 3]] },
  SolidTetra: { corners: [[0, 1, 2, 6], [0, 2, 3, 6], [0, 3, 7, 6], [0, 7, 4, 6], [0, 4, 5, 6], [0, 5, 1, 6]],
    sides: [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]] },
};

// Two blocks along X, the plane between them inclined; the mid-side points that `isGiven` takes.
function bar(card, isGiven) {
  const ids = new Map(), bulk = [`IsoMat;1;${real(E)};;${NU}`, "SolidProp;1;1"];
  const nodeAt = (x) => {
    const key = x.join(" ");
    if (!ids.has(key)) ids.set(key, { id: ids.size + 1, x });
    return ids.get(key).id;
  };
  const place = ([x, y, z]) => [x === 1 ? 1 + 0.2 * y - 0.1 * z : x, y, z];
  const { corners, sides } = SHAPES[card];
  let element = 0, midpoints = 0;
  const pulled = [];
  for (const block of [0, 1])
    for (const shape of corners) {
      const points = shape.map((c) => place([CORNERS[c][0] + block, CORNERS[c][1], CORNERS[c][2]]));
      const middles = sides.map(([a, b]) => points[a].map((value, c) => (value + points[b][c]) / 2))
        .map((x) => { if (!isGiven(x)) return ""; ++midpoints; return nodeAt(x); });
      const nodes = points.map(nodeAt);
      bulk.push(`${card};${++element};1;${[...nodes, ...middles].join(";").replace(/;+$/, "")}`);
      const end = nodes.filter((_, i) => points[i][0] === 2);
      if (card === "SolidHexa" && end.length === 4) pulled.push(`FacePressureLoad;2;${element};${real(-STRESS)};;;;${nodes[1]};${nodes[6]}`);
      if (card === "SolidTetra" && end.length === 3)
        pulled.push(`FacePressureLoad;2;${element};${real(-STRESS)};;;;${end[0]};${nodes.find((id) => !end.includes(id))}`);
      // The face of a wedge through the sides (1, 2) and (4, 5): two opposite corners.
      if (card === "SolidPenta" && end.length === 4) pulled.push(`FacePressureLoad;2;${element};${real(-STRESS)};;;;${nodes[1]};${nodes[5]}`);
    }
  for (const { id, x } of ids.values()) {
    bulk.push(`Node;${id};;${x.map(real).join(";")}`);
    for (let c = 0; c < 3; ++c) if (x[c] === 0) bulk.push(`SinglePointConstrList;1;${c + 1};${id}`);
  }
  return { points: [...ids.values()], midpoints, text: ["[executive]", "SolutionSequence;101", "[case]",
    "SinglePointConstrSelection;1", "SubcaseStart;1", "DisplacementOutput;All", "StressOutput;All", "StaticLoadSelection;2",
    "[model]", ...bulk, ...pulled, ""].join("\n") };
}

for (const card of Object.keys(SHAPES))
  test(`a pulled bar of ${card} with some mid-side grid points`, () => {
    const all = bar(card, () => true).midpoints;
    for (const [name, isGiven] of [["the second block", (x) => x[0] > 1.25], ["its end", (x) => x[0] === 2],
      ["the first block", (x) => x[0] < 0.9], ["one side", (x) => x[0] === 2 && x[1] === 0]]) {
      const { points, midpoints, text } = bar(card, isGiven);
      assert.ok(midpoints > 0 && midpoints < all, `${name}: ${midpoints} of ${all}`);
      withModel(text, (model) => {
        const run = solver.run(model, "statics");
        const displacements = run.nodalTables.find((t) => t.kind === "displacements");
        for (const { id, x } of points) {
          const at = Array.from(displacements.ids).indexOf(id) * 6;
          [1, -NU, -NU].forEach((ratio, c) => assert.ok(
            Math.abs(displacements.values[at + c] - (ratio * STRESS * x[c]) / E) < 1e-11 * (STRESS / E) * 1e3,
            `${name}, grid point ${id}, direction ${c + 1}: ${displacements.values[at + c]}`));
        }
        const stress = run.elementTables.find((t) => t.kind === "stress"), n = stress.components.length;
        for (let row = 0; row < stress.values.length / n; ++row)
          [STRESS, 0, 0, 0, 0, 0].forEach((expected, c) => assert.ok(
            Math.abs(stress.values[row * n + c] - expected) < 1e-8 * STRESS, `${name}, stress ${stress.values[row * n + c]}`));
      });
    }
  });
