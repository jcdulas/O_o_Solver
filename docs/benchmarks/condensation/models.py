"""The model of the condensation benchmark: an assembly of panels joined by fasteners.

A square of PANELS x PANELS flat panels, each of n x n ShellQuad4 with a property of its own, separated by a gap and
joined along every shared edge by a fastener between each pair of facing grid points (six springs, one per
component). The panels of the first column are clamped along their outer edge. One load case per panel: a
transverse force at its centre. The displacements are asked either on one panel (the last) or on every grid point.

Example: python models.py 20 one-panel assembly.oos
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

PANELS = 6            # panels along each side of the assembly
SIDE = 1.0            # the side of a panel
GAP = 0.02            # the gap a fastener spans
THICKNESS = 0.004
YOUNG = 7.0e10
POISSON = 0.3
TRANSLATION_STIFFNESS = 1.0e8  # of a fastener, along each axis
ROTATION_STIFFNESS = 1.0e5     # of a fastener, about each axis
FORCE = 100.0
OUTPUT_SET = 1
SCENARIOS = ("one-panel", "everywhere")


@dataclass(frozen=True)
class Assembly:
    """The deck of an assembly and what a reader of its results needs."""

    text: str
    dofs: int               # six per grid point
    elements: int
    fasteners: int
    cases: int
    output_nodes: list[int]  # the grid points of the last panel, by increasing ID


def node_id(panel: int, i: int, j: int, n: int) -> int:
    return panel * (n + 1) ** 2 + i * (n + 1) + j + 1


def assembly(n: int, scenario: str, thickness_of: dict[int, float] | None = None) -> Assembly:
    """The assembly with panels of n x n elements. `thickness_of`: the thickness of some panels, by panel index (the
    others THICKNESS): the design change of a reanalysis."""
    if scenario not in SCENARIOS:
        raise ValueError(f"unknown scenario {scenario!r}: expected one of {SCENARIOS}")
    thickness_of = thickness_of or {}
    pitch = SIDE + GAP
    nodes, elements, properties, springs, supports, loads = [], [], [], [], [], []
    element = 1
    for a in range(PANELS):
        for b in range(PANELS):
            panel = a * PANELS + b
            for i in range(n + 1):
                for j in range(n + 1):
                    x, y = a * pitch + SIDE * i / n, b * pitch + SIDE * j / n
                    nodes.append(f"Node;{node_id(panel, i, j, n)};;{x:.6f};{y:.6f};0.")
            for i in range(n):
                for j in range(n):
                    corners = (node_id(panel, i, j, n), node_id(panel, i + 1, j, n), node_id(panel, i + 1, j + 1, n),
                               node_id(panel, i, j + 1, n))
                    elements.append(f"ShellQuad4;{element};{panel + 1};" + ";".join(map(str, corners)))
                    element += 1
            properties.append(f"ShellProp;{panel + 1};1;{thickness_of.get(panel, THICKNESS)};1;;1")
            if a == 0:
                supports += [f"SinglePointConstrList;1;123456;{node_id(panel, 0, j, n)}" for j in range(n + 1)]
            loads.append(f"PointForceLoad;{100 + panel};{node_id(panel, n // 2, n // 2, n)};;{FORCE};0.;0.;1.")
    # The fasteners: between the facing grid points of two panels side by side, along x then along y.
    spring = 1
    pairs = []
    for a in range(PANELS):
        for b in range(PANELS):
            panel = a * PANELS + b
            if a + 1 < PANELS:
                pairs += [(node_id(panel, n, j, n), node_id(panel + PANELS, 0, j, n)) for j in range(n + 1)]
            if b + 1 < PANELS:
                pairs += [(node_id(panel, i, n, n), node_id(panel + 1, i, 0, n)) for i in range(n + 1)]
    for first, second in pairs:
        for component in range(1, 7):
            stiffness = TRANSLATION_STIFFNESS if component <= 3 else ROTATION_STIFFNESS
            springs.append(f"SpringDofInline;{element + spring};{stiffness};{first};{component};{second};{component}")
            spring += 1
    last = PANELS * PANELS - 1
    output_nodes = [node_id(last, i, j, n) for i in range(n + 1) for j in range(n + 1)]
    control = ["SinglePointConstrSelection;1"]
    if scenario == "one-panel":
        control += [f"SetDefinition;{OUTPUT_SET};" + ";".join(map(str, output_nodes)),
                    f"DisplacementOutput;{OUTPUT_SET}"]
    else:
        control.append("DisplacementOutput;All")
    for panel in range(PANELS * PANELS):
        control += [f"SubcaseStart;{panel + 1}", f"StaticLoadSelection;{100 + panel}"]
    lines = ["[executive]", "SolutionSequence;101", "[case]", *control, "[model]", *nodes, *elements, *properties,
             f"IsoMat;1;{YOUNG};;{POISSON};2700.", *springs, *supports, *loads, "Parameter;AutoSingularityConstr;Yes",
             ""]
    return Assembly("\n".join(lines), 6 * len(nodes), len(elements), len(pairs), PANELS * PANELS, output_nodes)


if __name__ == "__main__":
    made = assembly(int(sys.argv[1]), sys.argv[2])
    Path(sys.argv[3]).write_text(made.text)
    print(f"{made.dofs} DOF, {made.elements} elements, {made.fasteners} fasteners, {made.cases} load cases")
