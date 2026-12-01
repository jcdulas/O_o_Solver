"""The normals of a known surface given to the shells of MixedHybridFormulation.

A patch of a torus, clamped on its outline under a pressure, is meshed three times: irregular quadrilaterals computed
with the normals read from the mesh, the same mesh with the normal of the torus given at each grid point, and a
regular mesh twice as fine as the reference. The grid points of the irregular mesh are moved in the parameters of the
surface, so that they stay on it: the mesh is distorted, the geometry is not.

The recipe for another surface: write its point x(a, b), take its normal as the cross product of the two partial
derivatives of x at the parameters of each grid point (or as the gradient of its implicit equation there), and give
it with the ID of the grid point. Its length and its sense play no part. It must come from the surface: the mean of
the normals of the elements around a grid point is farther from the surface than what the solver reads.
"""
import math
import warnings

import numpy as np

from oo_model import create_model
from oo_solver import SolverWarning, model_from_reader

QUARTER_TURN = 0.5 * math.pi
MAJOR_RADIUS, MINOR_RADIUS = 3.0, 1.0
THICKNESS, YOUNG, POISSON, PRESSURE = 0.01, 7.0e10, 0.3, 1.0e5
# How far the grid points inside the irregular mesh are moved in each parameter, in cells.
DISTORTION = 0.3
CELLS, REFERENCE_CELLS = 16, 32


def angles(a, b):
    """The angle about the axis of the torus and the angle around its tube at the parameters (a, b) of the patch."""
    return QUARTER_TURN * a / 3.0, QUARTER_TURN * b


def surface_point(a, b):
    """The point of the torus at the parameters (a, b) of the unit square."""
    phi, theta = angles(a, b)
    radius = MAJOR_RADIUS + MINOR_RADIUS * math.cos(theta)
    return np.array([radius * math.cos(phi), radius * math.sin(phi), MINOR_RADIUS * math.sin(theta)])


def surface_normal(a, b):
    """The normal of the torus at (a, b): the cross product of the partial derivatives of its point."""
    phi, theta = angles(a, b)
    radius = MAJOR_RADIUS + MINOR_RADIUS * math.cos(theta)
    along_phi = np.array([-radius * math.sin(phi), radius * math.cos(phi), 0.0])
    along_theta = MINOR_RADIUS * np.array([-math.sin(theta) * math.cos(phi), -math.sin(theta) * math.sin(phi),
                                           math.cos(theta)])
    return np.cross(along_phi, along_theta)


def scatter(i, j, salt):
    """A number of [-1, 1] that depends on (i, j, salt) alone, without regularity from one grid point to the next."""
    s = math.sin(12.9898 * i + 78.233 * j + 37.719 * salt) * 43758.5453
    return 2.0 * (s - math.floor(s)) - 1.0


def patch(cells, irregular):
    """The deck of the patch in cells x cells ShellQuad4, the normals of the torus at its grid points as
    (grid point, nx, ny, nz), and the grid points read: the centre and the four quarter points."""
    def node(i, j):
        return 1 + j * (cells + 1) + i

    quarter = cells // 4
    ids, points, normals, clamped = [], [], [], []
    for j in range(cells + 1):
        for i in range(cells + 1):
            is_inner = 0 < i < cells and 0 < j < cells
            is_read = i % quarter == 0 and j % quarter == 0
            move = DISTORTION if irregular and is_inner and not is_read else 0.0
            a, b = (i + move * scatter(i, j, 1)) / cells, (j + move * scatter(i, j, 2)) / cells
            ids.append(node(i, j))
            points.append(surface_point(a, b))
            normals.append((node(i, j), *surface_normal(a, b)))
            if not is_inner:
                clamped.append(node(i, j))
    points = np.array(points)

    deck = create_model()
    deck.set_solution("LinearStatics")
    deck.set_case_control([
        {"name": "SinglePointConstrSelection", "fields": ["1"]},
        {"name": "DisplacementOutput", "fields": ["All"]},
        {"name": "SubcaseStart", "fields": ["1"]},
        {"name": "StaticLoadSelection", "fields": ["2"]},
    ])
    deck.add_card_batch("Node", {"id": np.array(ids, dtype=np.int32), "position1": points[:, 0],
                                 "position2": points[:, 1], "position3": points[:, 2]})
    for j in range(cells):
        for i in range(cells):
            deck.add_card("ShellQuad4", [1 + j * cells + i, 1, node(i, j), node(i + 1, j), node(i + 1, j + 1),
                                         node(i, j + 1)])
    deck.add_card("ShellProp", [1, 1, THICKNESS, 1, None, 1])
    deck.add_card("IsoMat", [1, YOUNG, None, POISSON])
    for grid in clamped:
        deck.add_card("SinglePointConstrList", [1, 123456, grid])
    deck.add_card("ShellPressureLoad", [2, PRESSURE, 1, "Through", cells * cells])
    deck.apply_defaults()
    problems = deck.check_references()
    if problems:
        raise ValueError(problems[0].message)
    read = [node(i * quarter, j * quarter) for i, j in ((2, 2), (1, 1), (3, 1), (3, 3), (1, 3))]
    return deck, normals, read


def solve(cells, irregular, declared):
    """The displacements of the grid points read, and the diagnostics of the run. Without the normals the geometry
    declaration is empty: the fold angle of the model decides every edge, and the normals are read from the mesh.
    The messages of the run are not shown here: they are in its diagnostics."""
    deck, normals, read = patch(cells, irregular)
    geometry = {"normals": normals} if declared else {}
    model = model_from_reader(deck, formulation="MixedHybridFormulation", formulation_geometry=geometry)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", SolverWarning)
        run = model.run("statics")
    table = next(t for t in run["nodal_tables"] if t["kind"] == "displacements")
    rows = [table["ids"].tolist().index(grid) for grid in read]
    return table["values"][rows, :3].copy(), run["diagnostics"]


def compare():
    """For the normals read from the mesh, then for the normals of the torus: the largest difference of the
    displacements read with those of the reference, over the largest displacement of the reference, and what the
    run said of its normals (the codes of its diagnostics on them)."""
    reference, _ = solve(REFERENCE_CELLS, False, True)
    scale = np.linalg.norm(reference, axis=1).max()
    results = {}
    for name, declared in (("normals read from the mesh", False), ("normals of the surface", True)):
        moved, diagnostics = solve(CELLS, True, declared)
        error = float(np.linalg.norm(moved - reference, axis=1).max() / scale)
        # what the run says of the normals it read: a note, which is a warning on a mesh coarse for its curvature
        told = ("normals-read-from-mesh", "mesh-coarse-for-curvature", "geometry-kink")
        said = sorted({d["code"] for d in diagnostics if d["code"] in told})
        results[name] = (error, said)
    return results


if __name__ == "__main__":
    for name, (error, said) in compare().items():
        print(f"{name}: {error:.2e} from the reference; the run said: {', '.join(said) or 'nothing'}")
