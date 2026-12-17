"""A wing box sized under thousands of stress constraints and a buckling constraint, through two aggregates.

A box beam of shells (two skins, two spars, a rib at the end of each bay), clamped at the root under a tip load. Each
panel of each bay has its own thickness: 80 design variables. The von Mises stress of the two fibres of every skin and
spar element must stay below an allowable (thousands of response items), and the load must stay below the buckling
load of the box (its first buckling factors above 1).

Given as they are, these are thousands of constraint rows whose gradients cost one solve per design variable. Here
each family is one response of the deck, a DesignRespCombined with the function KreisselmeierSteinhauser:

- the smooth maximum of the stresses, measured in the allowable: never below the largest of them, so that one
  constraint "aggregate <= allowable" holds every stress below it;
- the smooth minimum of the first buckling factors: never above the first, and differentiable where two modes cross.

The gradient of an aggregate costs one adjoint solve, whatever the number of items it stands for. The script times
the constraint Jacobian both ways, then, when SciPy is installed, sizes the box with SLSQP: two constraint rows for
the optimizer.

Usage: python wing_box_aggregates.py [elements across the depth of a spar, 2 by default]
"""
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

from oo_model import read_model
from oo_solver import prepare_optimization

SPAN, WIDTH, DEPTH, BAYS = 10.0, 1.0, 0.25, 20
YOUNG, POISSON, DENSITY = 7.0e10, 0.3, 2700.0
THICKNESS, RIB_THICKNESS = 0.004, 0.003
SMALLEST_THICKNESS, LARGEST_THICKNESS = 0.001, 0.012
TIP_FORCE = 2.0e3
ALLOWABLE = 6.0e7
BUCKLING_MODES = 8
# The settings of the two aggregates: the parameter of the envelope (the larger, the closer to the extreme item and
# the stiffer the optimisation), and the value its arguments are measured in.
STRESS_PARAMETER, BUCKLING_PARAMETER = 50.0, 20.0
PANELS = ("upper skin", "lower skin", "front spar", "rear spar")
RIB_PROPERTY = 1000
# The von Mises stress of a shell at its two fibres (the item codes of the stress response of a shell).
VON_MISES_ITEMS = (9, 17)
STRESS_RESPONSES, WEIGHT_RESPONSE, FIRST_FACTOR_RESPONSE = (101, 102), 100, 200
STRESS_AGGREGATE, BUCKLING_AGGREGATE = 300, 301
CONSTRAINT_SET = 7


def write_deck(path, n, aggregated):
    """The deck of the box with `n` elements across a spar; its constraints on the two aggregates, or on every item."""
    skin, bay = 4 * n, 2 * n
    loop = 2 * (skin + n)
    stations = BAYS * bay

    def loop_node(station, k):
        return station * loop + k % loop + 1

    def loop_position(k):
        # Around the section: the lower skin, the rear spar, the upper skin, the front spar.
        if k < skin:
            return WIDTH * k / skin, -0.5 * DEPTH, 1
        if k < skin + n:
            return WIDTH, -0.5 * DEPTH + DEPTH * (k - skin) / n, 3
        if k < 2 * skin + n:
            return WIDTH * (1.0 - (k - skin - n) / skin), 0.5 * DEPTH, 0
        return 0.0, 0.5 * DEPTH - DEPTH * (k - 2 * skin - n) / n, 2

    def panel_property(bay_index, panel):
        return 1 + len(PANELS) * bay_index + panel

    def rib_node(rib, jy, jz):
        # The outline of a rib is the section; its inner grid points are its own.
        if jz == 0:
            return loop_node(rib * bay, jy)
        if jz == n:
            return loop_node(rib * bay, 2 * skin + n - jy)
        if jy == 0:
            return loop_node(rib * bay, loop - jz)
        if jy == skin:
            return loop_node(rib * bay, skin + jz)
        return (stations + 1) * loop + (rib - 1) * (skin - 1) * (n - 1) + (jz - 1) * (skin - 1) + jy

    lines = ["[executive]", "SolutionSequence;105", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
             "StaticLoadSelection;2", f"SubcaseDesignConstrSelection;{CONSTRAINT_SET}",
             f"DesignObjectiveSelection;{WEIGHT_RESPONSE}", "SubcaseStart;2", "SinglePointConstrSelection;1",
             "EigenMethodSelection;3", "StaticSubcaseSelection;1", f"SubcaseDesignConstrSelection;{CONSTRAINT_SET}",
             "[model]", f"IsoMat;1;{YOUNG};;{POISSON};{DENSITY}",
             # The factors above zero: a box in bending has as many below, those of the load reversed.
             f"LanczosEigenMethod;3;0.;;{BUCKLING_MODES}",
             f"ShellProp;{RIB_PROPERTY};1;{RIB_THICKNESS};1;;1"]
    for station in range(stations + 1):
        for k in range(loop):
            y, z, _ = loop_position(k)
            lines.append(f"Node;{loop_node(station, k)};;{SPAN * station / stations};{y};{z}")
    for rib in range(1, BAYS + 1):
        for jz in range(1, n):
            for jy in range(1, skin):
                lines.append(f"Node;{rib_node(rib, jy, jz)};;{SPAN * rib / BAYS};{WIDTH * jy / skin};"
                             f"{-0.5 * DEPTH + DEPTH * jz / n}")
    element = 1
    for station in range(stations):
        for k in range(loop):
            prop = panel_property(station // bay, loop_position(k)[2])
            lines.append(f"ShellQuad4;{element};{prop};{loop_node(station, k)};{loop_node(station + 1, k)};"
                         f"{loop_node(station + 1, k + 1)};{loop_node(station, k + 1)}")
            element += 1
    for rib in range(1, BAYS + 1):
        for jz in range(n):
            for jy in range(skin):
                lines.append(f"ShellQuad4;{element};{RIB_PROPERTY};{rib_node(rib, jy, jz)};{rib_node(rib, jy + 1, jz)};"
                             f"{rib_node(rib, jy + 1, jz + 1)};{rib_node(rib, jy, jz + 1)}")
                element += 1
    lines.append("SinglePointConstrList;1;123456;" + ";".join(str(loop_node(0, k)) for k in range(loop)))
    # The tip load, shared by the two spars at their upper and lower corners.
    for k in (0, skin, skin + n, 2 * skin + n):
        lines.append(f"PointForceLoad;2;{loop_node(stations, k)};;{0.25 * TIP_FORCE};0.;0.;1.")
    properties = []
    for bay_index in range(BAYS):
        for panel in range(len(PANELS)):
            prop = panel_property(bay_index, panel)
            properties.append(prop)
            lines += [f"ShellProp;{prop};1;{THICKNESS};1;;1",
                      f"DesignVar;{prop};T{prop};{THICKNESS};{SMALLEST_THICKNESS};{LARGEST_THICKNESS}",
                      f"DesignPropRelationLinear;{prop};ShellProp;{prop};thickness;;;;{prop};1."]
    targets = ";".join(str(prop) for prop in properties)
    lines.append(f"DesignRespStructural;{WEIGHT_RESPONSE};MASS;Weight")
    for response, item in zip(STRESS_RESPONSES, VON_MISES_ITEMS):
        lines.append(f"DesignRespStructural;{response};VM{item};Stress;ShellProp;;{item};;{targets}")
    factors = [FIRST_FACTOR_RESPONSE + mode for mode in range(BUCKLING_MODES)]
    for mode, response in enumerate(factors, start=1):
        lines.append(f"DesignRespStructural;{response};LAMBDA{mode};BucklingFactor;;;{mode}")
    if aggregated:
        lines += [
            f"DesignRespCombined;{STRESS_AGGREGATE};KSVM;;KreisselmeierSteinhauser;;;{STRESS_PARAMETER};{ALLOWABLE};;"
            f"DesignRespStructural;{len(STRESS_RESPONSES)};{';'.join(str(r) for r in STRESS_RESPONSES)}",
            f"DesignRespCombined;{BUCKLING_AGGREGATE};KSBUCK;;KreisselmeierSteinhauser;;Minimum;{BUCKLING_PARAMETER};1.;;"
            f"DesignRespStructural;{len(factors)};{';'.join(str(r) for r in factors)}",
            f"DesignConstr;{CONSTRAINT_SET};{STRESS_AGGREGATE};;;{ALLOWABLE}",
            f"DesignConstr;{CONSTRAINT_SET};{BUCKLING_AGGREGATE};1."]
    else:
        lines += [f"DesignConstr;{CONSTRAINT_SET};{response};;;{ALLOWABLE}" for response in STRESS_RESPONSES]
        lines += [f"DesignConstr;{CONSTRAINT_SET};{response};1." for response in factors]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def problem_of(n, aggregated):
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "wing-box.oos"
        write_deck(path, n, aggregated)
        deck = read_model(str(path))
    return prepare_optimization(deck, analysis={"statics": [1], "buckling": [2]})


def timed(call):
    start = time.perf_counter()
    result = call()
    return result, time.perf_counter() - start


def compare_gradients(n):
    """The constraint Jacobian of one design point, with every item constrained and with the two aggregates."""
    print(f"Constraint Jacobian at the initial design ({len(PANELS) * BAYS} thickness variables):")
    for aggregated in (False, True):
        problem = problem_of(n, aggregated)
        point, evaluation = timed(lambda: problem.evaluate(problem.initial_values))
        layout = point.constraint_jacobian()
        rows = len(layout.row_offsets) - 1
        _, seconds = timed(lambda: layout.values(point))
        print(f"  {'two aggregates' if aggregated else 'every item':>14}: {rows:5d} constraint rows, "
              f"Jacobian {seconds:7.3f} s (analysis {evaluation:.2f} s), "
              f"largest constraint {float(np.max(layout.constraints(point))):+.3f}")
        if aggregated:
            responses = point.responses
            stress = max(float(np.max(responses[r])) for r in STRESS_RESPONSES)
            first = min(float(np.min(responses[FIRST_FACTOR_RESPONSE + mode])) for mode in range(BUCKLING_MODES))
            print(f"    largest von Mises stress {stress / 1e6:.2f} MPa, its aggregate "
                  f"{float(responses[STRESS_AGGREGATE][0]) / 1e6:.2f} MPa (allowable {ALLOWABLE / 1e6:.0f} MPa)")
            print(f"    first buckling factor {first:.4f}, the aggregate of {BUCKLING_MODES} factors "
                  f"{float(responses[BUCKLING_AGGREGATE][0]):.4f}")


def optimise(n):
    """The box sized by SLSQP on the two aggregated constraints (SciPy is a dependency of this part only)."""
    try:
        from scipy.optimize import minimize
    except ImportError:
        print("SciPy is not installed: the sizing with SLSQP is skipped.")
        return
    problem = problem_of(n, True)
    scales = np.asarray([variable["scale"] for variable in problem.variables])
    bounds = [(variable["lower"] / s, variable["upper"] / s) for variable, s in zip(problem.variables, scales)]
    state = {"z": None, "point": None, "evaluations": 0}

    def point(z):
        if state["z"] is None or not np.array_equal(state["z"], z):
            state["point"] = problem.evaluate(z * scales)
            state["z"] = z.copy()
            state["evaluations"] += 1
        return state["point"]

    z0 = problem.initial_values / scales
    first = point(z0)
    weight0 = first.objective
    layout = first.constraint_jacobian()
    rows = len(layout.row_offsets) - 1
    objective = problem.objective_definition["response_id"]
    start = time.perf_counter()
    result = minimize(lambda z: point(z).objective / weight0, z0, method="SLSQP", bounds=bounds,
                      jac=lambda z: point(z).vjp({objective: [1.0]}) * scales / weight0,
                      constraints=[dict(type="ineq", fun=lambda z: -layout.constraints(point(z)),
                                        jac=lambda z: -layout.values(point(z)).reshape(rows, len(scales)) * scales)],
                      options={"ftol": 1.0e-6, "maxiter": 60})
    seconds = time.perf_counter() - start
    final = problem.evaluate(result.x * scales)
    responses = final.responses
    stress = max(float(np.max(responses[r])) for r in STRESS_RESPONSES)
    factor = min(float(np.min(responses[FIRST_FACTOR_RESPONSE + mode])) for mode in range(BUCKLING_MODES))
    print(f"SLSQP on {rows} constraint rows: {result.message} after {result.nit} iterations, "
          f"{state['evaluations']} analyses, {seconds:.1f} s")
    print(f"  mass {weight0:.2f} -> {final.objective:.2f}; largest von Mises stress {stress / 1e6:.2f} MPa "
          f"(allowable {ALLOWABLE / 1e6:.0f}); first buckling factor {factor:.4f}")
    thickness = (result.x * scales).reshape(BAYS, len(PANELS))
    for panel, name in enumerate(PANELS):
        print(f"  {name:>10}, root to tip (mm): " + " ".join(f"{1000 * t:.1f}" for t in thickness[:, panel]))


if __name__ == "__main__":
    size = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    compare_gradients(size)
    optimise(size)
