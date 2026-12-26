"""Exercise the installed Reader/Solver wheels, including native gradients and buffer lifetimes."""
import gc
import runpy
import tempfile
import warnings
import zipfile
from pathlib import Path

import numpy as np
import oo_model
import oo_solver

with tempfile.TemporaryDirectory() as temporary:
    directory = Path(temporary)
    archive = Path(__file__).resolve().parents[2] / "docs/benchmarks/structural-comparison-inputs.zip"
    with zipfile.ZipFile(archive) as inputs:
        vm50 = directory / "vm50.oos"
        name = next(n for n in inputs.namelist() if n.endswith("frequency-8.oos"))
        vm50.write_bytes(inputs.read(name))
    deck = oo_model.read_model(vm50)
    for formulation, expected in [("ClassicFormulation", 28.758920687), ("MixedHybridFormulation", 28.758260894)]:
        model = oo_solver.model_from_reader(deck, formulation=formulation)
        run = model.run("modes")
        modes = run["eigenvalues"][0]["rows"]
        assert not modes.flags.writeable
        # Every core by default, one on request: the same bits, and a report of what each run cost.
        single = model.run("modes", threads=1)
        assert single["report"]["threads"] == 1 and run["report"]["threads"] >= 1
        assert list(run["report"]["stages"]) == ["setup", "assembly", "eigenvalues", "recovery"]
        assert run["report"]["factorisations"] >= 1 and run["report"]["peak_budget_bytes"] > 0
        # The transverse shear of the laminates: this model has no laminate property.
        assert run["report"]["laminate_shear"] == []
        # A model of bars has no shell to put in the other formulation: that note is not given.
        assert all(d["code"] != "mixed-formulation-available" for d in run["diagnostics"])
        np.testing.assert_array_equal(single["eigenvalues"][0]["rows"]["eigenvalue"], modes["eigenvalue"])
        assert run["report"]["eigen_solver"] == "lanczos"
        # The solvers of large models: the factor in scratch files gives the same roots, the substructuring
        # approximate ones.
        on_disk = model.run("modes", eigen_solver="out_of_core", scratch_dir=str(directory))
        assert on_disk["report"]["eigen_solver"] == "out_of_core"
        np.testing.assert_allclose(on_disk["eigenvalues"][0]["rows"]["eigenvalue"], modes["eigenvalue"], rtol=1e-8)
        reduced = model.run("modes", eigen_solver="substructuring")
        assert reduced["report"]["eigen_solver"] == "substructuring"
        np.testing.assert_allclose(reduced["eigenvalues"][0]["rows"]["eigenvalue"], modes["eigenvalue"], rtol=5e-3)
        del model, single, run, on_disk, reduced
        gc.collect()
        np.testing.assert_allclose(modes["cycles"][0], expected, rtol=2e-9)

    # A laminated strip in the classic formulation: the run shows its information through the warnings module (they
    # stay in the result), and its report gives the transverse shear of the laminate under both conventions.
    strip = directory / "laminate.oos"
    laminate_text = """[executive]
SolutionSequence;101
[case]
SubcaseStart;1
SinglePointConstrSelection;1
StaticLoadSelection;2
DisplacementOutput;All
[model]
Node;1;;0.;0.;0.
Node;2;;200.;0.;0.
Node;3;;200.;50.;0.
Node;4;;0.;50.;0.
ShellQuad4;1;1;1;2;3;4
CompProp;1;;;;;;;;10;0.25;0.;Yes;10;0.25;90.;Yes;10;0.25;90.;Yes;10;0.25;0.;Yes
OrthoMat2D;10;140000.;10000.;0.3;5000.;5000.;3500.;1.6e-9
SinglePointConstrList;1;123456;1;4
PointForceLoad;2;2;;0.5;0.;0.;1.
PointForceLoad;2;3;;0.5;0.;0.;1.
"""
    strip.write_text(laminate_text, encoding="utf-8")
    model = oo_solver.model_from_reader(oo_model.read_model(strip))
    with warnings.catch_warnings(record=True) as shown:
        warnings.simplefilter("always")
        run = model.run("statics")
    told = [d for d in run["diagnostics"] if d["severity"] in ("warning", "information")]
    assert {"mixed-formulation-available", "laminate-shear-factor"} <= {d["code"] for d in told}
    assert len(shown) == len(told)
    for entry, diagnostic in zip(shown, told):
        assert entry.filename == __file__
        assert str(entry.message) == f"[{diagnostic['code']}] {diagnostic['message']}"
        expected = oo_solver.SolverInformation if diagnostic["severity"] == "information" else oo_solver.SolverWarning
        assert entry.category is expected
    (row,) = run["report"]["laminate_shear"]
    assert (row["card"], row["prop_id"]) == ("CompProp", 1)
    np.testing.assert_allclose(row["factor"], (0.778051, 0.660405), rtol=1e-5)
    # Silenced by category, as the documentation says.
    with warnings.catch_warnings(record=True) as shown:
        warnings.simplefilter("always")
        warnings.simplefilter("ignore", oo_solver.SolverInformation)
        model.run("statics")
    assert not any(issubclass(w.category, oo_solver.SolverInformation) for w in shown)
    strip.write_text(laminate_text + "Parameter;LaminateTransverseShear;FiveSixths\n", encoding="utf-8")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", oo_solver.SolverWarning)
        five_sixths = oo_solver.model_from_reader(oo_model.read_model(strip)).run("statics")
    np.testing.assert_allclose(five_sixths["report"]["laminate_shear"][0]["factor"], (5 / 6, 5 / 6), rtol=1e-12)
    assert all(d["code"] != "laminate-shear-factor" for d in five_sixths["diagnostics"])
    assert five_sixths["modal_effective_masses"] == [] and five_sixths["grid_point_weight"] is None
    del model, run, five_sixths

    # The modal effective masses and the weight of the strip, on request: every mode of the analysis set together has
    # the mass of its free degrees of freedom.
    modes_text = (laminate_text.replace("SolutionSequence;101", "SolutionSequence;103")
                  .replace("StaticLoadSelection;2\nDisplacementOutput;All", "EigenMethodSelection;4\n"
                           "ModalEffectiveMassOutput;Yes") +
                  "LanczosEigenMethod;4;;;100\nParameter;CoupledMass;1\nParameter;WeightReferenceNode;0\n")
    strip.write_text(modes_text, encoding="utf-8")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", oo_solver.SolverWarning)
        run = oo_solver.model_from_reader(oo_model.read_model(strip)).run("modes")
    (table,) = run["modal_effective_masses"]
    np.testing.assert_allclose(table["effective_mass_matrix"], table["rigid_body_mass"],
                               atol=1e-6 * np.abs(table["rigid_body_mass"]).max())
    np.testing.assert_allclose(table["total_effective_mass"], np.diag(table["effective_mass_matrix"]), rtol=1e-9,
                               atol=1e-12)
    np.testing.assert_allclose(sum(row["effective_mass"] for row in table["rows"]), table["total_effective_mass"])
    weight = run["grid_point_weight"]
    np.testing.assert_allclose(weight["masses"], 200. * 50. * 1. * 1.6e-9, rtol=1e-9)
    np.testing.assert_allclose(weight["centres_of_gravity"][2][:2], (100., 25.), rtol=1e-9)

    # A temperature-dependent modulus, halved at the temperature of the materials: the rod is twice as soft.
    hot = directory / "hot.oos"
    hot.write_text("""[executive]
SolutionSequence;101
[case]
SubcaseStart;1
SinglePointConstrSelection;1
StaticLoadSelection;2
TemperatureSelection;3;MaterialTemperature
DisplacementOutput;All
[model]
Node;1;;0.;0.;0.
Node;2;;3.;0.;0.
Rod2;1;1;1;2
RodProp;1;1;2.
IsoMat;1;1000.;;0.3;1.
IsoMatTemperature;1;4
TableMaterial;4;;;0.;1000.;100.;500.;EndTable
DefaultTemperatureLoad;3;100.
SinglePointConstrList;1;123456;1
SinglePointConstrList;1;23456;2
PointForceLoad;2;2;;10.;1.;0.;0.
""", encoding="utf-8")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", oo_solver.SolverWarning)
        run = oo_solver.model_from_reader(oo_model.read_model(hot)).run("statics")
    table = next(t for t in run["nodal_tables"] if t["kind"] == "displacements")
    np.testing.assert_allclose(table["values"][1, 0], 10. * 3. / (500. * 2.), rtol=1e-12)

    bar = directory / "axial.oos"
    bar.write_text("""[executive]
SolutionSequence;101
[case]
SubcaseStart;1
SinglePointConstrSelection;1
StaticLoadSelection;2
DisplacementOutput;All
[model]
Node;1;;0.;0.;0.
Node;2;;3.;0.;0.
Rod2;1;1;1;2
RodProp;1;1;2.
IsoMat;1;1000.;;0.3;1.
SinglePointConstrList;1;123456;1
SinglePointConstrList;1;23456;2
PointForceLoad;2;2;;10.;1.;0.;0.
DesignVar;1;AREA;2.;0.5;5.
DesignPropRelationLinear;1;RodProp;1;area;;;;1;1.
DesignRespStructural;10;TIP;Displacement;;;1;;2
""", encoding="utf-8")
    deck = oo_model.read_model(bar)
    problem = oo_solver.optimization_from_reader(deck)
    model = oo_solver.model_from_reader(deck)
    del deck
    x = problem.initial_values
    point = problem.evaluate(x)
    derivative = point.gradients()["responses"][10]
    assert problem.variables[0]["id"] == 1
    np.testing.assert_allclose(point.jvp([3.]), derivative[:, 0] * 3)
    np.testing.assert_allclose(point.vjp({10: [4.]}), derivative[0] * 4)
    # More directions than the native block size. Rank-two input keeps its rank even for one direction.
    directions = np.arange(41., dtype=np.float64).reshape(1, -1)
    out = np.empty_like(directions)
    assert point.jvp(directions, out=out) is out
    np.testing.assert_allclose(out, derivative @ directions)
    weights = directions.T.copy()
    sums = np.empty_like(weights)
    assert point.vjp({10: weights}, out=sums) is sums
    np.testing.assert_allclose(sums, weights @ derivative)
    with np.testing.assert_raises(ValueError):
        point.jvp(directions, out=directions)
    for invalid in (out[:, ::-1], out.astype(np.float32), out.ravel()):
        with np.testing.assert_raises(ValueError):
            point.jvp(directions, out=invalid)
    expected = 10 * 3 / (1000 * 2)
    np.testing.assert_allclose(point.responses[10], [expected])
    np.testing.assert_allclose(problem.evaluate([4.]).responses[10], [expected / 2])
    del problem, point
    gc.collect()
    np.testing.assert_allclose(derivative, [[-expected / 2]])
    table = next(t for t in model.run("statics")["nodal_tables"] if t["kind"] == "displacements")
    displacement = table["values"][table["ids"].tolist().index(2)]
    # A run within a memory bound gives the same displacement.
    bounded = model.run("statics", memory_bytes=1 << 30)
    # Whether that run fits its memory, without running it: the smallest budget of its full path, and its parts.
    estimate = model.estimate("statics", memory_bytes=1 << 30)
    assert estimate["path"] == "full" and estimate["fits"] is True and estimate["budget_bytes"] == 1 << 30
    assert estimate["full"]["estimated"] and estimate["advice"].startswith("the run fits: the full path")
    assert estimate["full"]["lower_bound"] is False
    assert sum(term["bytes"] for term in estimate["full"]["terms"]) == estimate["full"]["memory_bytes"]
    assert estimate["dofs"] == bounded["report"]["dofs"]
    assert model.run("statics", memory_bytes=estimate["full"]["memory_bytes"])["report"]["peak_budget_bytes"] > 0
    assert estimate["condensed"]["fits"] is None and "component tables" in estimate["condensed"]["note"]
    assert model.estimate("statics", memory_bytes=1000)["fits"] is False
    assert bounded["report"]["dofs"] == 12
    # The corner rows of the shells may be asked for, or left out, whatever the model writes.
    for corners in (True, False, None):
        assert model.run("statics", corner_results=corners)["report"]["dofs"] == 12
    moved = next(t for t in bounded["nodal_tables"] if t["kind"] == "displacements")
    np.testing.assert_allclose(moved["values"][moved["ids"].tolist().index(2), 0], expected)
    del bounded, moved
    del model, table
    gc.collect()
    assert not displacement.flags.writeable
    np.testing.assert_allclose(displacement[0], expected)

    tetra = directory / "tetra.oos"
    tetra.write_text("""[executive]
SolutionSequence;101
[case]
SubcaseStart;1
SinglePointConstrSelection;1
StaticLoadSelection;2
[model]
Parameter;GeometryDeclarations;Given
Parameter;CoupledMass;1
Node;1;;0.;0.;0.
Node;2;;1.;0.;0.
Node;3;;0.;1.;0.
Node;4;;0.;0.;1.
SolidTetra;1;1;1;2;3;4
SolidProp;1;1
IsoMat;1;1000.;;0.23;2.
SinglePointConstrList;1;123456;1;3;4
SinglePointConstrList;1;23456;2
PointForceLoad;2;2;;1.;1.;0.;0.
DesignVar;1;RHO;2.;0.;4.
DesignMatRelationLinear;1;IsoMat;1;density;;;;1;1.
DesignRespStructural;10;MASS;Weight
DesignRespStructural;11;JYY;Weight;;;5;5
DesignRespStructural;12;VOL;Volume
""", encoding="utf-8")
    deck = oo_model.read_model(tetra)
    for formulation in ("ClassicFormulation", "MixedHybridFormulation"):
        problem = oo_solver.prepare_optimization(deck, formulation=formulation)
        for rho in (0., 2.):
            point = problem.evaluate([rho])
            # Integrals of 1 and x² + z² on the unit tetrahedron.
            np.testing.assert_allclose(point.jvp([1.]), [1 / 6, 1 / 30, 0.], atol=1e-12)

    # The geometry declarations of the mixed hybrid formulation from the program: two flat plates folded along the
    # edge 1-2, the normal of each side of the fold given with a shell of that side.
    folded = directory / "folded.oos"
    folded.write_text("""[executive]
SolutionSequence;101
[case]
SubcaseStart;1
SinglePointConstrSelection;1
StaticLoadSelection;2
DisplacementOutput;All
[model]
Node;1;;0.;0.;0.
Node;2;;1.;0.;0.
Node;3;;1.;0.3;0.
Node;4;;0.;0.3;0.
Node;5;;1.;0.;0.3
Node;6;;0.;0.;0.3
ShellQuad4;1;1;1;2;3;4
ShellQuad4;2;1;1;6;5;2
ShellProp;1;1;0.01;1;;1
IsoMat;1;7.e10;;0.3;2700.
SinglePointConstrList;1;123456;1;4;6
PointForceLoad;2;2;;1.;0.;0.;-1.
""", encoding="utf-8")
    deck = oo_model.read_model(folded)
    normals = [(1, 0, 0, 1, 1), (1, 0, 1, 0, 2), (2, 0, 0, 2.5, 1), (2, 0, -1, 0, 2), (3, 0, 0, 1)]
    model = oo_solver.model_from_reader(deck, formulation="MixedHybridFormulation",
                                        formulation_geometry={"sharp_edges": [(1, 2)], "normals": normals})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", oo_solver.SolverInformation)
        run = model.run("statics")
    report = next(d["message"] for d in run["diagnostics"] if d["code"] == "geometry-report")
    assert "1 sharp" in report and "5 corners of shells take the declared normal" in report, report
    # A declaration that is not one of the lists, an item of another form and a zero normal are refused.
    for geometry, error in [({"normal": []}, TypeError), ({"normals": [(1, 0, 1)]}, ValueError),
                            ({"normals": [(1, 0, 0, 0)]}, ValueError), ({"raw_edges": [(1, 2, 3)]}, ValueError)]:
        try:
            oo_solver.model_from_reader(deck, formulation="MixedHybridFormulation", formulation_geometry=geometry)
        except error:
            continue
        raise AssertionError(f"{geometry} was accepted")
    del model, run

# The example of the normals of a known surface (docs/examples/declared_normals.py): a distorted mesh of a torus is
# 0.93 % from a fine regular mesh with the normals read from the mesh, and 0.03 % with the normals of the torus. The
# run says that the normals it read disagree, and names the edges that kink by more than a degree; with the normals of
# the surface it has nothing left to say.
example = runpy.run_path(str(Path(__file__).resolve().parents[2] / "docs/examples/declared_normals.py"))
compared = example["compare"]()
(read_error, read_said), (surface_error, surface_said) = (compared[name] for name in
                                                          ("normals read from the mesh", "normals of the surface"))
np.testing.assert_allclose([read_error, surface_error], [9.33e-3, 2.70e-4], rtol=0.02)
assert read_said == ["geometry-kink", "mesh-coarse-for-curvature"] and surface_said == [], (read_said, surface_said)

# A strut restrains the wing tip. The trim sets the strut compression for the buckling subcase.
wing = Path(__file__).resolve().parents[2] / "wasm/test/fixtures/trim-preloaded-wing.oos"
trimmed = oo_solver.prepare_optimization(oo_model.read_model(wing), analysis={"aeroelastic": [1], "buckling": [2]})
base = trimmed.evaluate([0.1])
rates = base.gradients()["responses"]
plus, minus = trimmed.evaluate([0.10001]), trimmed.evaluate([0.09999])
for response in range(1, 8):
    expected = (plus.responses[response] - minus.responses[response]) / 0.00002
    np.testing.assert_allclose(rates[response][:, 0], expected, rtol=2e-4, atol=1e-10)

np.testing.assert_allclose(base.jvp([1.]), [rates[i][0, 0] for i in range(1, 8)])
np.testing.assert_allclose(base.vjp({6: [1.]}), rates[6][0])
curvature = base.hessian_vector({4: [1.]}, [[1.]])
assert curvature["report"]["uses_trim_tangents"]
np.testing.assert_allclose(curvature["values"], (plus.gradients()["responses"][4] -
                           minus.gradients()["responses"][4]) / 0.00002, rtol=2e-5)

# The divergence of a rigid wing on a pitch spring (wasm/test/cases/divergence.mjs): chord 1, span 2, pivot at
# mid-chord, a spring of 1000. One root at each Mach number of the card, lower as the Mach number rises, and at the Mach
# number of the trim the spring over the pitching moment slope about the pivot, S (c CMY + x CZ).
pivoted = "\n".join([
    "[executive]", "SolutionSequence;144", "[case]", "SinglePointConstrSelection;1", "SubcaseStart;1",
    "TrimSelection;5", "DivergenceSelection;7", "[model]", "Node;1;;0.;0.;0.", "Node;2;;1.;0.;0.",
    "Node;3;;1.;2.;0.", "Node;4;;0.;2.;0.", "Node;10;;0.5;1.;0.", "RigidBodyStar;90;10;123456;1;2;3;4",
    "SinglePointConstrList;1;12346;10", "SpringDofInline;20;1000.;10;5", "AeroStaticParams;;;1.;2.;2.",
    "AeroLiftingPanelProp;10", "AeroLiftingPanel;100;10;;4;4;;;1;0.;0.;0.;1.;0.;2.;0.;1.",
    "IdList;50;1;2;3;4", "AeroSurfaceSpline;60;100;100;115;50", "AeroRigidTrimVariable;70;AngleOfAttack",
    "AeroTrim;5;0.3;100.;AngleOfAttack;0.05", "AeroDivergence;7;2;0.;0.3;0.6",
    # A monitor point on every box of the panel: the model library resolves its component for the solver.
    "AeroComponent;PANEL;AeroPanels;100", "MonitorIntegratedLoad;MPANEL;the panel;123456;PANEL;0;0.;0.;0.", ""])
with tempfile.TemporaryDirectory() as directory:
    path = Path(directory) / "pivoted-wing.oos"
    path.write_text(pivoted)
    pivoted_run = oo_solver.model_from_reader(oo_model.read_model(path)).run("aeroelastic")
aeroelastic = pivoted_run["aeroelastic"]
assert not any(d["code"] == "monitor-unresolved" for d in pivoted_run["diagnostics"])
(diverging,) = aeroelastic["divergence"]
assert (diverging["subcase"], diverging["divergence_set"], diverging["root_count"]) == (1, 7, 2)
assert [at_mach["mach"] for at_mach in diverging["machs"]] == [0., 0.3, 0.6]
assert all(at_mach["is_complete"] and len(at_mach["dynamic_pressures"]) == 1 for at_mach in diverging["machs"])
pressures = [at_mach["dynamic_pressures"][0] for at_mach in diverging["machs"]]
assert pressures[0] > pressures[1] > pressures[2]
np.testing.assert_allclose(pressures, [605.725887, 590.934924, 541.116359], rtol=1e-8)
assert not aeroelastic["subcases"][0]["is_redundant"] and aeroelastic["subcases"][0]["limits_reached"] == []

# The same wing above Mach 1, where the boxes are panels of constant pressure: the trim and one divergence root.
supersonic = pivoted.replace("AeroTrim;5;0.3;", "AeroTrim;5;1.5;").replace("AeroDivergence;7;2;0.;0.3;0.6",
                                                                           "AeroDivergence;7;2;1.5;2.5")
with tempfile.TemporaryDirectory() as directory:
    path = Path(directory) / "pivoted-wing-supersonic.oos"
    path.write_text(supersonic)
    supersonic_run = oo_solver.model_from_reader(oo_model.read_model(path)).run("aeroelastic")
assert supersonic_run["aeroelastic"]["subcases"][0]["mach"] == 1.5
assert float(np.sum(supersonic_run["aeroelastic"]["subcases"][0]["box_forces"])) > 0.
(supersonic_divergence,) = supersonic_run["aeroelastic"]["divergence"]
assert [at_mach["mach"] for at_mach in supersonic_divergence["machs"]] == [1.5, 2.5]
supersonic_pressures = [at_mach["dynamic_pressures"][0] for at_mach in supersonic_divergence["machs"]]
# The lift falls and the centre of pressure moves back as the Mach number rises: the wing diverges later.
assert 0. < supersonic_pressures[0] < supersonic_pressures[1]

# Physical coordinate gradients are available even when the model has no design variables.
wing_point = oo_solver.prepare_optimization(oo_model.read_model(wing.with_name("trim-rbe3-wing.oos")),
    analysis={"aeroelastic": [1], "buckling": [2]}).evaluate([])
for response, expected in [(4, -0.05032213), (5, -44.408869)]:
    xyz = wing_point.nodal_coordinate_gradient(response, [6])
    np.testing.assert_array_equal(xyz["node_ids"], [6])
    assert xyz["values"].shape == (1, 3)
    np.testing.assert_allclose(xyz["values"][0, 0], expected, rtol=1e-5)
    assert xyz["report"]["analysis_perturbations"] == 0

# Standalone coupling, with both the source model and the transfer released before reading the outputs.
transfer = oo_solver.model_from_reader(oo_model.read_model(wing.with_name("trim-rbe3-wing.oos"))).aero_transfer()
np.testing.assert_array_equal(transfer.node_ids, [1, 2, 3, 6])
np.testing.assert_array_equal(transfer.box_ids, [100, 101, 102, 103])
motion = np.sin(np.arange(1, 25, dtype=np.float64)).reshape(4, 6)
forces = np.array([1., -2., 3., 5.])
aero = transfer.box_motion(motion)
loads = transfer.structural_loads(forces)
with np.testing.assert_raises(ValueError):
    transfer.box_motion(motion.T)
with np.testing.assert_raises(ValueError):
    transfer.structural_loads([0., np.inf, 0., 0.])
del transfer
gc.collect()
assert loads.shape == (4, 6)
np.testing.assert_allclose(loads[:, 2].sum(), 7., atol=1e-12)
np.testing.assert_allclose((motion * loads).sum(), forces @ (aero["plunge"] - 0.125*aero["slope"]), atol=1e-12)

coupling = oo_solver.model_from_reader(oo_model.read_model(wing.with_name("trim-rbe3-wing.oos"))).aero_transfer()
state = coupling.solve_static(1, forces)
modes = coupling.solve_modes(2)
buckling = coupling.solve_buckling(2, state["preload"])
assert np.any(np.abs(state["box_motions"][0]["plunge"]) > 1e-8)
assert len(buckling["eigenvalues"][0]["rows"]) > 0
del coupling
q = modes["modal_basis"].generalized_loads(forces)
assert len(q) == len(modes["box_motions"]) == 2
np.testing.assert_allclose(modes["modal_basis"].generalized_loads(2 * forces), 2 * q)

# The condensed path: a plate of 12 x 12 shells in one component, cut by the solver into automatic units along the
# elimination tree of its stiffness, each within 300 kB; the units condensed give the displacements of the full path.
divisions = 12
grid = lambda i, j: i * (divisions + 1) + j + 1
plate = ["[executive]", "SolutionSequence;101", "[case]", "SinglePointConstrSelection;1", "DisplacementOutput;All",
         "SubcaseStart;1", "StaticLoadSelection;2", "[model]"]
plate += [f"Node;{grid(i, j)};;{i / divisions:.6f};{j / divisions:.6f};0."
          for i in range(divisions + 1) for j in range(divisions + 1)]
plate += [f"ShellQuad4;{i * divisions + j + 1};1;{grid(i, j)};{grid(i + 1, j)};{grid(i + 1, j + 1)};{grid(i, j + 1)}"
          for i in range(divisions) for j in range(divisions)]
plate += ["ShellProp;1;1;0.01;1;;1", "IsoMat;1;7.e10;;0.3;2700.", "Parameter;AutoSingularityConstr;Yes"]
plate += [f"SinglePointConstrList;1;123456;{grid(0, j)}" for j in range(divisions + 1)]
plate += [f"PointForceLoad;2;{grid(divisions, j)};;1.;0.;0.3;1." for j in range(divisions + 1)]
with tempfile.TemporaryDirectory() as temporary:
    path = Path(temporary) / "plate.oos"
    path.write_text("\n".join(plate) + "\n")
    deck = oo_model.read_model(path)
moved = lambda run: next(t for t in run["nodal_tables"] if t["kind"] == "displacements")["values"]
full = oo_solver.model_from_reader(deck).run("statics")
assert full["condensation"] is None
model = oo_solver.model_from_reader(deck, condensation="automatic", max_unit_bytes=300_000)
units = model.condensation_units
assert units["unit_count"] > 1 and units["largest_unit_bytes"] <= units["max_unit_bytes"] == 300_000
assert 0 < units["interface_dofs"] < units["dofs"]
cache = oo_solver.condensation_cache()
for attempt in range(2):
    condensed = model.run("statics", condensation="all", cache=cache, memory_mode="auto")
    assert len(condensed["condensation"]["condensed_units"]) == units["unit_count"]
    # The boundary degrees of freedom of each condensed unit, made or taken from the cache.
    assert len(condensed["condensation"]["boundary_dofs"]) == units["unit_count"]
    assert min(condensed["condensation"]["boundary_dofs"]) > 0
    np.testing.assert_allclose(moved(condensed), moved(full), rtol=0, atol=1e-9 * np.abs(moved(full)).max())
# The second run took every unit from the cache, by the revision stamps the model library gave them.
assert cache.statistics()["memory_hits"] == units["unit_count"] == cache.statistics()["misses"]
listed = model.run("statics", condensation=condensed["condensation"]["condensed_units"][:1], memory_mode="low_memory")
assert len(listed["condensation"]["full_units"]) == units["unit_count"] - 1
np.testing.assert_allclose(moved(listed), moved(full), rtol=0, atol=1e-9 * np.abs(moved(full)).max())
# The units of a model read with its components are its components: one here, which the full path solves.
components = oo_solver.model_from_reader(deck, condensation=True)
assert components.condensation_units is None
assert "one unit" in components.run("statics", condensation="recommended")["condensation"]["note"]
# A model whose factor fits the solver's bound is one unit.
assert oo_solver.model_from_reader(deck, condensation="automatic").condensation_units["unit_count"] == 1
for wrong in ({"condensation": "all"},):
    with np.testing.assert_raises(ValueError):
        oo_solver.model_from_reader(deck, **wrong)
with np.testing.assert_raises(ValueError):
    model.run("statics", condensation="every")
with np.testing.assert_raises(ValueError):
    model.run("statics", condensation="all", memory_mode="fast")
del model, components, cache

# The path left to the solver: it plans every unit, estimates both paths and says which it took and why. Every
# displacement of this small plate is asked, so the full path is taken, with the bits of a run without condensation.
model = oo_solver.model_from_reader(deck, condensation="automatic", max_unit_bytes=300_000)
chosen = model.run("statics", condensation="automatic")
assert chosen["condensation"]["path_chosen"] and chosen["condensation"]["path"] == "full"
assert chosen["condensation"]["path_choice"].startswith("the full path: ")
assert chosen["condensation"]["condensed_units"] == [] and chosen["condensation"]["boundary_dofs"] == []
np.testing.assert_array_equal(moved(chosen), moved(full))
named = model.run("statics", condensation="all")["condensation"]
assert not named["path_chosen"] and named["path"] == "condensed" and named["path_choice"] == ""
del model

# ----------------------------------------------------------------------------------------------------------------------
# What the WebAssembly interface offers is offered here too: the version, the formulations, what the solver refuses of a
# model, the edges it read, the units of condensation, envelopes, external units, superelements, a cache in a folder
# and the condensed path of a design.
assert oo_solver.version().startswith("O_o_Solver ")
formulations = {entry["card"]: entry["formulations"] for entry in oo_solver.element_formulations()}
assert formulations["ShellQuad4"] == ["ClassicFormulation", "MixedHybridFormulation"]

# Three plates of 3 x 3 shells side by side, their facing edges joined by springs, the first held and the last loaded.
# The middle plate has its own property, whose thickness is a design variable.
PLATES, CELLS = 3, 3
plate_node = lambda plate, i, j: plate * 1000 + i * (CELLS + 1) + j + 1
springs = [(5000 + 5 * (plate * (CELLS + 1) + j) + c, plate_node(plate, CELLS, j), plate_node(plate + 1, 0, j), c)
           for plate in range(PLATES - 1) for j in range(CELLS + 1) for c in range(1, 6)]
tip, inside = plate_node(PLATES - 1, CELLS, 0), plate_node(1, 1, 1)
plates = ["[executive]", "SolutionSequence;101", "[case]", "SinglePointConstrSelection;1", "DisplacementOutput;All",
          "SubcaseStart;1", "StaticLoadSelection;2", "SubcaseStart;2", "StaticLoadSelection;3", "[model]"]
plates += [f"Node;{plate_node(plate, i, j)};;{plate + i / CELLS:.6f};{j / CELLS:.6f};0."
           for plate in range(PLATES) for i in range(CELLS + 1) for j in range(CELLS + 1)]
plates += [f"ShellQuad4;{plate * CELLS * CELLS + i * CELLS + j + 1};{plate + 1};{plate_node(plate, i, j)};"
           f"{plate_node(plate, i + 1, j)};{plate_node(plate, i + 1, j + 1)};{plate_node(plate, i, j + 1)}"
           for plate in range(PLATES) for i in range(CELLS) for j in range(CELLS)]
plates += [f"ShellProp;{plate + 1};1;0.1;1;;1" for plate in range(PLATES)]
plates += ["IsoMat;1;1000.;;0.3;1.", "Parameter;AutoSingularityConstr;Yes"]
plates += [f"SpringDofInline;{spring};1000.;{a};{c};{b};{c}" for spring, a, b, c in springs]
plates += [f"SinglePointConstrList;1;123456;{plate_node(0, 0, j)}" for j in range(CELLS + 1)]
plates += [f"PointForceLoad;2;{plate_node(PLATES - 1, CELLS, j)};;1.;0.;0.;1." for j in range(CELLS + 1)]
plates += [f"PointForceLoad;3;{plate_node(PLATES - 1, CELLS, j)};;-2.;0.;0.;1." for j in range(1)]
plates += ["DesignVar;1;THICK;0.1;0.02;1.", "DesignPropRelationLinear;1;ShellProp;2;thickness;;;;1;1.",
           f"DesignRespStructural;10;TIP;Displacement;;;3;;{tip}", f"DesignRespStructural;11;INSIDE;Displacement;;;3;;{inside}"]
with tempfile.TemporaryDirectory() as temporary:
    directory = Path(temporary)
    (directory / "plates.oos").write_text("\n".join(plates) + "\n")
    deck = oo_model.read_model(directory / "plates.oos")
    warnings.simplefilter("ignore", oo_solver.SolverWarning)
    model = oo_solver.model_from_reader(deck, condensation=True)
    full = model.run("statics")
    moved = lambda run, subcase=1: next(t for t in run["nodal_tables"]
                                        if t["kind"] == "displacements" and t["subcase"] == subcase)["values"]
    scale = np.abs(moved(full)).max()

    # What the solver takes of the model, the tables it was read with, and the edges a formulation read from the mesh.
    check = model.check_support("statics")
    assert check["is_complete"] and check["refusals"] == []
    assert any(card.startswith("ShellQuad4") for card in check["supported"])
    assert {d["card"] for d in check["ignored"]} >= {"DesignVar", "DesignRespStructural"}
    assert "nodes" in model.table_names() and "connectedComponents" in model.table_names()
    assert len(model.surface_edges()["grid1"]) == 0
    mixed = oo_solver.model_from_reader(deck, formulation="MixedHybridFormulation", formulation_geometry={})
    edges = mixed.surface_edges()
    assert len(edges["grid1"]) == PLATES * 2 * CELLS * (CELLS + 1) == len(edges["state"]) == len(edges["kink"])
    assert set(edges["state"]) == {"Smooth"} and set(edges["origin"]) == {"Angle", "Outline"}
    with np.testing.assert_raises(ValueError):
        model.check_support("thermal")
    del mixed

    # The units of the model: its three plates, each with the points the springs use.
    table = model.condensation_unit_table()
    np.testing.assert_array_equal(table["unit_ids"], [1, 2, 3])
    np.testing.assert_array_equal(table["element_counts"], [CELLS * CELLS] * PLATES)
    np.testing.assert_array_equal(table["boundary_counts"], [CELLS + 1, 2 * (CELLS + 1), CELLS + 1])
    np.testing.assert_array_equal(table["element_ids"], np.arange(1, PLATES * CELLS * CELLS + 1))
    np.testing.assert_array_equal(table["element_units"], np.repeat([1, 2, 3], CELLS * CELLS))
    assert (set(table["boundary_node_ids"][table["boundary_units"] == 1])
            == {plate_node(0, CELLS, j) for j in range(CELLS + 1)})
    kept = model.run("statics", condensation="all", full_units=[int(table["unit_ids"][1])])
    assert kept["condensation"]["full_units"] == [2] and kept["condensation"]["condensed_units"] == [1, 3]
    with np.testing.assert_raises(RuntimeError):
        oo_solver.model_from_reader(deck).condensation_unit_table()

    # Envelopes over the two load cases: per grid point the extreme and the subcase that gives it.
    run = model.run("statics", envelopes=[("displacements", "t3", "absMax"),
                                          {"kind": "displacements", "quantity": "magnitude", "mode": "max"}])
    signed, magnitude = run["envelopes"]
    assert (signed["quantity"], signed["mode"], magnitude["quantity"]) == ("t3", "absMax", "magnitude")
    both = np.stack([moved(run, 1)[:, 2], moved(run, 2)[:, 2]])
    largest = np.abs(both).argmax(axis=0)
    np.testing.assert_allclose(signed["values"], both[largest, np.arange(both.shape[1])], rtol=1e-12)
    np.testing.assert_array_equal(signed["cases"][np.abs(signed["values"]) > 1e-9 * scale],
                                  (largest + 1)[np.abs(signed["values"]) > 1e-9 * scale])
    only = model.run("statics", envelopes=[("displacements", "t3", "absMax")], keeps_case_tables=False)
    assert len(only["envelopes"]) == 1 and not any(t["kind"] == "displacements" for t in only["nodal_tables"])
    with np.testing.assert_raises(ValueError):
        model.run("statics", envelopes=[("displacements", "t3")])
    del run, only

    # An external unit: the springs replaced by their own stiffness on their grid points give the same displacements.
    labels = sorted({(grid, c) for _, a, b, c in springs for grid in (a, b)})
    row = {label: k for k, label in enumerate(labels)}
    stiffness = np.zeros((len(labels), len(labels)))
    for _, a, b, c in springs:
        p, q = row[(a, c)], row[(b, c)]
        stiffness[[p, q], [p, q]] += 1000.
        stiffness[[p, q], [q, p]] -= 1000.
    unit = {"zone": {"id": 1, "name": "springs", "elements": [spring for spring, *_ in springs],
                     "boundary": [(grid, "12345") for grid in sorted({grid for grid, _ in labels})]},
            "labels": labels, "stiffness": stiffness}
    external = model.run("statics", external_units=[unit])
    np.testing.assert_allclose(moved(external), moved(full), rtol=0, atol=1e-9 * scale)
    with np.testing.assert_raises(ValueError):
        model.run("statics", external_units=[{**unit, "stiffness": stiffness[:, :-1]}])
    del external

    # A condensation cache in a folder: a cache made later on the same folder, as another run of the program makes it,
    # reads the units from the files, with the same bits.
    folder = directory / "cache"
    cache = oo_solver.condensation_cache(folder=folder)
    assert cache.folder == folder
    first = model.run("statics", condensation="all", cache=cache)
    info = cache.info()
    assert (info["reduction_entries"], info["unit_count"], info["folder"]) == (3, 3, folder)
    assert 0 < info["reduction_bytes"] <= info["max_bytes"] and len(info["oldest"]) == 3
    del cache
    cache = oo_solver.condensation_cache(folder=str(folder), memory_bytes=1 << 20)
    second = model.run("statics", condensation="all", cache=cache)
    statistics = cache.statistics()
    assert (statistics["disk_hits"], statistics["misses"], statistics["stores"]) == (3, 0, 0)
    assert statistics["bytes_read"] > 0
    np.testing.assert_array_equal(moved(second), moved(first))
    assert cache.verify() == [] and cache.clear(model_tag="another model")["removed_entries"] == 0
    assert cache.clear()["removed_entries"] == 3 and cache.info()["reduction_entries"] == 0
    assert oo_solver.condensation_cache().folder is None
    with np.testing.assert_raises(ValueError):
        cache.clear(kind="modes")
    with np.testing.assert_raises(RuntimeError):
        oo_solver.condensation_cache(folder=folder, max_bytes=10, recovery_max_bytes=20)
    del cache, first, second, kept

    # A design on the condensed path: the responses and the gradients of the full path. "recommended" keeps full the
    # plate the variable drives, so the two others are condensed at the first point and read from the cache afterwards,
    # by a later problem too when the cache has a folder.
    reference = oo_solver.prepare_optimization(deck)
    assert reference.condensation is None
    x = np.array(reference.initial_values) * 1.3
    point = reference.evaluate(x)
    values = {key: value.copy() for key, value in point.responses.items()}
    rates = {key: value.copy() for key, value in point.gradients()["responses"].items()}
    del point
    for asked, condensed_units in (("recommended", [1, 3]), ("all", [1, 2, 3])):
        cache = oo_solver.condensation_cache(folder=directory / f"design-{asked}")
        problem = oo_solver.prepare_optimization(deck, condensation=asked, cache=cache)
        summary = problem.condensation
        assert summary["condensed_units"] == condensed_units and summary["path"] == "condensed"
        assert summary["diagnostics"] == []
        point = problem.evaluate(x)
        gradients = point.gradients()["responses"]
        for key in values:
            np.testing.assert_allclose(point.responses[key], values[key], rtol=1e-9)
            np.testing.assert_allclose(gradients[key], rates[key], rtol=1e-7)
        del point, gradients
        problem.evaluate(x * 1.1)
        statistics = cache.statistics()
        # The driven plate, condensed with "all", is condensed again at the second point: its stamp changed.
        assert (statistics["misses"], statistics["memory_hits"]) == ((2, 2) if asked == "recommended" else (4, 2))
        del problem, cache
        later = oo_solver.condensation_cache(folder=directory / f"design-{asked}")
        oo_solver.prepare_optimization(deck, condensation=asked, cache=later).evaluate(x)
        assert later.statistics()["disk_hits"] == len(condensed_units) and later.statistics()["misses"] == 0
        del later
    # The same design on the units the solver cuts along the elimination tree: those that hold an element of the
    # designed plate stay full.
    cache = oo_solver.condensation_cache()
    problem = oo_solver.prepare_optimization(deck, condensation="recommended", units="automatic",
                                             max_unit_bytes=40_000, cache=cache)
    summary = problem.condensation
    assert summary["condensed_units"] and summary["full_units"] and summary["path"] == "condensed"
    point = problem.evaluate(x)
    gradients = point.gradients()["responses"]
    for key in values:
        np.testing.assert_allclose(point.responses[key], values[key], rtol=1e-9)
        np.testing.assert_allclose(gradients[key], rates[key], rtol=1e-7)
    problem.evaluate(x * 1.1)
    assert cache.statistics()["memory_hits"] == cache.statistics()["misses"] == len(summary["condensed_units"])
    del problem, point, gradients, cache
    chosen = oo_solver.prepare_optimization(deck, condensation="automatic")
    assert chosen.condensation["path_chosen"] and chosen.condensation["path"] == "full"
    np.testing.assert_array_equal(chosen.evaluate(x).responses[10], values[10])
    with np.testing.assert_raises(ValueError):
        oo_solver.prepare_optimization(deck, condensation="every")
    del reference, chosen, model

    # Superelements: a rod of two elements, the second one a superelement upstream of the first. Each part gives the
    # displacements of the whole rod, u = P L / (E A) per element.
    head = ("[executive]\nSolutionSequence;101\n[case]\nDisplacementOutput;All\nSubcaseStart;1\n"
            "SinglePointConstrSelection;1\nStaticLoadSelection;2\n[model]\nRodProp;1;1;2.\nIsoMat;1;1000.;;0.3;1.\n")
    texts = {
        "residual": "Node;1;;0.;0.;0.\nNode;2;;3.;0.;0.\nRod2;1;1;1;2\nSinglePointConstrList;1;123456;1\n"
                    "SinglePointConstrList;1;23456;2\nPointForceLoad;2;2;;0.;1.;0.;0.\n",
        "part": "Node;2;;3.;0.;0.\nNode;3;;6.;0.;0.\nRod2;2;1;2;3\nSinglePointConstrList;1;23456;3\n"
                "PointForceLoad;2;3;;10.;1.;0.;0.\n",
    }
    parts = {}
    for name, text in texts.items():
        (directory / f"{name}.oos").write_text(head + text)
        parts[name] = oo_solver.model_from_reader(oo_model.read_model(directory / f"{name}.oos"))
    run = oo_solver.run_superelements(parts["residual"], [{"id": 1, "model": parts["part"], "boundary": [(2, 2)]}])
    assert [entry["id"] for entry in run["superelements"]] == [0, 1]
    for entry, expected in zip(run["superelements"], ([0., 0.015], [0.015, 0.03])):
        np.testing.assert_allclose(moved(entry)[:, 0], expected, rtol=1e-12, atol=1e-15)
    with np.testing.assert_raises(ValueError):
        oo_solver.run_superelements(parts["residual"], [{"id": 1, "model": parts["part"], "boundary": [(2,)]}])
    del parts, run

# The large blocks the solver keeps between two analyses of a process (oo_solver.kept_memory): a limit that can be
# changed, an explicit release, and the same results whether blocks are kept or not.
with tempfile.TemporaryDirectory() as temporary:
    directory = Path(temporary)
    archive = Path(__file__).resolve().parents[2] / "docs/benchmarks/structural-comparison-inputs.zip"
    with zipfile.ZipFile(archive) as inputs:
        vm50 = directory / "vm50.oos"
        vm50.write_bytes(inputs.read(next(n for n in inputs.namelist() if n.endswith("frequency-8.oos"))))
    model = oo_solver.model_from_reader(oo_model.read_model(vm50), formulation="MixedHybridFormulation")
    start = oo_solver.kept_memory()
    assert start["limit_bytes"] == 1 << 30 and 0 <= start["bytes"] <= start["limit_bytes"]
    assert start["beyond_peak"] is False
    roots = [model.run("modes")["eigenvalues"][0]["rows"]["eigenvalue"].copy() for _ in range(2)]
    oo_solver.release_kept_memory()
    assert oo_solver.kept_memory()["bytes"] == 0
    oo_solver.set_kept_memory_limit(0)
    assert oo_solver.kept_memory() == {"bytes": 0, "limit_bytes": 0, "beyond_peak": False}
    roots.append(model.run("modes")["eigenvalues"][0]["rows"]["eigenvalue"].copy())
    assert oo_solver.kept_memory()["bytes"] == 0
    # the blocks kept beyond the peak of the blocks in use: the same roots again
    oo_solver.set_kept_memory_limit(start["limit_bytes"])
    oo_solver.set_kept_memory_beyond_peak(True)
    assert oo_solver.kept_memory()["beyond_peak"] is True
    roots.append(model.run("modes")["eigenvalues"][0]["rows"]["eigenvalue"].copy())
    oo_solver.set_kept_memory_beyond_peak(False)
    for other in roots[1:]:
        np.testing.assert_array_equal(roots[0], other)
    del model

# An aggregate of a deck (a DesignRespCombined with the function KreisselmeierSteinhauser): the smooth maximum and the smooth
# minimum of the tip displacements u_i = P_i L / (E A_i) of four rods, with the gradient of their definition.
with tempfile.TemporaryDirectory() as temporary:
    length, modulus, areas, loads = 3.0, 1000.0, [2.0, 2.5, 1.6, 2.2], [10.0, 14.0, 18.0, 12.0]
    rho, scale = 5.0, 0.03
    lines = ["[executive]", "SolutionSequence;101", "[case]", "SubcaseStart;1", "SinglePointConstrSelection;1",
             "StaticLoadSelection;2", "[model]", f"IsoMat;1;{modulus};;0.3;1."]
    for rod, (area, load) in enumerate(zip(areas, loads), start=1):
        fixed, free = 2 * rod - 1, 2 * rod
        lines += [f"Node;{fixed};;0.;{rod}.;0.", f"Node;{free};;{length};{rod}.;0.", f"Rod2;{rod};{rod};{fixed};{free}",
                  f"RodProp;{rod};1;{area}", f"SinglePointConstrList;1;123456;{fixed}",
                  f"SinglePointConstrList;1;23456;{free}", f"PointForceLoad;2;{free};;{load};1.;0.;0.",
                  f"DesignVar;{rod};A{rod};{area};0.5;5.", f"DesignPropRelationLinear;{rod};RodProp;{rod};area;;;;{rod};1."]
    lines += ["DesignRespStructural;10;TIPS;Displacement;;;1;;2;4;6;8",
              f"DesignRespCombined;20;KSMAX;;KreisselmeierSteinhauser;;;{rho};{scale};;DesignRespStructural;1;10",
              f"DesignRespCombined;21;KSMIN;;KreisselmeierSteinhauser;;Minimum;{rho};{scale};;DesignRespStructural;1;10", ""]
    rods = Path(temporary) / "rods.oos"
    rods.write_text("\n".join(lines), encoding="utf-8")
    point = oo_solver.prepare_optimization(oo_model.read_model(rods)).evaluate(areas)
    tips = np.asarray(loads) * length / (modulus * np.asarray(areas))
    gradients = point.gradients()["responses"]
    for response, sign in ((20, 1.0), (21, -1.0)):
        extreme = tips.max() if sign > 0 else tips.min()
        terms = np.exp(sign * rho * (tips - extreme) / scale)
        np.testing.assert_allclose(point.responses[response][0], extreme + sign * scale * np.log(terms.sum()) / rho,
                                   rtol=1e-10)
        np.testing.assert_allclose(gradients[response][0], terms / terms.sum() * (-tips / np.asarray(areas)), rtol=1e-8)
    del point

# Two bodies glued by an elastic layer between them (the model parameter GlueMethod), which reads the surfaces of the
# bodies: a cube of two cells per side pulled by the top of another one of one cell. The bar of both, u = F L / (E A).
def glued_cubes(*extra):
    deck = oo_model.create_model()
    deck.set_solution("Statics")
    deck.set_case_control([{"name": "SinglePointConstrSelection", "fields": ["1"]},
                           {"name": "StaticLoadSelection", "fields": ["2"]},
                           {"name": "ContactSelection", "fields": ["5"]},
                           {"name": "DisplacementOutput", "fields": ["All"]}])
    deck.add_card("IsoMat", [1, 1000.0, None, 0.0, 1.0])
    deck.add_card("SolidProp", [1, 1])
    for body, (first, cells) in enumerate(((0, 2), (100, 1)), start=1):
        side, step = cells + 1, 1.0 / cells
        for n in range(side**3):
            i, j, k = n % side, n // side % side, n // side**2
            deck.add_card("Node", [first + 1 + n, None, i * step, j * step, body - 1 + k * step])
        for n in range(cells**3):
            i, j, k = n % cells, n // cells % cells, n // cells**2
            low = first + 1 + i + side * (j + side * k)
            face = [low, low + 1, low + side + 1, low + side]
            deck.add_card("SolidHexa", [first + 1 + n, 1, *face, *(g + side**2 for g in face)])
        deck.add_card("ContactElemSurface", [10 + body, *range(first + 1, first + 1 + cells**3)])
        deck.add_card("ContactBody", [body, "ThreeDimensional", "Deformable", 10 + body])
    deck.add_card("ContactTable", [5, None, None, 1, None, None, "Secondary", 2, 0.01, None, None, None, 1,
                                   "Primary", 1])
    deck.add_card("SinglePointConstrList", [1, 123, *range(1, 10)])
    for grid in range(105, 109):
        deck.add_card("PointForceLoad", [2, grid, 0, 2.5, 0.0, 0.0, 1.0])
    for name, fields in extra:
        deck.add_card(name, fields)
    deck.apply_defaults()
    return deck


layered = glued_cubes(("Parameter", ["GlueMethod", "InterfaceLayer"]))
run = oo_solver.model_from_reader(layered).run("statics")
assert any(d["code"] == "glued-pair" and "interface layer" in d["message"] for d in run["diagnostics"])
table = run["nodal_tables"][0]
tops = np.isin(table["ids"], range(105, 109))
# the layer adds its compliance, GLUE_LAYER_SOLID_SHARE of a cell on each side
np.testing.assert_allclose(np.asarray(table["values"])[tops, 2], 0.01 * (2.0 + 0.05 * (1.0 + 0.5)), rtol=1e-9)
layered.add_card("DesignVar", [1, "E", 1.0, 0.5, 2.0])
layered.add_card("DesignMatRelationLinear", [1, "IsoMat", 1, "youngsModulus", None, None, None, 1, 1000.0])
layered.add_card("DesignRespStructural", [10, "TOP", "Displacement", None, None, 3, None, 105])
# one modulus for both bodies: the layer follows it as they do, u = c / x
point = oo_solver.prepare_optimization(layered).evaluate([1.0])
np.testing.assert_allclose(point.responses[10], 0.02075, rtol=1e-9)
np.testing.assert_allclose(np.ravel(point.gradients()["responses"][10]), -0.02075, rtol=1e-7)

# The offset of a curved shell, and the parameter of the model that says where its mass is. A quarter of a cylinder of
# radius 100 offset by -2 along the normals given has the frequencies of that of radius 98 when its mass is there too.
def quarter(radius, offset=0.0, definition=None):
    deck = oo_model.create_model()
    deck.set_solution("NormalModes")
    deck.set_case_control([{"name": "SinglePointConstrSelection", "fields": ["1"]},
                           {"name": "SubcaseStart", "fields": ["1"]}, {"name": "EigenMethodSelection", "fields": ["6"]}])
    angles = np.radians(np.arange(0, 91, 15))
    for j in range(5):
        for i, angle in enumerate(angles):
            x, y = float(np.cos(angle)), float(np.sin(angle))
            deck.add_card("Node", [1 + i + 7 * j, None, radius * x, radius * y, 15. * j])
            deck.add_card("ShellNormal", [1 + i + 7 * j, 0, x, y, 0.])
    for j in range(4):
        for i in range(6):
            node = 1 + i + 7 * j
            deck.add_card("ShellQuad4", [1 + i + 6 * j, 1, node, node + 1, node + 8, node + 7, None, None, offset])
    deck.add_card("ShellProp", [1, 1, 1., 1, None, 1])
    deck.add_card("IsoMat", [1, 70000., None, 0.3, 2.7e-9])
    deck.add_card("SinglePointConstrList", [1, 123456, *range(1, 8)])
    deck.add_card("LanczosEigenMethod", [6, None, None, 3])
    if definition:
        deck.add_card("ModelParams", ["OffsetDefinition", definition])
    deck.apply_defaults()
    return oo_solver.model_from_reader(deck).run("modes")["eigenvalues"][0]["rows"]["eigenvalue"]


there = quarter(98.)
np.testing.assert_allclose(quarter(100., -2., "ElemOffsetZ"), there, rtol=1e-8)
# The mass at the grid points, the default: 2 % more of it, moved by the translations of the grid points alone.
assert np.all(np.abs(quarter(100., -2.) / there - 1.) < 0.08)
try:
    quarter(100., -2., "AnotherOne")
except RuntimeError as error:
    assert "OffsetDefinition" in str(error)
else:
    raise AssertionError("an unknown offset definition must be refused")
