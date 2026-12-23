"""Native structural analyses and design evaluations using oo_model decks."""
import functools
import warnings

from oo_model import card_columns

from ._native import (AeroModalBasis, AeroStaticPreload, AeroTransfer, CondensationCache, DesignPoint, Model,
                      OptimizationProblem, _Builder, _run_superelements, condensation_cache, element_formulations,
                      kept_memory, release_kept_memory, set_kept_memory_beyond_peak, set_kept_memory_limit,
                      version)



class SolverWarning(UserWarning):
    """A warning of an analysis: the run went through, and something in it deserves a look."""


class SolverInformation(SolverWarning):
    """An information of an analysis: how the solver read the model where another program may read it otherwise."""


def _announce(result):
    """Shows the warnings and information of a run through the ``warnings`` module, and gives the result back.

    They stay in ``result["diagnostics"]``. Python shows a given message once per calling line by default; silence
    them with ``warnings.simplefilter("ignore", oo_solver.SolverWarning)`` (``SolverInformation`` for the information
    alone), or turn them into errors with ``"error"``.
    """
    categories = {"warning": SolverWarning, "information": SolverInformation}
    for diagnostic in result.get("diagnostics", ()):
        category = categories.get(diagnostic["severity"])
        if category is not None:
            # stacklevel 3: the line of the caller of Model.run.
            warnings.warn(f"[{diagnostic['code']}] {diagnostic['message']}", category, stacklevel=3)
    return result


_native_run = Model.run


@functools.wraps(_native_run)
def _run(self, *args, **kwargs):
    return _announce(_native_run(self, *args, **kwargs))


Model.run = _run

_DESIGN_TABLES = (
    "designVariablesTable", "designLinksTable", "designRelationsTable", "designConstantsTable",
    "shapeVariablesTable", "designEquationSymbols", "designEquationInstructions", "designResponsesTable",
    "designResponseArgumentsTable", "designConstraintsTable", "designConstraintSetsTable",
    "designSubcasesTable", "designScreeningTable",
)


# The component tables of a condensed analysis: the role of each in the snapshot, the query that makes it and its
# arguments (the components and their elements, their boundaries, the points of each component, every connection
# between them, the rigid elements with their legs and the connections at each grid point).
_COMPONENT_QUERIES = (
    ("connectedComponents", "connectedComponents", {}),
    ("componentElements", "connectedComponents", {"detail": "elements"}),
    ("componentBoundaries", "componentBoundaries", {}),
    ("componentNodes", "connectedComponents", {"detail": "nodes"}),
    ("connectionList", "connectionClusters", {"detail": "connections"}),
    ("spiders", "spiders", {}),
    ("connectionSharing", "connectionSharing", {}),
)


def _unit_kind(condensation):
    """What the units of a model are: None (no component table), "components" or "automatic"."""
    if condensation is None or condensation is False:
        return None
    if condensation is True:
        return "components"
    if condensation in ("components", "automatic"):
        return condensation
    raise ValueError(f"Unknown condensation: {condensation!r} (expected True, 'components' or 'automatic'; give the "
                     "units to condense to Model.run)")


_GEOMETRY_KEYS = ("smooth_edges", "sharp_edges", "raw_edges", "raw_elements", "line_continuations", "line_ends",
                  "normals")


def _geometry_lists(geometry):
    """The geometry declarations as the flat lists the builder takes."""
    unknown = sorted(set(geometry) - set(_GEOMETRY_KEYS))
    if unknown:
        raise TypeError(f"Unknown formulation_geometry keys: {unknown} (expected {list(_GEOMETRY_KEYS)})")

    def groups(key, sizes, form):
        items = [tuple(item) for item in geometry.get(key, ())]
        if any(len(item) not in sizes for item in items):
            raise ValueError(f"formulation_geometry[{key!r}]: each item is {form}")
        return items

    def sides(key):
        return [value for side in groups(key, (2, 3), "(g1, g2) or (g1, g2, element)")
                for value in (side[0], side[1], side[2] if len(side) == 3 else 0)]

    def flat(key, size, form):
        return [value for item in groups(key, (size,), form) for value in item]

    normals = groups("normals", (4, 5), "(g, nx, ny, nz) or (g, nx, ny, nz, element)")
    return (sides("smooth_edges"), sides("sharp_edges"), flat("raw_edges", 2, "(g1, g2)"),
            list(geometry.get("raw_elements", ())), flat("line_continuations", 3, "(g1, g, g2)"),
            flat("line_ends", 2, "(g1, g)"),
            [value for normal in normals for value in (int(normal[0]), int(normal[4]) if len(normal) == 5 else 0)],
            [float(value) for normal in normals for value in normal[1:4]])


def model_from_reader(deck, *, formulation=None, formulation_geometry=None, condensation=None, max_unit_bytes=0,
                      memory_bytes=0, threads=None):
    """Build an immutable snapshot. Table buffers transfer through the Arrow C Data Interface.

    ``formulation_geometry`` gives the geometry declarations of ``"MixedHybridFormulation"`` from the program, added
    to those of the cards of the deck: a dict of ``smooth_edges`` and ``sharp_edges`` (``(g1, g2)`` or
    ``(g1, g2, element)``), ``raw_edges`` (``(g1, g2)``), ``raw_elements`` (IDs), ``line_continuations``
    (``(g1, g, g2)``), ``line_ends`` (``(g1, g)``) and ``normals``. ``normals`` is optional: the normal of the surface
    of the shells at the grid points where the program knows it (from the geometry the mesh was made on), as
    ``(g, nx, ny, nz)`` in the basic coordinate system, of any length and sense, or ``(g, nx, ny, nz, element)`` for
    the side of that shell where the surface folds. A grid point without one keeps the normal read from the mesh. An
    empty dict says that the model was prepared and that its ``ShellNormalAngle`` decides every edge.

    ``condensation`` says what the units of a condensed analysis are, and takes the component tables of the model:
    ``True`` or ``"components"`` for the components of the model, ``"automatic"`` for the units the solver makes from
    the structure of the stiffness matrix, each within ``max_unit_bytes`` (0: a share of ``memory_bytes``, or of the
    memory the machine has left, for each of the ``threads``, lowered on several threads until the model gives two
    units a thread). ``Model.run(..., condensation="recommended")`` then says which units are condensed; a run
    without ``condensation`` takes the full path."""
    units = _unit_kind(condensation)
    builder = _Builder()
    if formulation is not None:
        builder.formulation(formulation)
    if formulation_geometry is not None:
        builder.geometry(*_geometry_lists(formulation_geometry))
    counts = deck.card_counts
    builder.cards(counts)
    builder.versions(*deck.versions[:2])
    builder.table("nodes", deck.card_table("nodes", ["id", "positionFrameId", "displacementFrameId",
                                                    "permanentConstraints", "superelementId", "xyzGlobal"]))
    if getattr(deck, "has_displacement_frames", True):
        builder.rotations(deck.displacement_rotations())
    points = deck.card_types("points")
    scalar = [p for p in points if p in ("ScalarPoint", "ExtraPoint")]
    if scalar:
        if len(points) != len(scalar) and len(scalar) != 1:
            raise ValueError(f"Ambiguous scalar point types: {points}")
        builder.table("scalarPoints", deck.card_table("points" if len(points) == len(scalar) else scalar[0], ["id"]))
    # the element of a ShellNormal (the side of a fold it is meant for) is read from a reader whose card has it
    normal_columns = ["nodeId", "frameId", "vector"]
    if counts.get("ShellNormal") and "elementId" in card_columns("ShellNormal")[0]:
        normal_columns.append("elementId")
    for card, role, columns in (
        ("ShellNormal", "shellNormals", normal_columns),
        ("SurfaceEdge", "surfaceEdges", ["id", "node1Id", "node2Id", "state", "elementId"]),
        ("SurfaceFacet", "surfaceFacets", ["elementId"]),
        ("SurfaceLine", "surfaceLines", ["id", "node1Id", "throughNodeId", "node2Id"]),
        ("Bar2Stations", "barStations", ["id", "stationScale", "listedStations", "stationCount", "station1", "stationSpacing"]),
        ("AxialDeformationLoad", "deformations", ["id", "element", "deformation"]),
    ):
        if counts.get(card):
            builder.table(role, deck.card_table(card, columns))
    if counts.get("ModelParams"):
        builder.offset(deck.offset_definition)
        builder.model_parameters(deck.card_table("ModelParams", ["name"]))
    for card in deck.card_types("elements"):
        stored, computed = card_columns(card)
        columns = stored + [c for c in ("nodesRows", "propIdRow", "propType") if c in computed]
        builder.card("elements", card, deck.card_table(card, columns))
    for card in deck.card_types("properties"):
        if "id" in card_columns(card)[0]:
            builder.card("properties", card, deck.card_table(card))
    for group, cards in (
        # The temperature-dependent materials with their tables, which the analyses evaluate.
        ("materials", ("IsoMat", "OrthoMat2D", "AnisoMat2D", "AnisoMat3D", "OrthoMat3D", "IsoMatTemperature", "TableMaterial",
                       "TableMaterialShifted", "TableMaterialScaled", "TableMaterialPolynomial")),
        ("methods", ("LanczosEigenMethod", "RealEigenMethod", "BucklingEigenMethod")),
    ):
        for card in cards:
            if counts.get(card):
                builder.card(group, card, deck.card_table(card))
    for card in ("PointForceLoad", "PointForceLoadAlongLine", "PointForceLoadNormal", "PointMomentLoad", "PointMomentLoadAlongLine",
                 "PointMomentLoadNormal", "ScalarPointLoad", "PointsPressureLoad", "BeamDistributedLoad",
                 "ShellPressureLoad", "FacePressureLoad", "AxisymTractionLoad",
                 "LoadCombination"):
        if counts.get(card):
            cols = ["id", "significantDigits"]
            if card == "LoadCombination":
                cols.append("termLoad")
            stored, computed = card_columns(card)
            if set(cols).issubset(stored + computed):
                builder.card("loads", card, deck.card_table(card, cols))
    for name in ("materialsTable", "multiPointConstrTable", "rigidElementsTable", "temperatureTable",
                 "subcasesTable", "nonStructMassTable", "coordsTable", "laminatePliesTable", "laminateSummary",
                 "paramsTable", "outputRequestsTable", "caseSetsTable", "fastenerPiercings"):
        builder.table(name, deck.query(name))
    for name in ("loadsTable", "lineLoadsTable", "singlePointConstrTable", "inertialLoadsTable"):
        builder.table(name, deck.query(name, expandCombinations=False))
    builder.table("pressureFields", deck.query("pressureTable", expandCombinations=False, detail="fields"))
    builder.table("loadCombinationsTable", deck.query("loadCombinationsTable",
                  columns=["load", "scale", "loadSet", "factor", "combinedFactor"]))
    builder.table("sectionsTable", deck.query("sectionsTable", types=["BarShapeProp", "BeamShapeProp"]))
    builder.table("dofSetsTable", deck.query("dofSetsTable", cards=["FreeBodySupport", "FreeBodySupportSet"]))
    if any(counts.get(c) for c in ("ContactTable", "ContactPairList", "ContactPair", "ContactSet",
                                   "ContactSetUnion", "ContactSlideline")):
        builder.table("contactNodePairs", deck.query("contactNodePairs", rule="components"))
        builder.table("contactPairsTable", deck.query("contactPairsTable", rule="components"))
        builder.table("contactTablesTable", deck.query("contactTablesTable"))
        # the whole surfaces of the bodies, for the glue by an interface layer (GlueMethod) alone
        if builder.needs_contact_faces():
            builder.table("contactFacesTable", deck.query("contactFacesTable"))
    if any(counts.get(c) for c in ("AeroLiftingPanel", "AeroBody", "AeroMachBoxPanel", "AeroStripPanel", "AeroPistonPanel")):
        for name in ("aeroReferenceTable", "aeroPanelsTable", "aeroBoxesTable", "controlSurfacesTable",
                     "aeroTrimCasesTable", "splinesTable", "splineNodes"):
            builder.table(name, deck.query(name))
        for card in ("AeroBeamSpline", "AeroBeamSplineBoxList", "AeroBoxList", "AeroRigidTrimVariable", "AeroController",
                     "AeroTrimLink", "AeroDivergence", "AeroControlSchedule", "AeroFactorList", "AeroDownwash",
                     "AeroPressureVector", "AeroForceVector", "AeroControlVector", "AeroSplineEquation",
                     "AeroRigidSpline", "AeroSurfaceSpline", "AeroSurfaceSplineBoxList", "AeroBodyProp",
                     "TableDynamic", "ComplexEigenMethod"):
            if counts.get(card):
                builder.card("aero", card, deck.card_table(card))
        # The monitor points the model declares, with what each one sums or follows resolved.
        if any(counts.get(c) for c in ("MonitorIntegratedLoad", "MonitorNodeForceSum", "MonitorDisplacement",
                                       "MonitorChordNormalCoeffs")):
            builder.table("aeroMonitorPointsTable", deck.query("aeroMonitorPointsTable"))
        # The direct matrix input of a trim: the matrices, then their terms.
        if any(counts.get(c) for c in ("DirectMatrix", "DirectMatrixAeroJ", "DirectMatrixAeroJInterference",
                                       "DirectMatrixAeroK")):
            builder.table("directMatrixShapes", deck.query("directMatricesTable", detail="matrices"))
            builder.table("directMatricesTable", deck.query("directMatricesTable"))
    if units:
        for role, name, arguments in _COMPONENT_QUERIES:
            builder.table(role, deck.query(name, **arguments))
    model = builder.build()
    if units == "automatic":
        # The solver cuts the model along the elimination tree of its stiffness; the model library says what each
        # unit holds beside its elements, its boundary and its revision stamp.
        automatic = model._automatic_units(max_unit_bytes, memory_bytes, threads)
        groups = {str(group): {"elements": elements.tolist()} for group, elements in automatic.groups()}
        automatic.apply(model,
                        deck.query("groupRevisions", groups=groups, detail="elements"),
                        deck.query("groupRevisions", groups=groups, detail="nodes"),
                        deck.query("componentBoundaries", groups=groups),
                        deck.query("groupRevisions", groups=groups))
    return model


def run_superelements(residual, parts, analysis="statics", *, threads=None, subcases=(), memory_bytes=0):
    """Run ``statics`` or ``modes`` on the residual structure with the superelements upstream of it.

    ``residual`` is the model of the residual structure; each of ``parts`` is a dict of ``id`` (the superelement),
    ``model`` (its own model, read with the Case Control of the residual structure) and ``boundary``, the pairs
    ``(point of the part, point of the residual structure)``. Each part is reduced on its boundary, the residual
    structure solved with them, each part recovered. Gives ``superelements`` (``id``, ``nodal_tables``,
    ``element_tables``, ``eigenvalues``; the residual structure, 0, first) and ``diagnostics``."""
    given = [(part["id"], part["model"], list(part["boundary"])) for part in parts]
    return _announce(_run_superelements(residual, given, analysis, threads, list(subcases), memory_bytes))


def prepare_optimization(deck, *, analysis="statics", formulation=None, formulation_geometry=None, threads=None,
                         memory_bytes=0, condensation=None, units="components", max_unit_bytes=0, full_units=(),
                         retained_nodes=(), mode_count=0, memory_mode="speed", cache=None, cache_model_tag=""):
    """Prepare a C++ design problem. Select an analysis name or a map of names to subcase IDs.

    ``formulation_geometry`` is that of ``model_from_reader``. ``threads=None`` runs the evaluations on every core of
    the machine; the results do not depend on it. ``memory_bytes`` bounds the memory of an evaluation (0: what the
    machine has left).

    ``condensation`` runs the analyses of every design point on the condensed path: ``"automatic"`` (the solver
    chooses between the full path and the condensed path) and ``"recommended"`` keep full the units a design variable
    drives, so that a design point changes the interface problem only; ``"all"`` or a list of unit IDs condense what
    they say. ``units`` says what the units are, as ``model_from_reader``'s ``condensation``: ``"components"`` (the
    default) or ``"automatic"``, the units the solver cuts from the structure of the stiffness matrix, each within
    ``max_unit_bytes``. ``full_units``, ``retained_nodes``, ``mode_count``,
    ``memory_mode``, ``cache`` and ``cache_model_tag`` are those of ``Model.run``: with a
    ``cache=oo_solver.condensation_cache()``, the units the design does not drive are condensed at the first point and
    read from the cache afterwards. ``problem.condensation`` says what the plan decided."""
    deck.validate_design()
    is_condensed = condensation is not None and condensation != "none"
    model = model_from_reader(deck, formulation=formulation, formulation_geometry=formulation_geometry,
                              condensation=units if is_condensed else None, max_unit_bytes=max_unit_bytes,
                              memory_bytes=memory_bytes, threads=threads)
    problem = model._optimization({name: deck.query(name) for name in _DESIGN_TABLES}, analysis, threads, memory_bytes,
                                  condensation, list(full_units), list(retained_nodes), mode_count, memory_mode, cache,
                                  cache_model_tag)
    _announce(problem.condensation or {})
    return problem


optimization_from_reader = prepare_optimization


__all__ = ["AeroModalBasis", "AeroStaticPreload", "AeroTransfer", "CondensationCache", "DesignPoint", "Model",
           "OptimizationProblem", "SolverInformation", "SolverWarning", "condensation_cache", "element_formulations",
           "kept_memory", "model_from_reader", "optimization_from_reader", "prepare_optimization",
           "release_kept_memory", "run_superelements", "set_kept_memory_beyond_peak", "set_kept_memory_limit",
           "version"]
