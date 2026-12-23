#pragma once

#include <array>
#include <optional>
#include <string_view>

namespace oos::input
{

// The tables of a model snapshot that exist once per model (the element, property and method card tables exist once
// per card type and are not roles). The name of a role is the name of the O_o_Model query or table it is taken from,
// and the name the caller hands it over with.
enum class TableRole
{
    Nodes,              // nodes: cardTable(deck, "nodes"), the grid points
    ScalarPoints,       // scalarPoints: cardTable(deck, "points"), the scalar and extra points
    Materials,          // materialsTable
    Spc,                // singlePointConstrTable
    Mpc,                // multiPointConstrTable
    RigidElements,      // rigidElementsTable
    Loads,              // loadsTable
    Pressures,          // pressureTable
    PressureFields,     // pressureFields: pressureTable(detail="fields"), a row per card and its runs (contract 55)
    LineLoads,          // lineLoadsTable
    Temperatures,       // temperatureTable
    Deformations,       // deformations: cardTable(deck, "AxialDeformationLoad"), the DEFORM cards
    InertialLoads,      // inertialLoadsTable: GravityLoad, AccelFieldLoad, AccelNodeLoad, RotationalForceLoad
    LoadCombinations,   // loadCombinationsTable: the terms of every LOAD entry
    Subcases,           // subcasesTable
    Params,             // paramsTable: the typed PARAM table
    Components,         // connectedComponents
    ComponentElements,  // connectedComponents(detail="elements")
    Boundaries,         // componentBoundaries
    LoadGroups,         // loadCaseGroups
    NonStructuralMass,  // nonStructMassTable
    OutputRequests,     // outputRequestsTable: the Case Control output requests of each subcase
    CaseSets,           // caseSetsTable: one row per member of each Case Control SET
    CoordinateSystems,  // coordsTable: the CORDij systems resolved to the basic system
    // laminatePliesTable: the ply stack of each CompProp and CompPropGlobal, the SYM option expanded
    LaminatePlies,
    LaminateSummary,    // laminateSummary: one row per laminate, with its lamination option LAM
    Sections,           // sectionsTable(types=BarShapeProp, BeamShapeProp): section properties
    ShellNormals,       // shellNormals: cardTable(deck, "ShellNormal"), the normals given at grid points
    BarStations,        // barStations: cardTable(deck, "Bar2Stations"), the output stations given to bars
    // The geometry declarations of the deck (docs/mixed-hybrid-formulation-spec.md section 4.4):
    SurfaceEdges,       // surfaceEdges: cardTable(deck, "SurfaceEdge"), the edges declared smooth, sharp or raw
    SurfaceFacets,      // surfaceFacets: cardTable(deck, "SurfaceFacet"), the shells declared raw
    SurfaceLines,       // surfaceLines: cardTable(deck, "SurfaceLine"), the mesh lines declared
    FastenerPiercings,  // fastenerPiercings: where Fastener and Weld pierce the shells (contract 60)
    // dofSetsTable(cards=FreeBodySupport, FreeBodySupportSet): the DOFs of FreeBodySupport and FreeBodySupportSet
    Supports,
    ConnectionNodes,    // componentNodes: connectedComponents(detail="nodes") (contract 34)
    ConnectionClusters, // connectionList: connectionClusters(detail="connections"), every connection (contract 40)
    ContactNodePairs,   // contactNodePairs: the grid points of glued contact
    ContactPairs,       // contactPairsTable: the pairs of contact bodies and their glue parameters
    ContactTables,      // contactTablesTable: the pairs each BCONTACT ID selects (optional)
    ContactFaces,       // contactFacesTable: the whole surfaces of the contact bodies (for the interface layer)
    // spiders: the RigidBodyStar and RigidInterpolation as spiders of a component, their eligibility (contract 34)
    Spiders,
    ConnectionSharing,  // connectionSharing: per grid point, the connections that touch it (contract 34)
    AeroReference,      // aeroReferenceTable: AERO and AeroStaticParams
    AeroPanels, // aeroPanelsTable: the AeroLiftingPanel, AeroBody, AeroMachBoxPanel, AeroStripPanel, AeroPistonPanel
                // panels
    AeroBoxes,          // aeroBoxesTable: the boxes of the doublet-lattice panels, in the basic system
    ControlSurfaces,    // controlSurfacesTable: the AeroControlSurface cards with their boxes
    TrimCases,          // aeroTrimCasesTable: the TRIM cards, one row per trim variable
    Splines,            // splinesTable: the AeroSurfaceSpline, AeroBeamSpline, their BoxList forms, AeroSplineEquation,
                        // AeroFiniteSurfaceSpline, AeroFiniteBeamSpline cards
    SplineNodes,        // splineNodes: the structural points of each spline
    DirectMatrixShapes, // directMatrixShapes: directMatricesTable(detail="matrices"), a row a matrix (contract 57)
    DirectMatrices,     // directMatricesTable(full=True): the terms of DownwashMatrix, AeroPressureMatrix,
                        // AeroWeightingMatrix, AeroWeightingFactor (contract 57)
    MonitorPoints,      // aeroMonitorPointsTable: the monitor points with the boxes, grid points and elements they sum
};

inline constexpr std::array<TableRole, 52> ALL_TABLE_ROLES{TableRole::Nodes,
                                                           TableRole::ScalarPoints,
                                                           TableRole::Materials,
                                                           TableRole::Spc,
                                                           TableRole::Mpc,
                                                           TableRole::RigidElements,
                                                           TableRole::Loads,
                                                           TableRole::Pressures,
                                                           TableRole::PressureFields,
                                                           TableRole::LineLoads,
                                                           TableRole::Temperatures,
                                                           TableRole::Deformations,
                                                           TableRole::InertialLoads,
                                                           TableRole::LoadCombinations,
                                                           TableRole::Subcases,
                                                           TableRole::Params,
                                                           TableRole::Components,
                                                           TableRole::ComponentElements,
                                                           TableRole::Boundaries,
                                                           TableRole::LoadGroups,
                                                           TableRole::NonStructuralMass,
                                                           TableRole::OutputRequests,
                                                           TableRole::CaseSets,
                                                           TableRole::CoordinateSystems,
                                                           TableRole::LaminatePlies,
                                                           TableRole::LaminateSummary,
                                                           TableRole::Sections,
                                                           TableRole::ShellNormals,
                                                           TableRole::BarStations,
                                                           TableRole::SurfaceEdges,
                                                           TableRole::SurfaceFacets,
                                                           TableRole::SurfaceLines,
                                                           TableRole::FastenerPiercings,
                                                           TableRole::Supports,
                                                           TableRole::ConnectionNodes,
                                                           TableRole::ConnectionClusters,
                                                           TableRole::ContactNodePairs,
                                                           TableRole::ContactPairs,
                                                           TableRole::ContactTables,
                                                           TableRole::ContactFaces,
                                                           TableRole::Spiders,
                                                           TableRole::ConnectionSharing,
                                                           TableRole::AeroReference,
                                                           TableRole::AeroPanels,
                                                           TableRole::AeroBoxes,
                                                           TableRole::ControlSurfaces,
                                                           TableRole::TrimCases,
                                                           TableRole::Splines,
                                                           TableRole::SplineNodes,
                                                           TableRole::DirectMatrixShapes,
                                                           TableRole::DirectMatrices,
                                                           TableRole::MonitorPoints};

// The name of a role: "singlePointConstrTable", "nodes".
[[nodiscard]] std::string_view tableName(TableRole role) noexcept;

// The role of a table name, or nothing for a name that is not a role.
[[nodiscard]] std::optional<TableRole> findTableRole(std::string_view name) noexcept;

// A brief description of an optional table for missing-table diagnostics; empty when no extra description is needed.
[[nodiscard]] std::string_view prerequisiteOf(TableRole role) noexcept;

// Whether O_o_Model gives the table of this role (rather than the caller of the snapshot): every role since data
// contract 40, which gives connectionList (every connection with its stamp). Kept for a table O_o_Model may not
// give yet in a later version of the solver.
[[nodiscard]] bool isGivenByReader(TableRole role) noexcept;

} // namespace oos::input
