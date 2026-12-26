#pragma once

#include "oos/base/arrow/ContractReader.hpp"
#include "oos/input/contract/TableRole.hpp"
#include "oos/input/requests/OutputRequests.hpp"
#include "oos/input/snapshot/MaterialTemperatureField.hpp"
#include "oos/input/snapshot/OffsetDefinition.hpp"
#include "oos/input/tables/CardTable.hpp"
#include "oos/input/tables/ConstraintTable.hpp"
#include "oos/input/tables/ContactTable.hpp"
#include "oos/input/tables/CoordinateSystemTable.hpp"
#include "oos/input/tables/ElementBatch.hpp"
#include "oos/input/tables/FastenerPiercingTable.hpp"
#include "oos/input/tables/GlueLayerTable.hpp"
#include "oos/input/tables/LoadTable.hpp"
#include "oos/input/tables/MassTable.hpp"
#include "oos/input/tables/MaterialTable.hpp"
#include "oos/input/tables/NodeTable.hpp"
#include "oos/input/tables/ParamTable.hpp"
#include "oos/input/tables/RigidTable.hpp"
#include "oos/input/tables/SectionTable.hpp"
#include "oos/input/tables/SubcaseTable.hpp"
#include "oos/input/tables/UnitTable.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace oos::input
{

// The complete source inventory, including cards not represented by the analysis tables.
struct SourceCard
{
    std::string card;
    std::int64_t count = 0;
};

// The formulation the program that built the snapshot chose for the elements of one card: the neutral card name
// (ShellQuad4) and the formulation name. The element layer reads it (elements::ElementRegistry::forModel), before the
// model's <card>Formulation parameter.
struct ElementFormulationChoice
{
    std::string card;
    std::string formulation;

    friend bool operator==(const ElementFormulationChoice&, const ElementFormulationChoice&) = default;
};

// An edge of the mesh by its two grid point IDs, the lower first.
using GridEdge = std::array<std::int32_t, 2>;

// The side of an edge that a declaration names: the edge, and the shell element whose side of it is meant (0: every
// side). A side matters at an edge of three shells or more.
struct EdgeSide
{
    GridEdge grids{};
    std::int32_t elementId = 0;

    friend auto operator<=>(const EdgeSide&, const EdgeSide&) = default;
};

// A mesh line that goes on through a grid point: {from, through, to} says that, at `through`, the line of edge
// from − through goes on into edge through − to (and back); kept with from < to.
using LineContinuation = std::array<std::int32_t, 3>;
// A mesh line that ends: {from, at} says that the line of edge from − at ends at grid point `at`.
using LineEnd = std::array<std::int32_t, 2>;

// The normal of the surface declared at a grid point, from the geometry the mesh was made on: the grid point, the
// shell element whose side of the grid point is meant (0: every shell there, which needs a grid point where the
// surface does not fold), and the unit normal in the basic coordinate system. The sense of the normal plays no part.
struct SurfaceNormal
{
    std::int32_t gridId = 0;
    std::int32_t elementId = 0;
    std::array<double, 3> direction{};

    friend auto operator<=>(const SurfaceNormal&, const SurfaceNormal&) = default;
};

// The geometry declarations of the formulation that reads the surface of its shells and the skin of its solids from
// the mesh (MixedHybridFormulation, docs/mixed-hybrid-formulation-spec.md section 4.4): where the surface is smooth,
// where it folds, which mesh line goes on into which, and the normal of the surface at the grid points where the
// program knows it. Where nothing is declared the model's ShellNormalAngle decides the state of an edge, the rules of
// the reading the mesh lines, and the reading the normals. Given by the program that builds the snapshot; every list
// sorted, without repetition, each edge with its lower grid point ID first.
struct FormulationGeometry
{
    // Puts the lists in the form the snapshot keeps them in: each edge with its lower grid point ID first, each
    // continuation with its lower end first, each normal of unit length, every list sorted, without repetition.
    // Throws std::invalid_argument for an edge of one grid point, a mesh line that names a grid point twice or a
    // normal that is zero or not finite.
    void normalise();

    // Edges across which the surface (of the shells, of the skin of the solids) is smooth.
    std::vector<EdgeSide> smoothEdges;
    // Edges along which the surface folds, each keeping its own line (the rim of a cylinder closed by a flat end, the
    // edges of a block, the rim of a bore); the mesh lines that would cross one end there.
    std::vector<EdgeSide> sharpEdges;
    // Straight edges along which the surface of the shells folds.
    std::vector<GridEdge> rawEdges;
    // Shell elements whose edges are all raw: facets.
    std::vector<std::int32_t> rawElements;
    // The mesh lines declared, in place of the rules of the reading at the grid point and edge they name.
    std::vector<LineContinuation> lineContinuations;
    std::vector<LineEnd> lineEnds;
    // The normals of the surface of the shells declared at grid points, in the place of those read from the mesh
    // there. Optional: a grid point without one keeps the normal read.
    std::vector<SurfaceNormal> normals;

    friend bool operator==(const FormulationGeometry&, const FormulationGeometry&) = default;
};

// The tables of the aeroelastic model and of its direct matrix input (the DownwashMatrix and AeroPressureMatrix of a
// trim), in the order ModelSnapshot keeps them.
inline constexpr std::size_t AERO_TABLE_COUNT = 10;
inline constexpr std::array<TableRole, AERO_TABLE_COUNT> AERO_TABLE_ROLES{
    TableRole::AeroReference,  TableRole::AeroPanels,   TableRole::AeroBoxes,   TableRole::ControlSurfaces,
    TableRole::TrimCases,      TableRole::Splines,      TableRole::SplineNodes, TableRole::DirectMatrixShapes,
    TableRole::DirectMatrices, TableRole::MonitorPoints};

// The version stamps of the model a snapshot was taken from (O_o_Model: model.structure_version, which changes when
// cards are added or removed and invalidates the row-index columns; model.content_version, which changes with any
// edit), and the data contract version its tables carry (0 when none carried one).
struct ModelVersions
{
    std::int64_t structureVersion = 0;
    std::int64_t contentVersion = 0;
    std::int64_t dataContractVersion = 0;
};

// Everything the solver reads from a O_o_Model model, in one immutable object: the tables of the data
// contract, each checked against its contract and read in place. The snapshot borrows the producer's buffers: it owns
// the Arrow structures of every table (whose release lets O_o_Model free its buffers) and the owners of the borrowed
// arrays, and never copies a column it can read in place. O_o_Model's columns are copy-on-write, so an edit of the
// model after the snapshot leaves the snapshot's buffers as they were: a new snapshot is taken after an edit, and
// SnapshotDiff tells what changed.
//
// The node table is always there; the other tables are there when the snapshot was taken with them (SnapshotBuilder),
// and an accessor of an absent table throws ContractError naming the table and what it holds.
//
// Thread-safety: immutable; concurrent reads from any number of threads are safe. Ownership: owns its tables; movable,
// not copyable (share it through a std::shared_ptr). Built by SnapshotBuilder.
class ModelSnapshot
{
public:
    ModelSnapshot(const ModelSnapshot&) = delete;
    ModelSnapshot& operator=(const ModelSnapshot&) = delete;
    ModelSnapshot(ModelSnapshot&&) noexcept = default;
    ModelSnapshot& operator=(ModelSnapshot&&) noexcept = default;
    ~ModelSnapshot() = default;

    [[nodiscard]] const ModelVersions& versions() const noexcept { return m_versions; }
    // A number no other snapshot built by this process has. It tells that an object kept for later was made from
    // this snapshot and none other, where an address does not: a snapshot built after another one was released may
    // take its address.
    [[nodiscard]] std::uint64_t identity() const noexcept { return m_identity; }
    [[nodiscard]] const std::vector<SourceCard>& sourceCards() const noexcept { return m_sourceCards; }
    [[nodiscard]] const NodeTable& nodes() const noexcept { return m_nodes; }
    // The element formulations chosen by the program that built the snapshot, one per card at most, sorted by card
    // (empty: the deck's PARAMs and the defaults decide).
    [[nodiscard]] const std::vector<ElementFormulationChoice>& elementFormulations() const noexcept
    {
        return m_elementFormulations;
    }
    // The formulation the program that built the snapshot chose for the whole model ("MixedHybridFormulation"; empty:
    // the model's ElementFormulation parameter and the per-card choices decide). The element layer reads it
    // (elements::ElementRegistry::forModel).
    [[nodiscard]] const std::string& modelFormulation() const noexcept { return m_modelFormulation; }
    // Whether the model is computed in MixedHybridFormulation, by that choice or by the model parameter
    // (isMixedHybridChosen).
    [[nodiscard]] bool isMixedHybrid() const;
    // The geometry declarations of the program (FormulationGeometry); empty when the program gave none, which the
    // formulation that needs them refuses.
    [[nodiscard]] const std::optional<FormulationGeometry>& formulationGeometry() const noexcept
    {
        return m_formulationGeometry;
    }
    // The model's ModelParams OffsetDefinition (ElemOffsetsOnly, the default, when the model gives none): where the
    // mass of an offset element is (OffsetDefinition).
    [[nodiscard]] OffsetDefinition offsetDefinition() const noexcept { return m_offsetDefinition; }
    // The model's ModelParams OffsetDefinition value when O_o_Solver does not take it (offsetDefinitionOf gives
    // nothing: NoMassOffsets ...), which SupportCatalog::check refuses; empty otherwise (offsetDefinition() is then the
    // value's).
    [[nodiscard]] const std::string& unsupportedOffsetDefinition() const noexcept
    {
        return m_unsupportedOffsetDefinition;
    }
    // The names of the parameters of the model's ModelParams cards, for the run to name those no analysis reads.
    [[nodiscard]] const std::vector<std::string>& modelParameterNames() const noexcept { return m_modelParameterNames; }
    // True for a snapshot whose temperature-dependent materials (IsoMatTemperature) have been evaluated at the material
    // temperature of its subcases (solutions::MaterialTemperatures): its materials table and its IsoMat cards hold the
    // values at that temperature, or the values of their cards when no subcase selects one. The support check takes
    // the IsoMatTemperature and TableMaterial cards and the TEMPERATURE(MATERIAL) selection of such a snapshot, and
    // refuses them on another (no analysis would follow them).
    [[nodiscard]] bool hasMaterialsAtTemperature() const noexcept { return m_hasMaterialsAtTemperature; }
    // For such a snapshot whose elements are at different temperatures, the constants of the materials element by
    // element (its tables keep the values of the cards); null otherwise.
    [[nodiscard]] const std::shared_ptr<const MaterialTemperatureField>& materialTemperatureField() const noexcept
    {
        return m_materialTemperatureField;
    }

    // One batch per element card type present in the model, in the order they were given.
    [[nodiscard]] const std::vector<ElementBatch>& elementBatches() const noexcept { return m_elementBatches; }
    [[nodiscard]] const ElementBatch* findElementBatch(std::string_view card) const noexcept;
    // One table per property card type present (ShellProp, BarProp...), and per method card type
    // (LanczosEigenMethod, RealEigenMethod, BucklingEigenMethod), by the neutral card name.
    [[nodiscard]] const std::vector<CardTable>& propertyTables() const noexcept { return m_propertyTables; }
    [[nodiscard]] const CardTable* findPropertyTable(std::string_view card) const noexcept;
    [[nodiscard]] const std::vector<CardTable>& methodTables() const noexcept { return m_methodTables; }
    [[nodiscard]] const CardTable* findMethodTable(std::string_view card) const noexcept;
    // One table per material card type the elements read field by field (IsoMat, AnisoMat2D, OrthoMat2D: the card
    // tables of O_o_Model, keyed by "id"), for the constants materialsTable does not give (the transverse shear moduli
    // and expansion coefficients of an OrthoMat2D, the matrix and expansion coefficients of an AnisoMat2D).
    [[nodiscard]] const std::vector<CardTable>& materialCardTables() const noexcept { return m_materialCardTables; }
    [[nodiscard]] const CardTable* findMaterialCardTable(std::string_view card) const noexcept;
    // One table per load card type whose field formats the deck tolerance reads (PointForceLoad, ShellPressureLoad,
    // LoadCombination...: the card tables of O_o_Model with their field formats, keyed by "setId"; the
    // LoadCombination table with its "termLoad" column too).
    [[nodiscard]] const std::vector<CardTable>& loadCardTables() const noexcept { return m_loadCardTables; }
    // The card tables of the aeroelastic model (AeroBeamSpline, AeroBeamSplineBoxList, AeroBoxList,
    // AeroRigidTrimVariable ...).
    [[nodiscard]] const std::vector<CardTable>& aeroCardTables() const noexcept { return m_aeroCardTables; }
    // One table per aeroelastic card type the aero module reads field by field (AeroBeamSpline, AeroBeamSplineBoxList
    // and AeroBoxList keyed by "id": the card tables of O_o_Model).
    [[nodiscard]] const CardTable* findAeroCardTable(std::string_view card) const noexcept;

    // Whether the snapshot holds the table of a role.
    [[nodiscard]] bool hasTable(TableRole role) const noexcept;

    // The typed views; each throws ContractError when its table is absent (missingTableError).
    [[nodiscard]] const MaterialTable& materials() const;
    [[nodiscard]] const ConstraintTable& constraints() const;
    [[nodiscard]] const RigidTable& rigidElements() const;
    [[nodiscard]] const LoadTable& loads() const;
    // The load tables, or null when the snapshot was taken without them (SpcSet reads its EnforcedMotionConstr through
    // them).
    [[nodiscard]] const LoadTable* findLoads() const noexcept { return m_loads ? &*m_loads : nullptr; }
    [[nodiscard]] const SubcaseTable& subcases() const;
    [[nodiscard]] const ParamTable& params() const;
    [[nodiscard]] const UnitTable& units() const;
    [[nodiscard]] const MassTable& masses() const;
    [[nodiscard]] const OutputRequests& outputRequests() const;
    [[nodiscard]] const CoordinateSystemTable& coordinateSystems() const;
    // The ply stacks of the laminates (laminatePliesTable) and their summary (laminateSummary), read by the shells.
    [[nodiscard]] const base::ContractReader& laminatePlies() const;
    [[nodiscard]] const base::ContractReader& laminateSummary() const;
    // The section properties of BarShapeProp and BeamShapeProp (sectionsTable) and the fastener piercings (the piercing
    // points of fastenerPiercings with the shape functions of the elements pierced).
    [[nodiscard]] const SectionTable& sections() const;
    [[nodiscard]] const FastenerPiercingTable& fastenerPiercings() const;
    // The normals the ShellNormal cards give at grid points (shellNormals), or nullptr when the model has none.
    [[nodiscard]] const base::ContractReader* shellNormals() const noexcept
    {
        return m_shellNormals ? &*m_shellNormals : nullptr;
    }
    // The geometry declarations of the deck: the SurfaceEdge, SurfaceFacet and SurfaceLine cards (surfaceEdges,
    // surfaceFacets, surfaceLines), each nullptr when the model has none. The formulation that reads its geometry
    // from the mesh adds them to those of the program (formulationGeometry).
    [[nodiscard]] const base::ContractReader* surfaceEdges() const noexcept
    {
        return m_surfaceEdges ? &*m_surfaceEdges : nullptr;
    }
    [[nodiscard]] const base::ContractReader* surfaceFacets() const noexcept
    {
        return m_surfaceFacets ? &*m_surfaceFacets : nullptr;
    }
    [[nodiscard]] const base::ContractReader* surfaceLines() const noexcept
    {
        return m_surfaceLines ? &*m_surfaceLines : nullptr;
    }
    // The output stations the Bar2Stations cards give to bars (barStations), or nullptr when the model has none.
    [[nodiscard]] const base::ContractReader* barStations() const noexcept
    {
        return m_barStations ? &*m_barStations : nullptr;
    }
    // The FreeBodySupport and FreeBodySupportSet points (dofSetsTable), read through its contract by the solution
    // drivers.
    [[nodiscard]] const base::ContractReader& supports() const;
    // The connection system of the units (componentNodes, connectionList), read through
    // their contracts by the reduction module.
    [[nodiscard]] const base::ContractReader& connectionNodes() const;
    [[nodiscard]] const base::ContractReader& connectionClusters() const;
    // The contact between bodies (contactNodePairs, contactPairsTable and, when given, contactTablesTable),
    // read by the glued contact of the assembly.
    [[nodiscard]] const ContactTable& contact() const;
    // The snapshot whose sections and offsets tell which surfaces of a glued contact meet: the model as it was given.
    // This one, or for an overlay of it (a design point, a side of a sensitivity: ColumnOverlay) the snapshot the first
    // overlay was made from. Found again on the overlay, the contact would open as a design thins a sheet: its grid
    // points stay where they are, and its skin moves away from that of the other sheet.
    [[nodiscard]] const ModelSnapshot& contactModel() const noexcept
    {
        return m_contactModel ? *m_contactModel : *this;
    }
    // The interface layer of a model glued with the InterfaceLayer method, or null: the elements of its batch
    // GLUE_LAYER_CARD, which SnapshotBuilder makes.
    [[nodiscard]] const GlueLayerTable* glueLayer() const noexcept { return m_glueLayer.get(); }
    // The same with its owner, for the snapshots of a design of the model, which share it (ColumnOverlay).
    [[nodiscard]] const std::shared_ptr<const GlueLayerTable>& sharedGlueLayer() const noexcept { return m_glueLayer; }
    // The spiders of the components and the connections that touch each grid point (spiders,
    // connectionSharing), read through their contracts by the spider absorption of the reduction module.
    [[nodiscard]] const base::ContractReader& spiders() const;
    [[nodiscard]] const base::ContractReader& connectionSharing() const;
    // The DEFORM cards (deformations: setId, element, deformation), read by assembly::TemperatureField for the element
    // deformation set a subcase's DEFORM selects.
    [[nodiscard]] const base::ContractReader& deformations() const;
    // The aeroelastic model (aeroReferenceTable, aeroPanelsTable, aeroBoxesTable,
    // controlSurfacesTable, aeroTrimCasesTable, splinesTable, splineNodes) and its direct matrix input
    // (directMatrixShapes, directMatricesTable), read through their contracts by the aero module.
    [[nodiscard]] const base::ContractReader& aeroTable(TableRole role) const;

    // The terms of the loads a subcase's LOAD selects (LoadTable::termsOf): none without a set, the set alone with the
    // factor 1 without load tables. What the readers of the load tables by set (the load vectors, the inertial loads,
    // the EnforcedMotionConstr of SpcSet) go through, so that the two forms of the tables give the same loads.
    [[nodiscard]] std::vector<LoadTerm> loadTermsOf(std::optional<std::int32_t> loadSetId) const;

    // A table by name, for checks and reports that walk every table: a role name ("singlePointConstrTable"),
    // "elements/<card>", "properties/<card>", "methods/<card>", "materials/<card>", "loadCards/<card>" or
    // "aeroCards/<card>", the card by its neutral name ("properties/ShellProp"); nullptr when the snapshot has no such
    // table.
    [[nodiscard]] const base::ContractReader* findTable(std::string_view name) const;
    // The names findTable() accepts for the tables the snapshot holds, roles first, then the card tables.
    [[nodiscard]] std::vector<std::string> tableNames() const;

private:
    friend class SnapshotBuilder;
    friend class ColumnOverlay; // hands m_contactModel on

    // What SnapshotBuilder assembles; the snapshot takes it whole.
    struct Parts
    {
        ModelVersions versions;
        std::vector<SourceCard> sourceCards;
        OffsetDefinition offsetDefinition = OffsetDefinition::ElementOffsets;
        std::string unsupportedOffsetDefinition;
        std::vector<std::string> modelParameterNames;
        bool hasMaterialsAtTemperature = false;
        std::shared_ptr<const MaterialTemperatureField> materialTemperatureField;
        std::vector<ElementFormulationChoice> elementFormulations;
        std::string modelFormulation;
        std::optional<FormulationGeometry> formulationGeometry;
        std::optional<NodeTable> nodes;
        std::vector<ElementBatch> elementBatches;
        std::vector<CardTable> propertyTables;
        std::vector<CardTable> methodTables;
        std::vector<CardTable> materialCardTables;
        std::vector<CardTable> loadCardTables;
        std::vector<CardTable> aeroCardTables;
        std::optional<MaterialTable> materials;
        std::optional<ConstraintTable> constraints;
        std::optional<RigidTable> rigidElements;
        std::optional<LoadTable> loads;
        std::optional<SubcaseTable> subcases;
        std::optional<ParamTable> params;
        std::optional<UnitTable> units;
        std::optional<MassTable> masses;
        std::optional<OutputRequests> outputRequests;
        std::optional<CoordinateSystemTable> coordinateSystems;
        std::optional<base::ContractReader> laminatePlies;
        std::optional<base::ContractReader> laminateSummary;
        std::optional<SectionTable> sections;
        std::optional<base::ContractReader> shellNormals;
        std::optional<base::ContractReader> barStations;
        std::optional<base::ContractReader> surfaceEdges;
        std::optional<base::ContractReader> surfaceFacets;
        std::optional<base::ContractReader> surfaceLines;
        std::optional<FastenerPiercingTable> fastenerPiercings;
        std::optional<base::ContractReader> supports;
        std::optional<base::ContractReader> connectionNodes;
        std::optional<base::ContractReader> connectionClusters;
        std::optional<ContactTable> contact;
        std::optional<base::ContractReader> contactFaces;
        std::shared_ptr<const ModelSnapshot> contactModel;
        std::shared_ptr<const GlueLayerTable> glueLayer;
        std::optional<base::ContractReader> spiders;
        std::optional<base::ContractReader> connectionSharing;
        std::optional<base::ContractReader> deformations;
        std::array<std::optional<base::ContractReader>, AERO_TABLE_COUNT> aero;
    };

    // Precondition: parts.nodes holds a value.
    explicit ModelSnapshot(Parts parts);

    std::uint64_t m_identity = 0;
    ModelVersions m_versions;
    std::vector<SourceCard> m_sourceCards;
    OffsetDefinition m_offsetDefinition = OffsetDefinition::ElementOffsets;
    std::string m_unsupportedOffsetDefinition;
    std::vector<std::string> m_modelParameterNames;
    bool m_hasMaterialsAtTemperature = false;
    std::shared_ptr<const MaterialTemperatureField> m_materialTemperatureField;
    std::vector<ElementFormulationChoice> m_elementFormulations;
    std::string m_modelFormulation;
    std::optional<FormulationGeometry> m_formulationGeometry;
    NodeTable m_nodes;
    std::vector<ElementBatch> m_elementBatches;
    std::vector<CardTable> m_propertyTables;
    std::vector<CardTable> m_methodTables;
    std::vector<CardTable> m_materialCardTables;
    std::vector<CardTable> m_loadCardTables;
    std::vector<CardTable> m_aeroCardTables;
    std::optional<MaterialTable> m_materials;
    std::optional<ConstraintTable> m_constraints;
    std::optional<RigidTable> m_rigidElements;
    std::optional<LoadTable> m_loads;
    std::optional<SubcaseTable> m_subcases;
    std::optional<ParamTable> m_params;
    std::optional<UnitTable> m_units;
    std::optional<MassTable> m_masses;
    std::optional<OutputRequests> m_outputRequests;
    std::optional<CoordinateSystemTable> m_coordinateSystems;
    std::optional<base::ContractReader> m_laminatePlies;
    std::optional<base::ContractReader> m_laminateSummary;
    std::optional<SectionTable> m_sections;
    std::optional<base::ContractReader> m_shellNormals;
    std::optional<base::ContractReader> m_barStations;
    std::optional<base::ContractReader> m_surfaceEdges;
    std::optional<base::ContractReader> m_surfaceFacets;
    std::optional<base::ContractReader> m_surfaceLines;
    std::optional<FastenerPiercingTable> m_fastenerPiercings;
    std::optional<base::ContractReader> m_supports;
    std::optional<base::ContractReader> m_connectionNodes;
    std::optional<base::ContractReader> m_connectionClusters;
    std::optional<ContactTable> m_contact;
    std::optional<base::ContractReader> m_contactFaces;
    std::shared_ptr<const ModelSnapshot> m_contactModel; // null: this one
    std::shared_ptr<const GlueLayerTable> m_glueLayer;
    std::optional<base::ContractReader> m_spiders;
    std::optional<base::ContractReader> m_connectionSharing;
    std::optional<base::ContractReader> m_deformations;
    std::array<std::optional<base::ContractReader>, AERO_TABLE_COUNT> m_aero; // in the order of AERO_TABLE_ROLES
};

} // namespace oos::input
