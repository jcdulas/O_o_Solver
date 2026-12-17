#pragma once

#include "oos/assembly/assemble/ElementSet.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/assembly/loads/FieldPrecision.hpp"
#include "oos/assembly/loads/InertialLoads.hpp"
#include "oos/assembly/loads/LoadFamily.hpp"
#include "oos/assembly/loads/LoadSetIndex.hpp"
#include "oos/assembly/loads/PressureRows.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/ids/EntityId.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <string_view>
#include <utility>
#include <vector>

namespace oos::assembly
{

// The static load vector Pg of a load set, from the load tables of O_o_Model. A load set
// is what a subcase's LOAD selects: its terms (input::LoadTable::termsOf) are the sets whose rows make its
// loads, each with its factor (the set alone with the factor 1 when the tables expand the LOAD combinations, the rows
// of a combination then listed under its SID with its factors applied; or, when O_o_Model lists each set once,
// a LOAD entry the sets it reaches with their combined_factor); each value is the row's times its term's factor, and
// the terms are read in their order, the rows of each in table order:
// - loadsTable: PointForceLoad, PointForceLoadAlongLine, PointForceLoadNormal, PointMomentLoad,
// PointMomentLoadAlongLine, PointMomentLoadNormal
//   per grid point, the force and the moment in the basic system, scaled; they are turned into the displacement system
//   CD of the grid point (f_cd = Rᵀ·f_basic, R the CD axes in basic). ScalarPointLoad on a scalar point (its value in
//   fx);
// - the inertial loads GravityLoad, AccelFieldLoad, AccelNodeLoad, RotationalForceLoad (InertialLoads: Mgg times an
//   acceleration field; Mgg with WeightToMass applied);
// - pressureTable: ShellPressureLoad and FacePressureLoad on an element, the corner pressures scaled, through the
// pressure facet of the
//   element's family;
// - lineLoadsTable: BeamDistributedLoad on a bar or beam, p1 and p2 times the table's `scale`, through the line-load
// facet;
// - the thermal loads of a subcase with TEMPERATURE(LOAD) (addThermalLoads, the temperatures of a TemperatureField),
//   through the thermal facet of every family, batch by batch.
// The equivalent nodal loads are added in a fixed order (the terms, the rows of each table, the tables in the order
// above, the batches and their elements in order), so the vector does not depend on the threads.
//
// The loads are grouped by family (LoadFamily: concentrated, distributed, inertial; the thermal loads apart), so that
// the load basis of a static solution (LoadBasis) takes the vectors of one family at a time (addFamilyLoads), and
// reads the values the cards give in a compact form for its rank test: the concentrated loads per loaded DOF
// (concentratedEntries), the pressures and line loads per element and card value (distributedValues).
//
// A load the solver cannot apply is an error Diagnostic, nothing is ignored: a card of loadsTable outside the list
// ("load-unsupported"; RotationalForceLoad, AccelFieldLoad, AccelNodeLoad without inertialLoadsTable), a
// ShellPressureLoad or FacePressureLoad row without an element ("load-unsupported"), an element ID that no supported
// batch holds ("load-unknown-element"), a point the model does not have ("load-unknown-point"), a FORCE or MOMENT on a
// scalar point, a ScalarPointLoad or a PointsPressureLoad on a grid point that is not one ("load-bad-point"), a
// PointsPressureLoad whose points do not make a triangle or a quadrilateral of non-zero area ("load-bad-face"), a
// FacePressureLoad written as a line load (surfaceOrLine "Line": "load-unsupported"), and the element-level refusals
// of the families' load facets. A load set that no card defines is an error too ("load-unknown-set"): the set a
// subcase selects, or a set a LoadCombination combines, without a row in any table that can carry it (loadsTable,
// pressureTable, lineLoadsTable, inertialLoadsTable, temperatureTable, an EnforcedMotionConstr row of
// singlePointConstrTable) would load nothing without a word. addLoads, addFamilyLoads and checkLoads report it; a
// snapshot without load tables is not checked (nothing says which sets it has). Under a thermal load, the rigid
// elements whose card gives a thermal expansion coefficient are refused ("rigid-expansion-unsupported",
// checkThermalLoads) unless the caller adds their growth (assembly::addRigidExpansion, assembly::RigidGrowth).
//
// PointsPressureLoad (a pressure on the triangle or quadrilateral of three or four grid points, no element) is applied
// here, as the format defines it (forEachGridPressureValue); it belongs to the distributed family.
//
// Thread-safety: const methods are safe concurrently. Ownership: owns the element index (budgeted); borrows the set
// (and its snapshot) and the DOF map.
class LoadVectorBuilder
{
public:
    LoadVectorBuilder(const ElementSet& set, const DofMap& dofMap, base::MemoryBudget& budget);

    // Whether the set holds a load that needs the mass matrix (the inertial loads).
    [[nodiscard]] bool needsMass(base::EntityId loadSetId) const;

    // Adds the loads of the set to `loadsG` (one value per g-set DOF): the concentrated, distributed and inertial
    // families. `mass` is Mgg with WeightToMass applied, needed when needsMass(); an inertial load without it is
    // reported ("load-needs-mass"). Throws std::invalid_argument when the size of `loadsG` is not the g-set size.
    void addLoads(base::EntityId loadSetId, const linalg::BlockSparseMatrix* mass, std::span<double> loadsG,
                  base::MemoryBudget& budget, base::DiagnosticSink& sink) const;

    // Adds the loads of one family of the set to `loadsG` (Concentrated, Distributed or Inertial; std::invalid_argument
    // for Thermal and Enforced, which come from a TemperatureField and an SpcSet).
    void addFamilyLoads(base::EntityId loadSetId, LoadFamily family, const linalg::BlockSparseMatrix* mass,
                        std::span<double> loadsG, base::MemoryBudget& budget, base::DiagnosticSink& sink) const;

    // Adds the acceleration field of the inertial loads of the set to `accelerationsG`, the vector a whose product by
    // Mgg the inertial loads are (InertialLoads::addAccelerations). Throws std::invalid_argument when the size of
    // `accelerationsG` is not the g-set size.
    void addInertialAccelerations(base::EntityId loadSetId, std::span<double> accelerationsG,
                                  base::MemoryBudget& budget, base::DiagnosticSink& sink) const;
    // Adds to `field` the acceleration field of the inertial loads of the set where it is affine in the position
    // (InertialLoads::addAffineAcceleration).
    void addInertialAffineAcceleration(base::EntityId loadSetId, elements::BodyAcceleration& field) const;
    // The terms of the set's inertial loads (InertialLoads::termsOf: the generator of each row's field and its
    // coefficients), the inertial family's description of the load basis.
    [[nodiscard]] std::vector<InertialTerm> inertialTermsOf(base::EntityId loadSetId, base::DiagnosticSink& sink) const;

    // Reports every load of the set the solver cannot apply (the problems addLoads would report), without computing
    // the load vector of the distributed loads: the check of every case when the load basis makes only some of them.
    void checkLoads(base::EntityId loadSetId, const linalg::BlockSparseMatrix* mass, base::MemoryBudget& budget,
                    base::DiagnosticSink& sink) const;

    // Whether forces at grid points of the set are read as tractions along the edges of the shells or over the faces
    // of the solids of the element formulation (docs/mixed-hybrid-formulation-spec.md section 7): its concentrated
    // loads then change with the positions of the grid points of these edges and faces, which a force at a grid point
    // does not.
    [[nodiscard]] bool readsForcesAlongEdges(base::EntityId loadSetId) const;
    // Whether the set holds loads of a family (Concentrated, Distributed, Inertial).
    [[nodiscard]] bool hasFamilyLoads(base::EntityId loadSetId, LoadFamily family) const;

    // The terms of the loads the set selects (input::ModelSnapshot::loadTermsOf): the sets whose rows make them, each
    // with its factor, the set itself with the factor 1 first.
    [[nodiscard]] std::vector<input::LoadTerm> termsOf(base::EntityId loadSetId) const;
    // Whether the load tables list cards under the SID itself (not through its terms): every set of its own; a LOAD
    // entry only when it holds cards besides its entry (which a valid deck does not have) or the tables expand it.
    [[nodiscard]] bool holdsOwnCards(base::EntityId setId) const;

    // One value of a concentrated load on a g-set DOF (in the CD system of its grid point), as the rows of
    // loadsTable give it: a DOF may appear more than once (the values add up).
    struct DofValue
    {
        base::DofIndex dof = 0;
        double value = 0.0;
        // The precision of the value as written in the deck (FieldPrecision), NaN when not asked for or unknown.
        double precision = 0.0;
    };
    // The concentrated loads of the set, in table order (the rows the solver cannot apply are left out; addLoads
    // reports them). With `precision`, each value carries the precision of its card as written: twice half a unit of
    // the last digit of its force or moment magnitude (F and the direction N are both rounded; loadsTable gives the
    // product), the LOAD factor applied; NaN when the field format of its card is not known.
    [[nodiscard]] base::BudgetedBuffer<DofValue> concentratedEntries(base::EntityId loadSetId,
                                                                     base::MemoryBudget& budget,
                                                                     const FieldPrecision* precision = nullptr) const;

    // One value written on a distributed load card, as the load tables give it (LOAD factors applied): a corner
    // pressure of a ShellPressureLoad or FacePressureLoad (slot 0-3; on a solid, the corners of its face in
    // faceGrids), the pressure of a PointsPressureLoad (elementId 0, its grid points in faceGrids), or P1 and P2 of a
    // BeamDistributedLoad (slots 0 and 1). The equivalent nodal loads are linear in these values for a given element,
    // face, slot and variant (card, direction, CID, BeamDistributedLoad type, scale and positions), so that the rank
    // of the cases can be tested on them.
    struct CardValue
    {
        std::int32_t elementId = 0;
        std::int32_t slot = 0;
        std::string_view card;
        std::int32_t frameId = 0;
        std::array<double, 3> direction{};
        std::string_view loadType;  // BeamDistributedLoad TYPE, empty for a pressure
        std::string_view scaleType; // BeamDistributedLoad SCALE, empty for a pressure
        double x1 = 0.0;            // BeamDistributedLoad X1, or the angle of an AxisymTractionLoad
        double x2 = 0.0;
        std::array<std::int32_t, 4>
            faceGrids{};        // a face of grid points (G4 0 for a triangle): PointsPressureLoad, or a solid's face
        double value = 0.0;     // the value with the LOAD factors applied
        double scale = 1.0;     // the product of the LOAD factors (the value as written is value / scale)
        double precision = 0.0; // half a unit of its last written digit times |scale|, NaN when not asked or unknown
    };
    // The card values of the distributed loads of the set, in table order (pressures, then line loads); the loads on
    // unknown elements are left out. With `precision`, each value carries the precision of its card as written.
    [[nodiscard]] base::BudgetedBuffer<CardValue> distributedValues(base::EntityId loadSetId,
                                                                    base::MemoryBudget& budget,
                                                                    const FieldPrecision* precision = nullptr) const;

    // Reports the elements whose thermal load cannot be computed under `temperatures` (the families' checks), and,
    // with temperatures, the rigid elements that have a thermal expansion coefficient (their expansion is not
    // computed).
    // `takesRigidExpansion`: the caller adds the growth of the rigid elements (assembly::addRigidExpansion); without it
    // a rigid element with an expansion coefficient is refused.
    void checkThermalLoads(const elements::ElementTemperatures& temperatures, base::DiagnosticSink& sink,
                           bool takesRigidExpansion = false) const;
    // Adds the thermal loads of every element under `temperatures` to `loadsG`. Precondition: checkThermalLoads()
    // found no error. Throws std::invalid_argument when the size of `loadsG` is not the g-set size.
    void addThermalLoads(const elements::ElementTemperatures& temperatures, std::span<double> loadsG) const;

    // The line loads of the set (BeamDistributedLoad), per batch of the set (indexed as ElementSet::batches()), the
    // loads of one element contiguous and the elements in their batch order: what the recovery facets under line loads
    // take (ElementFamily::recoverUnderLineLoads). Loads on unknown elements are left out (addLoads() reports them).
    [[nodiscard]] std::vector<std::vector<elements::ElementLineLoad>> lineLoadsOf(base::EntityId loadSetId) const;

    // The rows of loadsTable under the SID of a load set, in table order: with tables that expand the LOAD
    // combinations, a combination's rows (each gives the elementary set of its card, source_sid, and the product of
    // the LOAD factors, scale), read by the load basis of such tables (StaticLoadCases); when each set is listed once,
    // the set's own cards only (its terms make a combination's loads: termsOf).
    [[nodiscard]] std::span<const std::int64_t> loadTableRowsOf(base::EntityId loadSetId) const
    {
        return m_loadRows.rowsOf(loadSetId);
    }
    // The card column of loadsTable, read once (empty without load tables).
    [[nodiscard]] const base::DictionaryView& loadTableCards() const noexcept { return m_loadCards; }
    // Whether a load set has line loads (BeamDistributedLoad: lineLoadsTable, which the loads table does not list), its
    // terms'.
    [[nodiscard]] bool hasLineLoads(base::EntityId loadSetId) const;
    // The family of a load card of loadsTable (FORCE: concentrated, FacePressureLoad: distributed, GravityLoad:
    // inertial); nothing for a card outside the families (refused by addLoads).
    [[nodiscard]] static std::optional<LoadFamily> familyOfCard(std::string_view card);

    // The batch and row of an element of the set, by ID; nothing when no batch of the set holds it.
    struct ElementLocation
    {
        std::int32_t elementId = 0;
        std::int32_t batchIndex = 0;
        std::int64_t row = 0;
    };
    [[nodiscard]] std::optional<ElementLocation> findElement(std::int32_t elementId) const;
    // A PointsPressureLoad on a face of an element of the element formulation (FormulationModel::faceOf): the
    // pressure of that element (uniform, of the sign the face gives), and its batch; empty otherwise.
    struct FormulationPressure
    {
        std::size_t batchIndex = 0;
        elements::ElementPressure pressure;
    };
    [[nodiscard]] std::optional<FormulationPressure> formulationPressureOf(const PressureRow& row) const;

    // The pressures (ShellPressureLoad, FacePressureLoad) and line loads (BeamDistributedLoad) of a load set on
    // elements, per batch of the set, in the order of the table rows, as addLoads applies them (the PointsPressureLoads
    // on the faces of grid points left out; the rows it cannot apply reported into `sink`). They borrow the load tables
    // of the set's snapshot. The sensitivities difference them element by element.
    struct ElementDistributedLoads
    {
        std::vector<std::vector<elements::ElementPressure>> pressures;
        std::vector<std::vector<elements::ElementLineLoad>> lineLoads;
    };
    [[nodiscard]] ElementDistributedLoads elementDistributedLoads(base::EntityId loadSetId,
                                                                  base::DiagnosticSink& sink) const;
    // Whether the set has a pressure applied to grid points alone (a PointsPressureLoad on no face of the formulation).
    [[nodiscard]] bool hasGridPressure(base::EntityId loadSetId) const;

    // Adds to `loadsG` the concentrated loads of the set that act at their grid point alone: without those the
    // formulation reads along the edges of its shells (readsForcesAlongEdges).
    void addPointLoads(base::EntityId loadSetId, std::span<double> loadsG) const;

private:
    void addConcentratedLoads(base::EntityId loadSetId, std::span<double> loadsG, base::DiagnosticSink& sink) const;
    void addInertialLoads(base::EntityId loadSetId, const linalg::BlockSparseMatrix* mass, std::span<double> loadsG,
                          base::MemoryBudget& budget, base::DiagnosticSink& sink) const;
    // Calls visit(dof, value, row, term) for each value of the concentrated loads of the set (`row` the row of
    // loadsTable, `term` the term it was reached through, its factor applied to `value`), in the order of the terms
    // and the rows; reports into `sink` the rows it cannot apply, named by the set of their card.
    template <typename Visit>
    void forEachConcentratedValue(base::EntityId loadSetId, base::DiagnosticSink& sink, Visit&& visit) const;
    // The forces at grid points of the own rows of a load set that the formulation reads as tractions along the edges
    // of its shells or over the faces of its solids (elements::FormulationModel::readForcesAlongEdges;
    // docs/mixed-hybrid-formulation-spec.md section 7): the rows of loadsTable whose force is read so, increasing, the
    // loads that replace these forces (with the factor 1) and the count of edges read. The forces of a set are read
    // together, whatever combination brings the set: the reading is kept for the builder's life. Beside them, the
    // forces the formulation leaves as concentrated forces on its shells
    // (FormulationModel::EdgeForceReading::isConcentrated): their count and the first of their rows (−1 without one),
    // for the information given to the user.
    struct EdgeForces
    {
        std::vector<std::int64_t> rows;
        std::vector<std::pair<base::DofIndex, double>> loads;
        std::size_t edgeCount = 0;
        // The same for the moments (the rows of a moment card have no force, and those of a force card no moment).
        std::vector<std::int64_t> momentRows;
        std::vector<std::pair<base::DofIndex, double>> momentLoads;
        std::size_t momentEdgeCount = 0;
        std::size_t concentratedMomentCount = 0;
        std::int64_t firstConcentratedMomentRow = -1;
        std::size_t concentratedCount = 0;
        std::int64_t firstConcentratedRow = -1;
        // Of `rows`, those read over the faces of the solids: their count, the first one and the count of faces.
        std::size_t onFaceCount = 0;
        std::int64_t firstOnFaceRow = -1;
        std::size_t faceCount = 0;
        // The forces left at grid points of the solids.
        std::size_t onSolidCount = 0;
        std::int64_t firstOnSolidRow = -1;
    };
    // Empty without a formulation that reads forces along edges.
    [[nodiscard]] std::shared_ptr<const EdgeForces> edgeForcesOf(base::EntityId setId) const;
    void addPressures(base::EntityId loadSetId, std::span<double> loadsG, base::DiagnosticSink& sink) const;
    // Calls visit(dof, value) for each nodal load of the PointsPressureLoad rows of the set (pressures on the faces of
    // grid points), in table order; reports into `sink` the rows it cannot apply.
    template <typename Visit>
    void forEachGridPressureValue(base::EntityId loadSetId, base::DiagnosticSink& sink, Visit&& visit) const;
    // The pressures of the set per batch, in the order of the table rows (the PointsPressureLoad rows left to
    // forEachGridPressureValue).
    [[nodiscard]] std::vector<std::vector<elements::ElementPressure>> collectPressures(
        base::EntityId loadSetId, base::DiagnosticSink& sink) const;
    // The pressure of one row on its element (`location`) with the factor 1 (collectPressures).
    [[nodiscard]] elements::ElementPressure elementPressureOf(const PressureRow& row,
                                                              const ElementLocation& location) const;
    void addLineLoads(base::EntityId loadSetId, std::span<double> loadsG, base::DiagnosticSink& sink) const;
    // Whether a table that can carry a load set has a row under the SID itself (not through its terms): a load card
    // (holdsOwnCards), a temperature card or an enforced displacement.
    [[nodiscard]] bool isDefinedSet(base::EntityId setId) const;
    // Reports ("load-unknown-set") the load set `loadSetId` when no card defines it, and the sets its LoadCombination
    // combines that no card defines.
    void reportUndefinedSets(base::EntityId loadSetId, base::DiagnosticSink& sink) const;
    // The line loads of the set per batch, in the order of the table rows.
    [[nodiscard]] std::vector<std::vector<elements::ElementLineLoad>> collectLineLoads(
        base::EntityId loadSetId, base::DiagnosticSink& sink) const;

    const ElementSet* m_set;
    const DofMap* m_dofMap;
    base::BudgetedBuffer<ElementLocation> m_elements; // sorted by elementId
    // The rows of loadsTable, pressureTable (in its form: PressureRows) and lineLoadsTable by load set (empty
    // without load tables).
    LoadSetIndex m_loadRows;
    PressureRows m_pressures;
    LoadSetIndex m_lineLoadRows;
    // The sets whose rows of loadsTable hold a concentrated card, increasing (hasFamilyLoads): the family of a set is
    // asked for every case that takes it, never by a pass over its rows (the cabin pressure's set in each
    // of 6 000 LOAD entries).
    base::BudgetedBuffer<std::int32_t> m_concentratedSets;
    // The sets with rows in temperatureTable, and those with EnforcedMotionConstr rows in singlePointConstrTable,
    // increasing (isDefinedSet; bounded by the sets of the model).
    std::vector<base::EntityId> m_temperatureSets;
    std::vector<base::EntityId> m_enforcedSets;
    // The text columns, read once: a read checks every index of the column, which per load set would make the
    // assembly of thousands of load sets quadratic.
    base::DictionaryView m_loadCards;
    base::DictionaryView m_lineCards;
    base::DictionaryView m_lineLoadTypes;
    base::DictionaryView m_lineScaleTypes;
    std::optional<InertialLoads> m_inertial; // built last: it borrows m_loadRows
    // The readings of edgeForcesOf by load set, under a lock (the load cases of a run ask from several threads).
    struct EdgeForceCache;
    std::shared_ptr<EdgeForceCache> m_edgeForces;
};

} // namespace oos::assembly
