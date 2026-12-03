#pragma once

#include "oos/base/ids/EntityId.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/linalg/ordering/NodeGraph.hpp"

#include <compare>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace oos::reduction
{

// A relation that makes DOFs dependent: a rigid element or a fastener's internal constraint (by its element ID), an
// MPC set (by its set ID), or the glue equations of one glued grid point (glueRelationKey).
struct RelationKey
{
    bool isMpc = false;
    base::EntityId id = 0;
    // A relation of the element formulation (a tie or an observer relation, assembly::FormulationRelations): one per
    // dependent node, `id` its ID (assembly::DofMap::nodeIdOf), so that each is eliminated inside its unit or at the
    // interface on its own (formulationRelationKey).
    bool isFormulation = false;

    [[nodiscard]] auto operator<=>(const RelationKey&) const = default;
};

// The relation of the element formulation that makes DOFs of the node of this ID dependent.
[[nodiscard]] constexpr RelationKey formulationRelationKey(base::EntityId dependentNodeId) noexcept
{
    return RelationKey{false, dependentNodeId, true};
}

// The relation of the glue equations of one glued grid point (glued contact: assembly::GlueConstraints, one
// relation per glued point, a point being glued once): keyed by the point's ID made negative, −(1 + nodeId). Element,
// set and grid IDs are positive in the input format, so the key never collides with a rigid element, a fastener or an
// MPC set, and a glue equation can be eliminated inside a unit or at the interface point by point
// (solutions::GlueUnitCheck).
[[nodiscard]] constexpr RelationKey glueRelationKey(base::EntityId gluedNodeId) noexcept
{
    return RelationKey{false, -1 - gluedNodeId};
}
[[nodiscard]] constexpr bool isGlueRelation(const RelationKey& key) noexcept
{
    return !key.isMpc && !key.isFormulation && key.id < 0;
}

// The DOFs of a point that a relation makes dependent, and the points they depend on (the terms of their rows of Gm,
// chains of relations resolved).
struct DependentPoint
{
    std::int32_t node = 0;
    RelationKey relation;
    std::int32_t dofCount = 0;
    std::vector<std::int32_t> independentNodes; // sorted; bounded by the relation
};

// The nodes of the entities of each element of a formulation with entities (the edges, faces and interiors of the
// mixed hybrid formulation, assembly::DofMap; docs/mixed-hybrid-formulation-spec.md section 5.11). The units of the
// reader are made of elements and grid points: a unit takes the entity nodes of its elements, an entity node its
// elements share with another unit or with a connection is on its boundary, and so is a node whose constraints some
// subcases only have (`varyingNodes`: its derived supports, the formulation's relations or excluded DOFs on it).
struct ElementEntityNodes
{
    std::vector<base::EntityId> elementIds; // sorted, distinct
    std::vector<std::size_t> offsets;       // elementIds.size() + 1
    std::vector<std::int32_t> nodes;        // each element's entity nodes, sorted
    std::vector<std::int32_t> varyingNodes; // sorted

    // The entity nodes of an element (none for an element of no entity).
    [[nodiscard]] std::span<const std::int32_t> of(base::EntityId elementId) const noexcept;
};

// The structure the cost estimates are computed on, before any matrix is assembled (every large allocation is
// accounted against the budget before it is made, from the symbolic analysis): the node graph of the model
// (the couplings of the element matrices and of the eliminated dependent DOFs, as the stiffness pattern has them),
// and per node its ID, its DOFs and its position (for the nested dissection).
//
// Three counts of DOFs, because a relation is eliminated where it belongs (a relation absorbed into a unit inside
// the unit, before the condensation; a relation of the connection system at the interface), and because a DOF that
// nothing stiffens is held where its point is solved. So:
// - unconstrainedDofCounts: the DOFs not constrained in every subcase;
// - freeDofCounts: those that no relation makes dependent either;
// - solvedDofCounts: the free DOFs an element acts on or a relation reaches, which are those a factorisation
//   holds: the others are held by the grid point singularity processor of the analysis (the three rotations of a
//   grid point of solids alone). They are the DOFs of the interface problem and of the full path;
// - unitDofCount(): the DOFs of a unit at a point, the unconstrained DOFs less those made dependent by relations
//   eliminated inside it (every relation but those of the connection system): the dependent DOFs of a relation of
//   the connection system (the legs of a RigidBodyStar whose reference is a connection-only point) are boundary DOFs
//   of their unit;
// - unitEquationCount(): the equations of a unit at a point, its unitDofCount() less the free DOFs on which
//   nothing acts: an interior point has them held by the unit (reduction::UnitSystem step 3b), a boundary point
//   does not bring them (UnitDofRole::Unused).
// The solved DOFs are read from the elements and the relations (which components they act on), the singularity
// processor decides on the values: a DOF counted here may be held in the analysis (the rotation about the normal of
// a flat mesh of shells, a rotation with inertia and no stiffness), never the reverse, so the estimates made on
// these counts are upper bounds.
//
// Thread-safety: immutable. Ownership: borrows the graph and the arrays, which must outlive it; owns the index of IDs
// and the dependent points (their number is bounded by the dependent DOFs of the model: a std::vector, built once).
class PlanGraph
{
public:
    // The DOF counts of each node (PlanGraph).
    struct DofCounts
    {
        std::span<const std::int32_t> unconstrained;
        std::span<const std::int32_t> free;
        std::span<const std::int32_t> solved;
    };

    // nodeIds, the three counts and positions: one entry per node of `graph`; dependents sorted by node then relation.
    // Throws std::invalid_argument on a size mismatch, a node whose counts are not 0 <= solved <= free <=
    // unconstrained <= 6, an ID given twice, unsorted dependents.
    // `entityNodes`: the entity nodes of the elements, null for a model without entities.
    PlanGraph(const linalg::NodeGraph& graph, std::span<const base::EntityId> nodeIds, const DofCounts& dofCounts,
              std::span<const base::Vec3> positions, std::vector<DependentPoint> dependents,
              std::shared_ptr<const ElementEntityNodes> entityNodes = nullptr);

    [[nodiscard]] const linalg::NodeGraph& graph() const noexcept { return *m_graph; }
    [[nodiscard]] std::span<const base::EntityId> nodeIds() const noexcept { return m_nodeIds; }
    [[nodiscard]] std::span<const std::int32_t> unconstrainedDofCounts() const noexcept
    {
        return m_unconstrainedDofCounts;
    }
    [[nodiscard]] std::span<const std::int32_t> freeDofCounts() const noexcept { return m_freeDofCounts; }
    [[nodiscard]] std::span<const std::int32_t> solvedDofCounts() const noexcept { return m_solvedDofCounts; }
    [[nodiscard]] std::span<const base::Vec3> positions() const noexcept { return m_positions; }
    // The dependent DOFs of a node, by relation.
    [[nodiscard]] std::span<const DependentPoint> dependentsOf(std::int32_t node) const noexcept;
    // Every dependent point, sorted by node then relation (a plan graph with some relations freed is made from them:
    // the RigidInterpolation absorbed into a unit).
    [[nodiscard]] std::span<const DependentPoint> dependents() const noexcept { return m_dependents; }
    // The DOFs a unit holds at a node: the unconstrained ones less those made dependent by a relation that is not
    // one of interfaceRelations (sorted: the relations of the connection system).
    [[nodiscard]] std::int32_t unitDofCount(std::int32_t node,
                                            std::span<const RelationKey> interfaceRelations) const noexcept;
    // The equations of a unit at a node: unitDofCount() less its free DOFs on which nothing acts.
    [[nodiscard]] std::int32_t unitEquationCount(std::int32_t node,
                                                 std::span<const RelationKey> interfaceRelations) const noexcept;
    // The node of a grid or scalar point ID (or of an entity node's, assembly::DofMap::nodeIdOf), or nothing.
    [[nodiscard]] std::optional<std::int32_t> nodeOf(base::EntityId nodeId) const noexcept;
    // The entity nodes of the elements (null without entities).
    [[nodiscard]] const ElementEntityNodes* entityNodes() const noexcept { return m_entityNodes.get(); }
    [[nodiscard]] const std::shared_ptr<const ElementEntityNodes>& sharedEntityNodes() const noexcept
    {
        return m_entityNodes;
    }

private:
    const linalg::NodeGraph* m_graph;
    std::span<const base::EntityId> m_nodeIds;
    std::span<const std::int32_t> m_unconstrainedDofCounts;
    std::span<const std::int32_t> m_freeDofCounts;
    std::span<const std::int32_t> m_solvedDofCounts;
    std::span<const base::Vec3> m_positions;
    std::vector<DependentPoint> m_dependents;
    std::vector<std::pair<base::EntityId, std::int32_t>> m_index; // (ID, node), sorted
    std::shared_ptr<const ElementEntityNodes> m_entityNodes;
};

} // namespace oos::reduction
