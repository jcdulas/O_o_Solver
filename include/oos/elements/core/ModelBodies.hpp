#pragma once

#include <cstdint>
#include <span>
#include <vector>

namespace oos::elements
{

class SnapshotIndex;

// The bodies of a model: the sets of grid points that its elements and relations join, each free of the others. What
// the supports of a body must balance is then known from the loads of the body alone (assembly::DeterminateSupports).
//
// A body is closed when nothing but its supports can balance its loads. It is not when a scalar spring of the body
// ends at the ground, at a scalar point or at another direction or place (a force such a spring carries has a
// resultant that a rigid motion sees), or when a grid point of the body is in a multipoint constraint (an equation
// that a rigid motion may break). Nothing is closed in a model with supports of inertia relief, with a trim, or with
// an element whose grid points are not known here. Fasteners and glued contacts join every body: what they tie depends
// on the geometry and the subcase, and bodies joined in excess only leave more supports undetermined.
//
// Thread-safety: an immutable value. Ownership: owns its lists (one value per grid point).
class ModelBodies
{
public:
    static constexpr std::int32_t NO_BODY = -1;

    // The bodies of the snapshot of `index`, found on the first call. Must not be called from inside another
    // SnapshotIndex::computedOnce build of the same index.
    [[nodiscard]] static const ModelBodies& of(const SnapshotIndex& index);
    explicit ModelBodies(const SnapshotIndex& index);

    [[nodiscard]] std::int32_t count() const noexcept { return static_cast<std::int32_t>(m_isClosed.size()); }
    // The body of the grid point of each row of the node table, NO_BODY for a grid point nothing joins.
    [[nodiscard]] std::span<const std::int32_t> bodyOfGrid() const noexcept { return m_bodyOfGrid; }
    [[nodiscard]] bool isClosed(std::int32_t body) const { return m_isClosed[static_cast<std::size_t>(body)] != 0; }

private:
    std::vector<std::int32_t> m_bodyOfGrid;
    std::vector<std::uint8_t> m_isClosed; // per body
};

} // namespace oos::elements
