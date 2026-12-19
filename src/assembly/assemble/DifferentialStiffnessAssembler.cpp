#include "oos/assembly/assemble/DifferentialStiffnessAssembler.hpp"

#include "ElementMatrixSource.hpp"

#include "oos/base/math/Mat3.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/input/tables/RigidTable.hpp"

#include <cstddef>
#include <optional>
#include <string_view>
#include <utility>
#include <vector>

namespace oos::assembly
{

namespace
{

// The rigid elements that carry a force from one point to another as a rigid body (the class comment): those whose
// rows have an independent point with the three rotations.
[[nodiscard]] bool isRigidBodyType(std::string_view type) noexcept
{
    return type != "RigidRod" && type != "RigidInterpolation";
}

[[nodiscard]] bool hasEveryRotation(std::string_view components) noexcept
{
    return components.find('4') != std::string_view::npos && components.find('5') != std::string_view::npos &&
           components.find('6') != std::string_view::npos;
}

// Adds to `target` the differential stiffness of the rigid elements under the forces `forces` of their relations
// (the class comment, "the rigid elements"), on the rotations of their independent points.
void addRigidElements(const input::RigidTable& rigid, const DofMap& dofMap, std::span<const double> forces,
                      linalg::BlockSparseMatrix& target)
{
    const std::span<const std::int32_t> ids = rigid.ids();
    const base::DictionaryView types = rigid.types();
    const base::DictionaryView roles = rigid.roles();
    const std::span<const std::int32_t> nodes = rigid.nodeIds();
    const base::Utf8View components = rigid.components();
    const std::int64_t rowCount = rigid.rowCount();
    for (std::int64_t begin = 0; begin < rowCount;)
    {
        std::int64_t end = begin + 1;
        while (end < rowCount && ids[static_cast<std::size_t>(end)] == ids[static_cast<std::size_t>(begin)])
            ++end;
        const std::int64_t first = begin;
        begin = end;
        if (!isRigidBodyType(types[first]))
            continue;
        // The point whose six components are independent: the rotation of the body is its own.
        std::optional<std::int32_t> pivot;
        for (std::int64_t row = first; row < end && !pivot; ++row)
            if (roles[row] == "independent" && hasEveryRotation(components[row]))
                pivot = dofMap.points().findGrid(nodes[static_cast<std::size_t>(row)]);
        if (!pivot)
            continue;
        const base::Vec3 origin = dofMap.positionInBasic(*pivot);
        base::Mat3 stiffness; // on θ of the pivot, in the basic system
        bool hasForce = false;
        for (std::int64_t row = first; row < end; ++row)
        {
            if (roles[row] != "dependent")
                continue;
            const std::optional<std::int32_t> point = dofMap.points().findGrid(nodes[static_cast<std::size_t>(row)]);
            if (!point || *point == *pivot)
                continue;
            // f_p = −R_p·q_p: the force on the body, from the force of its relation on the point (its components).
            base::Vec3 local;
            for (int c = 0; c < 3; ++c)
                local[static_cast<std::size_t>(c)] = forces[static_cast<std::size_t>(dofMap.gridDof(*point, c + 1))];
            const base::Vec3 force = (-1.0) * (dofMap.cdToBasic(*point) * local);
            const base::Vec3 arm = dofMap.positionInBasic(*point) - origin;
            const double work = base::dot(force, arm);
            for (std::size_t r = 0; r < 3; ++r)
                for (std::size_t c = 0; c < 3; ++c)
                    stiffness(r, c) += (r == c ? work : 0.0) - 0.5 * (force[r] * arm[c] + arm[r] * force[c]);
            hasForce = hasForce || work != 0.0 || base::norm(force) != 0.0;
        }
        if (!hasForce)
            continue;
        // In the displacement system of the pivot: Cᵀ K C, on its rotations (DOFs 4 to 6 of its diagonal block).
        const base::Mat3 toBasic = dofMap.cdToBasic(*pivot);
        const base::Mat3 local = toBasic.transposed() * stiffness * toBasic;
        const std::int64_t block = target.pattern().findBlock(*pivot, *pivot);
        if (block < 0)
            continue;
        const std::span<double> values = target.blockValues(block);
        const auto size = static_cast<std::size_t>(target.pattern().nodeDofCount(*pivot));
        if (size < 6)
            continue;
        for (std::size_t r = 0; r < 3; ++r)
            for (std::size_t c = 0; c < 3; ++c)
                values[(3 + c) * size + 3 + r] += local(r, c); // column-major
    }
}

} // namespace

void DifferentialStiffnessAssembler::check(base::DiagnosticSink& sink) const
{
    for (const std::size_t b : m_set->batchesWith(elements::Facet::Stiffness))
    {
        const AssemblyBatch& batch = m_set->batches()[b];
        batch.family->checkDifferentialStiffness(batch.view, sink);
    }
}

void DifferentialStiffnessAssembler::assemble(const PreloadState& state, linalg::BlockSparseMatrix& target,
                                              base::ThreadPool* pool, const base::CancellationToken* cancellation) const
{
    const PreloadOnElements preload = state.onElements(*m_dofMap);
    std::vector<std::size_t> reached; // bounded by the number of card types
    for (std::size_t b = 0; b < m_set->batches().size(); ++b)
        if (preload.reaches(m_set->batches()[b]))
            reached.push_back(b);
    const ElementMatrixSource source(*m_set, std::move(reached), *m_dofMap,
                                     [&preload](std::size_t batchIndex, const AssemblyBatch& batch,
                                                elements::ElementRange range, elements::ElementMatrixBlock& block)
                                     { preload.appendDifferentialStiffness(batchIndex, batch, range, block); });
    linalg::SparseAssembler(source.sized(m_options)).assemble(
        source.elementCount(), [&source](std::size_t begin, std::size_t end, linalg::ContributionBlock& block)
        { source.writeContributions(begin, end, block); }, target, pool, cancellation);
    const input::ModelSnapshot& snapshot = m_set->index().snapshot();
    if (!state.constraintForces.empty() && snapshot.hasTable(input::TableRole::RigidElements) &&
        state.constraintForces.size() == static_cast<std::size_t>(m_dofMap->gSetSize()))
        addRigidElements(snapshot.rigidElements(), *m_dofMap, state.constraintForces, target);
}

} // namespace oos::assembly
