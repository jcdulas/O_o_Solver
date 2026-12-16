#pragma once

#include "oos/assembly/assemble/ElementSet.hpp"
#include "oos/assembly/assemble/ElementVolumes.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/elements/core/ElementFamily.hpp"
#include "oos/elements/core/ElementResultBlock.hpp"
#include "oos/output/arrays/ShellGridPointStresses.hpp"
#include "oos/output/arrays/StressTensor.hpp"

#include <array>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace oos::output
{

// The discontinuity of the stresses of the continuum elements: the solids, the plane elements and the axisymmetric
// elements (an error indicator of the kind of Zienkiewicz and Zhu; ShellGridPointStresses makes that of the shells).
//
// The smoothed stress at a grid point is the mean, component by component, of the stresses the elements around it have
// at that corner, over the elements of one property: where two properties meet, the stresses jump (another material
// or another thickness) and nothing is averaged across. The elements of one property write their stresses in the same
// axes (the material system of SolidProp is the basic system or one rectangular system; the plane elements write
// theirs in the basic system, the axisymmetric elements in the cylindrical one), so the components compare. An element
// that writes its centre row only (the three-node plane triangles, of uniform stress) has that stress at its corners.
// The mid-side nodes carry no stress and take no part.
//
// With Δ the difference between the stress of an element at a corner and the smoothed stress there, and vm(·) the von
// Mises value, an element row has
//   - `vonMises`: the root of the mean over its corners of vm(Δ)²;
//   - `relative`: that value over the largest von Mises value of the smoothed stresses at its corners.
//
// Memory: the stresses of the corners of one case (about 70 bytes per corner) are reserved in the budget before they
// are allocated.
//
// Thread-safety: immutable; recover() is const and uses the pool given, with the same bits whatever its threads.
// Ownership: borrows the element set.
class ContinuumStressDiscontinuities
{
public:
    explicit ContinuumStressDiscontinuities(const assembly::ElementSet& set);

    // Whether the set has no continuum element.
    [[nodiscard]] bool isEmpty() const noexcept { return m_batches.empty(); }
    // The batches (ElementSet::batches) it reads.
    [[nodiscard]] std::vector<std::size_t> batches() const;

    // The rows of the elements `chosen` takes for one case: one block per batch, under its element type. Each element
    // written adds its part to `sums`, weighted by its volume. Throws MemoryBudgetError when the stresses of the
    // case do not fit.
    [[nodiscard]] std::vector<std::pair<std::string, elements::ElementResultBlock>> recover(
        const elements::NodalDisplacements& displacements, const GridPointKindSelection& chosen,
        const assembly::ElementVolumes& volumes, StressErrorSums& sums, base::MemoryBudget& budget,
        base::ThreadPool* pool = nullptr) const;

private:
    // The place in a stress row of each component of a StressTensor; ABSENT for a shear the element does not have.
    static constexpr std::size_t ABSENT = static_cast<std::size_t>(-1);
    struct ContinuumBatch
    {
        std::size_t batch = 0;
        std::array<std::size_t, STRESS_COMPONENTS> columns{};
    };

    const assembly::ElementSet* m_set;
    std::vector<ContinuumBatch> m_batches;
};

} // namespace oos::output
