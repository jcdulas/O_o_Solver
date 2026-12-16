#include "oos/assembly/assemble/PreloadState.hpp"

#include "oos/base/errors/ErrorMessage.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>

namespace oos::assembly
{

void PreloadOnElements::appendDifferentialStiffness(std::size_t batchIndex, const AssemblyBatch& batch,
                                                    elements::ElementRange range,
                                                    elements::ElementMatrixBlock& block) const
{
    if (!batch.family->facets().has(elements::Facet::Stiffness))
        return;
    // The pressures of the rows of the range.
    std::span<const elements::ElementPressure> loaded;
    if (pressures != nullptr)
    {
        const std::vector<elements::ElementPressure>& ofBatch = (*pressures)[batchIndex];
        const auto isBefore = [](const elements::ElementPressure& pressure, std::int64_t row)
        { return pressure.elementRow < row; };
        const auto first = std::lower_bound(ofBatch.begin(), ofBatch.end(), range.first, isBefore);
        const auto last = std::lower_bound(first, ofBatch.end(), range.last, isBefore);
        loaded = {first, last};
    }
    if (loaded.empty())
    {
        batch.family->computeDifferentialStiffness(batch.view, range, displacements, block);
        return;
    }
    // The two terms made apart, then row by row: the readers of a block take the matrices of a row together.
    elements::ElementMatrixBlock ofForces;
    elements::ElementMatrixBlock ofPressures;
    batch.family->computeDifferentialStiffness(batch.view, range, displacements, ofForces);
    batch.family->computeFollowerStiffness(batch.view, loaded, ofPressures);
    std::size_t f = 0;
    std::size_t p = 0;
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        for (; f < ofForces.size() && ofForces.elementRow(f) == row; ++f)
            block.append(row, ofForces.dofs(f), ofForces.matrix(f));
        for (; p < ofPressures.size() && ofPressures.elementRow(p) == row; ++p)
            block.append(row, ofPressures.dofs(p), ofPressures.matrix(p));
    }
}

PreloadOnElements PreloadState::onElements(const DofMap& dofMap) const
{
    const auto gSize = static_cast<std::size_t>(dofMap.gSetSize());
    if (displacements.size() != gSize)
        throw std::invalid_argument(
            base::concatenate({"PreloadState: expected the displacements of the static preload on the g set (",
                               std::to_string(gSize), " values), found ", std::to_string(displacements.size())}));
    // The g-set order of DofMap is that of NodalDisplacements: six values per grid point row, the scalar points, then
    // the entities of the formulation.
    elements::NodalDisplacements state =
        elements::NodalDisplacements::ofGSet(displacements, static_cast<std::size_t>(dofMap.gridCount()),
                                             static_cast<std::size_t>(dofMap.scalarCount()), &dofMap.entities());
    state.temperatures = temperatures;
    return {state, pressures};
}

} // namespace oos::assembly
