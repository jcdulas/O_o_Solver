#include "oos/assembly/assemble/PreloadState.hpp"

#include "oos/base/errors/ErrorMessage.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>

namespace oos::assembly
{

bool PreloadOnElements::reaches(const AssemblyBatch& batch) const noexcept
{
    const elements::FacetSet facets = batch.family->facets();
    return facets.has(elements::Facet::Stiffness) || (centrifugal != nullptr && facets.has(elements::Facet::Mass));
}

void PreloadOnElements::appendDifferentialStiffness(std::size_t batchIndex, const AssemblyBatch& batch,
                                                    elements::ElementRange range,
                                                    elements::ElementMatrixBlock& block) const
{
    const elements::FacetSet facets = batch.family->facets();
    const bool hasForces = facets.has(elements::Facet::Stiffness);
    const bool isPulled = centrifugal != nullptr && facets.has(elements::Facet::Mass);
    // The pressures of the rows of the range.
    std::span<const elements::ElementPressure> loaded;
    if (hasForces && pressures != nullptr)
    {
        const std::vector<elements::ElementPressure>& ofBatch = (*pressures)[batchIndex];
        const auto isBefore = [](const elements::ElementPressure& pressure, std::int64_t row)
        { return pressure.elementRow < row; };
        const auto first = std::lower_bound(ofBatch.begin(), ofBatch.end(), range.first, isBefore);
        const auto last = std::lower_bound(first, ofBatch.end(), range.last, isBefore);
        loaded = {first, last};
    }
    if (loaded.empty() && !isPulled)
    {
        if (hasForces)
            batch.family->computeDifferentialStiffness(batch.view, range, displacements, block);
        return;
    }
    // The terms made apart, then row by row: the readers of a block take the matrices of a row together.
    std::array<elements::ElementMatrixBlock, 3> terms;
    if (hasForces)
        batch.family->computeDifferentialStiffness(batch.view, range, displacements, terms[0]);
    if (!loaded.empty())
        batch.family->computeFollowerStiffness(batch.view, loaded, terms[1]);
    if (isPulled)
    {
        elements::MassOptions options;
        options.formulation = centrifugal->formulation;
        if (centrifugal->shares != nullptr)
            options.addedNonStructuralMass = centrifugal->shares->sharesOf(batchIndex);
        batch.family->computeCentrifugalStiffness(batch.view, range, options, centrifugal->gradient, terms[2]);
    }
    std::array<std::size_t, 3> next{};
    for (std::int64_t row = range.first; row < range.last; ++row)
        for (std::size_t t = 0; t < terms.size(); ++t)
            for (std::size_t& k = next[t]; k < terms[t].size() && terms[t].elementRow(k) == row; ++k)
                block.append(row, terms[t].dofs(k), terms[t].matrix(k));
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
    return {state, pressures, centrifugal};
}

} // namespace oos::assembly
