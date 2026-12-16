#include "oos/output/arrays/ContinuumStressDiscontinuities.hpp"

#include "oos/base/threading/ParallelFor.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <optional>
#include <string_view>

namespace oos::output
{

namespace
{

// The elements recovered by one task.
constexpr std::size_t RANGE_ELEMENTS = 512;
// The label of the arrays in the memory budget of the run.
constexpr const char* BUDGET_LABEL = "stress discontinuities of the continuum elements";
// The corners of an element that writes its centre row only (a three-node triangle), the first of its grid points.
constexpr std::size_t CENTRE_ONLY_CORNERS = 3;

const std::vector<std::string> COLUMNS{"vonMises", "relative"};

// The names of the six components in the stress rows of each kind of element (empty: the element does not have it).
using ComponentNames = std::array<std::string_view, STRESS_COMPONENTS>;
constexpr std::array<ComponentNames, 3> LAYOUTS{{
    {"oxx", "oyy", "ozz", "txy", "tyz", "txz"},        // the solids
    {"oxx", "oyy", "ozz", "shear", "", ""},            // the plane elements
    {"radial", "azimuthal", "axial", "shear", "", ""}, // the axisymmetric elements
}};

// One corner of an element: where it is, what it belongs to, its stress.
struct Corner
{
    std::int32_t gridId = 0;
    std::int32_t propertyId = 0;
    std::size_t element = 0; // an index in the elements of the case
    StressTensor stress{};
};

// What an element gathers from its corners: Σ vm(Δ)², Σ vm(σ*)², the largest vm(σ*), and their number.
struct CornerSums
{
    double errorSquares = 0.0;
    double stressSquares = 0.0;
    double largest = 0.0;
    std::size_t count = 0;
};

} // namespace

ContinuumStressDiscontinuities::ContinuumStressDiscontinuities(const assembly::ElementSet& set) : m_set(&set)
{
    const std::span<const assembly::AssemblyBatch> batches = set.batches();
    for (std::size_t b = 0; b < batches.size(); ++b)
    {
        if (!batches[b].family->facets().has(elements::Facet::Recovery) || batches[b].view.rowCount() == 0)
            continue;
        const std::vector<std::string> given = batches[b].family->outputColumns(elements::ElementOutput::Stresses);
        for (const ComponentNames& names : LAYOUTS)
        {
            ContinuumBatch found{b, {}};
            bool hasAll = true;
            for (std::size_t k = 0; k < STRESS_COMPONENTS; ++k)
            {
                const auto at = std::find(given.begin(), given.end(), names[k]);
                hasAll = hasAll && (names[k].empty() || at != given.end());
                found.columns[k] = names[k].empty() ? ABSENT : static_cast<std::size_t>(at - given.begin());
            }
            if (!hasAll)
                continue;
            m_batches.push_back(found);
            break;
        }
    }
}

std::vector<std::size_t> ContinuumStressDiscontinuities::batches() const
{
    std::vector<std::size_t> indices;
    for (const ContinuumBatch& continuum : m_batches)
        indices.push_back(continuum.batch);
    return indices;
}

std::vector<std::pair<std::string, elements::ElementResultBlock>> ContinuumStressDiscontinuities::recover(
    const elements::NodalDisplacements& displacements, const GridPointKindSelection& chosen,
    const assembly::ElementVolumes& volumes, StressErrorSums& sums, base::MemoryBudget& budget,
    base::ThreadPool* pool) const
{
    std::vector<std::pair<std::string, elements::ElementResultBlock>> tables;
    if (isEmpty() || !chosen.isRequested)
        return tables;

    // The stresses at the corners of every element, whatever the elements chosen: a mean takes all its neighbours.
    const std::array<elements::RecoveryOutput, 1> outputs{
        elements::RecoveryOutput::of(elements::ElementOutput::Stresses).withCorners(true)};
    std::vector<Corner> corners;
    std::vector<std::size_t> firstElements; // of each batch, in the elements of the case
    std::vector<base::MemoryReservation> reservations;
    std::size_t elementCount = 0;
    for (const ContinuumBatch& continuum : m_batches)
    {
        const assembly::AssemblyBatch& batch = m_set->batches()[continuum.batch];
        const auto rowCount = static_cast<std::size_t>(batch.view.rowCount());
        const std::span<const std::int32_t> propertyIds = batch.view.batch().propertyIds();
        const auto nodes = batch.view.batch().nodes();
        const std::size_t firstElement = elementCount;
        firstElements.push_back(firstElement);
        elementCount += rowCount;
        const std::size_t pieces = base::pieceCount(rowCount, RANGE_ELEMENTS);
        std::vector<std::vector<Corner>> cornersOfPiece(pieces);
        base::parallelFor(pool, pieces, 1,
                          [&](std::size_t first, std::size_t last)
                          {
                              for (std::size_t piece = first; piece < last; ++piece)
                              {
                                  const elements::ElementRange range{
                                      static_cast<std::int64_t>(piece * RANGE_ELEMENTS),
                                      static_cast<std::int64_t>(std::min(rowCount, (piece + 1) * RANGE_ELEMENTS))};
                                  std::array<elements::ElementResultBlock, 1> blocks;
                                  batch.family->recoverOutputs(batch.view, range, outputs, displacements, blocks);
                                  const elements::ElementResultBlock& block = blocks[0];
                                  std::vector<Corner>& mine = cornersOfPiece[piece];
                                  for (std::size_t r = 0; r < block.size();)
                                  {
                                      const std::int64_t row = block.elementRow(r);
                                      const auto at = static_cast<std::size_t>(row);
                                      Corner corner;
                                      corner.propertyId = at < propertyIds.size() ? propertyIds[at] : 0;
                                      corner.element = firstElement + at;
                                      std::optional<StressTensor> centre;
                                      bool hasCorners = false;
                                      for (; r < block.size() && block.elementRow(r) == row; ++r)
                                      {
                                          const std::span<const double> values = block.values(r);
                                          for (std::size_t k = 0; k < STRESS_COMPONENTS; ++k)
                                              corner.stress[k] =
                                                  continuum.columns[k] == ABSENT ? 0.0 : values[continuum.columns[k]];
                                          corner.gridId = block.place(r).nodeId;
                                          if (corner.gridId == 0)
                                          {
                                              centre = corner.stress;
                                              continue;
                                          }
                                          hasCorners = true;
                                          mine.push_back(corner);
                                      }
                                      if (hasCorners || !centre)
                                          continue;
                                      corner.stress = *centre;
                                      for (std::size_t c = 0; c < CENTRE_ONLY_CORNERS; ++c)
                                      {
                                          corner.gridId = nodes[row][c];
                                          mine.push_back(corner);
                                      }
                                  }
                              }
                          });
        std::size_t count = 0;
        for (const std::vector<Corner>& mine : cornersOfPiece)
            count += mine.size();
        reservations.push_back(budget.reserve(count * sizeof(Corner), BUDGET_LABEL));
        corners.reserve(corners.size() + count);
        for (std::vector<Corner>& mine : cornersOfPiece)
        {
            corners.insert(corners.end(), mine.begin(), mine.end());
            std::vector<Corner>().swap(mine);
        }
    }

    // The corners of one grid point and one property together, in the order of their elements.
    std::sort(corners.begin(), corners.end(),
              [](const Corner& a, const Corner& b)
              {
                  if (a.gridId != b.gridId)
                      return a.gridId < b.gridId;
                  return a.propertyId != b.propertyId ? a.propertyId < b.propertyId : a.element < b.element;
              });
    std::vector<CornerSums> elementSums(elementCount); // bounded by the elements
    for (std::size_t first = 0; first < corners.size();)
    {
        std::size_t last = first;
        StressTensor smoothed{};
        for (; last < corners.size() && corners[last].gridId == corners[first].gridId &&
               corners[last].propertyId == corners[first].propertyId;
             ++last)
            for (std::size_t k = 0; k < STRESS_COMPONENTS; ++k)
                smoothed[k] += corners[last].stress[k];
        for (double& value : smoothed)
            value /= static_cast<double>(last - first);
        const double smoothedVonMises = vonMisesOf(smoothed);
        for (; first < last; ++first)
        {
            StressTensor difference = corners[first].stress;
            for (std::size_t k = 0; k < STRESS_COMPONENTS; ++k)
                difference[k] -= smoothed[k];
            const double error = vonMisesOf(difference);
            CornerSums& element = elementSums[corners[first].element];
            element.errorSquares += error * error;
            element.stressSquares += smoothedVonMises * smoothedVonMises;
            element.largest = std::max(element.largest, smoothedVonMises);
            ++element.count;
        }
    }

    // The rows of the elements chosen.
    for (std::size_t i = 0; i < m_batches.size(); ++i)
    {
        const assembly::AssemblyBatch& batch = m_set->batches()[m_batches[i].batch];
        const std::span<const double> volumesOfBatch = volumes.volumesOf(m_batches[i].batch);
        tables.emplace_back(batch.family->resultElementType(false), elements::ElementResultBlock{});
        elements::ElementResultBlock& block = tables.back().second;
        block.reset(COLUMNS);
        for (std::int64_t row = 0; row < batch.view.rowCount(); ++row)
        {
            const auto at = static_cast<std::size_t>(row);
            const CornerSums& element = elementSums[firstElements[i] + at];
            const std::int32_t elementId = batch.view.elementId(row);
            if (element.count == 0 || !chosen.takes(elementId))
                continue;
            const double share = 1.0 / static_cast<double>(element.count);
            const double rootMeanSquare = std::sqrt(element.errorSquares * share);
            const std::array<double, 2> values{rootMeanSquare, discontinuityRatio(rootMeanSquare, element.largest)};
            block.append(row, elementId, {0, 1}, values);
            if (at < volumesOfBatch.size())
                sums.add(volumesOfBatch[at], element.errorSquares * share, element.stressSquares * share);
        }
    }
    return tables;
}

} // namespace oos::output
