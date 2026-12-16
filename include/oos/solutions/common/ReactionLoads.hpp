#pragma once

#include "oos/assembly/assemble/ElementSet.hpp"
#include "oos/assembly/constraints/DeterminateSupports.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/linalg/sparse/SparsePattern.hpp"
#include "oos/solutions/sol101/StaticSubcases.hpp"

#include <functional>
#include <span>

namespace oos::solutions
{

// The supports of a static subcase whose reactions act along the edges of the elements of its formulation
// (assembly::DeterminateSupports), as the static solution finds them on the model of `set`. Empty without a
// formulation that reads supports along edges.
[[nodiscard]] assembly::DeterminateSupports determinateSupportsOf(const assembly::ElementSet& set,
                                                                  const assembly::DofMap& dofMap,
                                                                  const StaticSubcase& subcase,
                                                                  base::MemoryBudget& budget);

// Adds to `loadsG` (g set) the loads of those reactions in the subcase, which StaticLoadCases adds to its
// concentrated loads: the mechanical loads of its load set are made on `set` for them. `massPattern`: the pattern the
// mass of inertial loads is assembled on, asked only for those.
void addReactionLoads(const assembly::ElementSet& set, const assembly::DofMap& dofMap, const StaticSubcase& subcase,
                      const std::function<const linalg::SparsePattern&()>& massPattern, base::ThreadPool* pool,
                      base::MemoryBudget& budget, std::span<double> loadsG);

} // namespace oos::solutions
