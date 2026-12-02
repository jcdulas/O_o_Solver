#pragma once

#include "oos/api/Analyses.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/reduction/plan/CondensationPlan.hpp"
#include "oos/solutions/common/RunCatalog.hpp"
#include "oos/solutions/sol101/StaticSolution.hpp"

#include <cstdint>
#include <memory>

// What a run and its estimate both read of the settings of the API (Analyses.cpp, RunEstimate.cpp). Internal to the
// api module.

namespace oos::api
{

[[nodiscard]] solutions::AnalysisKind kindOf(Analysis analysis);

// The budget of the run: what the caller gives, or the memory left (in WebAssembly, what the module's memory may still
// grow to).
[[nodiscard]] std::uint64_t budgetBytes(const AnalysisSettings& settings);

// The settings `analysis` does not take (an eigenvalue solver for statics or a trim, external units or envelopes for
// another analysis than statics, an eigenvalue solver beside a condensation): SolverError, before anything is built.
void refuseSettings(Analysis analysis, const AnalysisSettings& settings);

// The options of the static solution for the settings, on `plan` (null: the full path). The external units reserve
// their matrices in `budget`.
[[nodiscard]] solutions::StaticOptions staticOptionsOf(const AnalysisSettings& settings,
                                                       std::shared_ptr<const reduction::CondensationPlan> plan,
                                                       base::MemoryBudget& budget, base::ThreadPool* pool);

} // namespace oos::api
