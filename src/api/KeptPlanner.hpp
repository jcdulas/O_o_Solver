#pragma once

#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"
#include "oos/solutions/common/CondensationPlanner.hpp"

#include <cstdint>
#include <memory>

namespace oos::api
{

// The condensation planner of a model with what it lives on (its pool, its budget, the diagnostics of its analysis
// model), kept after the automatic units of the model were made with it: the first static analysis of the model
// plans its condensation with it in place of building the analysis model of the snapshot a second time
// (ModelUnits::takePlanner, condensationPlanOf).
//
// Thread-safety: the planner is immutable once built. Ownership: owns the budget and the sink the planner borrows, and
// shares the pool; borrows the snapshot, which the caller keeps alive.
struct KeptPlanner
{
    KeptPlanner(const input::ModelSnapshot& snapshot, std::uint64_t memoryBytes,
                std::shared_ptr<base::ThreadPool> threads)
        : pool(std::move(threads)), budget(memoryBytes), planner(snapshot, budget, pool.get(), sink)
    {
    }

    std::shared_ptr<base::ThreadPool> pool;
    base::MemoryBudget budget;
    base::DiagnosticSink sink;
    solutions::CondensationPlanner planner; // after the three it borrows
};

} // namespace oos::api
