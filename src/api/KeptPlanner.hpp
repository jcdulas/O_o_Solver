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
// model), kept after the automatic units of the model were made with it: the first analysis of the model of the kind
// it was made for (`analysis`: a static analysis, or a trim for a model with an aerodynamic model, whose cards a static
// analysis refuses) plans its condensation with it in place of building the analysis model of the snapshot a second
// time (ModelUnits::takePlanner, condensationPlanOf).
//
// The budget is shared: the model of an element formulation (elements::FormulationModel) reserves in it what it keeps
// of its elements, and lives on in the analysis that takes the planner. That analysis therefore runs in this budget
// (runsInBudgetOf), which then outlives the planner.
//
// The planner borrows the snapshot, and serves an analysis of that snapshot alone (isOf: by the identity of the
// snapshot, since units outlive the snapshot they were made from and are given to the analyses of another snapshot of
// the same model, which may have taken the address of the first). A planner that is not taken is only released.
//
// Thread-safety: the planner is immutable once built. Ownership: owns the sink the planner borrows, and shares the
// pool and the budget; borrows the snapshot while an analysis of it uses the planner.
struct KeptPlanner
{
    KeptPlanner(const input::ModelSnapshot& snapshot, std::uint64_t memoryBytes,
                std::shared_ptr<base::ThreadPool> threads, solutions::AnalysisKind kind)
        : pool(std::move(threads)),
          budget(std::make_shared<base::MemoryBudget>(memoryBytes)),
          snapshotIdentity(snapshot.identity()),
          analysis(kind),
          planner(snapshot, *budget, pool.get(), sink, kind)
    {
        // the limit counts the kept blocks of the solver as free (availableRunBytes): they give way to this budget
        budget->yieldKeptBlocks();
    }

    // Whether an analysis given `memoryBytes` (AnalysisSettings::memoryBytes, 0: what the system has left) may run in
    // the budget of this planner: it names no memory, or the memory the planner was given.
    [[nodiscard]] bool runsInBudgetOf(std::uint64_t memoryBytes) const noexcept
    {
        return memoryBytes == 0 || memoryBytes == budget->limit();
    }

    // Whether the planner was made from `snapshot` itself, which is then alive for it to read.
    [[nodiscard]] bool isOf(const input::ModelSnapshot& snapshot) const noexcept
    {
        return snapshot.identity() == snapshotIdentity;
    }

    std::shared_ptr<base::ThreadPool> pool;
    std::shared_ptr<base::MemoryBudget> budget;
    std::uint64_t snapshotIdentity;
    solutions::AnalysisKind analysis;
    base::DiagnosticSink sink;
    solutions::CondensationPlanner planner; // after the three it borrows
};

} // namespace oos::api
