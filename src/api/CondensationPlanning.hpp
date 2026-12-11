#pragma once

#include "oos/api/Analyses.hpp"
#include "oos/base/diagnostics/Diagnostic.hpp"
#include "oos/base/ids/EntityId.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/elements/core/SnapshotIndex.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"
#include "oos/reduction/plan/CondensationPlan.hpp"
#include "oos/solutions/common/FullPathMemory.hpp"
#include "oos/solutions/common/RunCatalog.hpp"

#include <memory>
#include <span>
#include <string>
#include <vector>

// The planning of the condensed path of an analysis from the settings of the API (CondensationSettings): shared by the
// analyses (Analyses.cpp) and by the design problem of an optimisation (Optimization.cpp). Internal to the api module.

namespace oos::api
{

struct KeptPlanner;

// The condensation of an analysis as its settings asked for it: the plan, and what the solver chose when it was left
// the choice of the path (CondensedUnits::Automatic).
struct PlannedCondensation
{
    std::shared_ptr<const reduction::CondensationPlan> plan; // null: no condensation asked
    bool isPathChosen = false;                               // the solver chose between the paths
    bool isFullPathChosen = false;
    std::string pathChoice; // why, in a sentence (solutions::PathChoice::reason)

    // The plan the analysis runs on: none on the full path.
    [[nodiscard]] std::shared_ptr<const reduction::CondensationPlan> forAnalysis() const
    {
        return isFullPathChosen ? nullptr : plan;
    }
};

// The condensation of the settings for `analysis`, planned on the snapshot; no plan for the full path. `retained` are
// points the analysis keeps on the boundaries of their units beside the settings'. The diagnostics of the plan's own
// analysis model go to `diagnostics`, the index of the snapshot it made to `index` (StaticOptions::snapshotIndex).
// `isOptimisation`: the plan serves the design points of an optimisation, whose path the solver chooses by the size
// of the model (solutions::PathAnalysis::Optimisation), not by the cost of one analysis.
// `kept`: the planner the automatic units of the settings were made with (takeKeptPlanner), which then plans in the
// place of a new one; null: none.
// Throws SolverError for settings the model cannot meet (no component table, a unit or a point it does not have).
[[nodiscard]] PlannedCondensation condensationPlanOf(const input::ModelSnapshot& snapshot,
                                                     solutions::AnalysisKind analysis,
                                                     const AnalysisSettings& analysisSettings,
                                                     std::span<const base::EntityId> retained,
                                                     base::MemoryBudget& budget, base::ThreadPool* pool,
                                                     std::vector<base::Diagnostic>& diagnostics,
                                                     std::shared_ptr<const elements::SnapshotIndex>& index,
                                                     std::shared_ptr<const KeptPlanner> kept = nullptr,
                                                     bool isOptimisation = false);

// The run whose full path is estimated (solutions::estimateFullPathMemory), from the settings of the API: shared
// by the estimate of a run (estimateRun) and by the automatic choice of its path, so that both read one figure.
// `modelBytes`: what the model of the analysis holds in its budget (FullPathRequest::modelBytes).
[[nodiscard]] solutions::FullPathRequest fullPathRequestOf(solutions::AnalysisKind analysis,
                                                           const AnalysisSettings& settings, std::size_t threadCount,
                                                           std::uint64_t modelBytes);

// The planner the automatic units of the settings were made with, taken for `analysis` of `snapshot`
// (ModelUnits::takePlanner): that of a static analysis or a trim that asks a condensation on those units; null for
// another analysis, without automatic units, or once taken. Its analysis model is that of the analysis it was made for
// (KeptPlanner::analysis) on the snapshot of the units: a planner made for another analysis, or from another snapshot
// than `snapshot` (the units of one snapshot given to the analyses of another snapshot of the same model), is released
// without being read, and null is given.
[[nodiscard]] std::shared_ptr<const KeptPlanner> takeKeptPlanner(const CondensationSettings& settings,
                                                                 solutions::AnalysisKind analysis,
                                                                 const input::ModelSnapshot& snapshot);

// The diagnostics of the plan's own analysis model that the run does not report again, added to the run's.
void addPlanDiagnostics(std::vector<base::Diagnostic>& diagnostics, std::vector<base::Diagnostic>& planDiagnostics);

// What the plan decided, for the caller; with the full path chosen by the solver, every unit is kept full.
[[nodiscard]] CondensationSummary summaryOf(const PlannedCondensation& planned);

} // namespace oos::api
