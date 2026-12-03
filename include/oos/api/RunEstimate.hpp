#pragma once

#include "oos/api/Analyses.hpp"
#include "oos/base/diagnostics/Diagnostic.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace oos::api
{

// One part of the memory a path holds at its peak.
struct MemoryTerm
{
    std::string name;
    std::uint64_t bytes = 0;
};

// The memory one path of an analysis is estimated to need.
struct PathEstimate
{
    // false: the path has no estimate, and `note` says why (the model has no unit to condense, the analysis or the
    // solver has no estimate of this path).
    bool isEstimated = false;
    // Without an estimate: memoryBytes is what the path needs at least, a part of the run that the run itself
    // refuses to start below (the condensed path of normal modes and of buckling: the memory plan of its
    // condensation). A budget below it does not hold the run; a budget above it may not either, and `note` says
    // what the rest depends on.
    bool isLowerBound = false;
    // The smallest memory budget the path is estimated to run in (AnalysisSettings::memoryBytes): an upper bound of
    // what the run reserves at its peak when it is given no more. With isLowerBound: what it needs at least.
    std::uint64_t memoryBytes = 0;
    bool fits = false; // estimated, and memoryBytes is within RunEstimate::budgetBytes
    // What the path holds at its peak, largest first.
    std::vector<MemoryTerm> terms;
    // What the estimate leaves out or assumes; for the condensed path, its memory strategy (how its units are
    // recovered) and what another memory mode would need.
    std::string note;
};

// Whether an analysis fits the memory it may use, estimated without running it.
struct RunEstimate
{
    // The memory the run would have: AnalysisSettings::memoryBytes, or what the machine has left now.
    std::uint64_t budgetBytes = 0;
    std::int64_t dofs = 0;       // the degrees of freedom of the model
    std::int64_t solvedDofs = 0; // the equations the full path factorises
    PathEstimate full;
    PathEstimate condensed;
    // The path a run with these settings takes, and why when the solver chooses it (CondensedUnits::Automatic).
    bool isCondensedPath = false;
    std::string pathChoice;
    // Whether the run fits: the verdict of the path it takes; nothing when that path has no estimate (its note says
    // why). False too when the model of the analysis alone does not fit the budget, and when the path needs at
    // least more than the budget (PathEstimate::isLowerBound).
    std::optional<bool> fits;
    // What to do, in a sentence: the run fits; or the path that fits and the setting that takes it; or the memory
    // the smallest path needs.
    std::string advice;
    // The warnings and information of the model the estimate was made on.
    std::vector<base::Diagnostic> diagnostics;
    double seconds = 0.0; // the wall time of the estimate
};

// Estimates the memory of runAnalysis(snapshot, analysis, settings) without running it: the model of the analysis is
// built and the factorisations are analysed symbolically, but no matrix is assembled and nothing is factorised, so
// the estimate takes the time and the memory of the first stage of a run ("setup").
//
// - The full path (solutions::estimateFullPathMemory): the model, its matrices, the factorisation of the whole model
//   on one thread, the vectors and the result tables, for the four analyses; multilevel substructuring has no
//   estimate.
// - The condensed path of statics: the memory plan a condensed run makes before it condenses anything
//   (reduction::CondensedMemoryPlan), in the memory mode of the settings. It is estimated on the units the settings
//   name, and on the units the plan recommends when the settings ask no condensation, provided the model was read
//   with its component tables or the settings give automatic units.
// - The condensed path of a trim, when the settings take it: the memory plan of its condensation and of its
//   interface problem, as a static run's (the aerodynamic matrices are not counted, which the note says).
// - The condensed path of normal modes and of buckling, when the settings take it: what it needs at least
//   (PathEstimate::isLowerBound), the memory plans the run enforces before it condenses anything (the condensation
//   of its units with their mass; for buckling the condensed static solve of its preload too). Their whole has no
//   estimate: each unit keeps its fixed-interface modes up to a cut-off frequency, and their number, which sizes
//   the reduced eigenvalue problem and the recovery, is known once they are solved.
//
// An estimate is the smallest budget a path passes in; a run given more memory uses more of it (it keeps element
// matrices between its passes and factorises in the parallel order), so its RunReport::peakBudgetBytes is above the
// estimate. docs/memory-estimate.md gives the estimates beside the smallest budgets measured.
//
// Throws as runAnalysis for a model or settings a run refuses (UnsupportedCardError, SolverError). A budget too small
// for the model itself is not an error: the estimate then says that neither path fits.
[[nodiscard]] RunEstimate estimateRun(const input::ModelSnapshot& snapshot, Analysis analysis,
                                      const AnalysisSettings& settings);

} // namespace oos::api
