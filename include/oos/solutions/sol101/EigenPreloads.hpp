#pragma once

#include "oos/assembly/assemble/PreloadState.hpp"
#include "oos/assembly/loads/TemperatureField.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/ids/EntityId.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"
#include "oos/solutions/common/AnalysisModel.hpp"
#include "oos/solutions/sol101/FollowerLoads.hpp"
#include "oos/solutions/sol101/StaticSolution.hpp"
#include "oos/solutions/sol101/StaticSubcases.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace oos::solutions
{

// The static subcases an eigenvalue subcase names (Case Control StaticSubcaseSelection, effective): `load`, the one
// whose differential stiffness the load factor of a buckling analysis multiplies (the selection alone or with the
// variant Buckling), and `constant`, the one whose differential stiffness stays constant (the variant Preload, data
// contract 80). Nothing where the subcase names none, or the model library gives no such column.
struct PreloadSelection
{
    std::optional<base::EntityId> load;
    std::optional<base::EntityId> constant;
};
[[nodiscard]] PreloadSelection preloadSelectionOf(const input::ModelSnapshot& snapshot, base::EntityId tableId);

// The static subcases that the normal modes subcases `subcases` (labels) name for their prestress, each once, in the
// order met. The problems of the selections are those the modal solution reports.
[[nodiscard]] std::vector<base::EntityId> prestressSubcasesOf(const input::ModelSnapshot& snapshot,
                                                              std::span<const base::EntityId> subcases);

// The static subcase of `label` in the deck (its index), or nothing with an error naming it when the deck has no such
// subcase, or has it as a combination.
[[nodiscard]] std::optional<std::size_t> findPreloadSubcase(std::span<const StaticSubcase> deck, base::EntityId label,
                                                            base::EntityId eigenSubcase, base::DiagnosticSink& sink);

// The differential stiffness of one static subcase: its displacements, kept by its static solution, the initial
// strains (temperatures, element deformations) its element forces take away, and its loads that change with the
// displacements (FollowerLoads, whose informations go to `sink`). Throws std::logic_error when the static solution did
// not keep the displacements. Ownership: owns the strains and the loads, borrows the displacements of the results and
// the load tables of the snapshot.
class SolvedPreload
{
public:
    SolvedPreload(const input::ModelSnapshot& snapshot, const AnalysisModel& model, const StaticSubcase& subcase,
                  const StaticResults& solved, base::MemoryBudget& budget, base::DiagnosticSink& sink);

    [[nodiscard]] assembly::PreloadState state() const noexcept
    {
        return {m_displacements, m_strains ? &m_strains->temperatures() : nullptr, m_loads.pressures(),
                m_loads.centrifugal(), m_constraintForces};
    }

private:
    std::span<const double> m_displacements;
    std::span<const double> m_constraintForces; // of the rigid elements and MPCs, when the solution made them
    std::unique_ptr<assembly::TemperatureField> m_strains;
    FollowerLoads m_loads;
};

// The units a plan condenses (their IDs, in its order).
[[nodiscard]] std::vector<std::int64_t> condensedUnitsOf(const reduction::CondensationPlan& plan);

// Gives the static solution of the preloads what it shares with the eigenvalue solution that asks for them
// (ModesOptions or BucklingOptions): its path, its pool and kernels, and the index of its model.
//
// On the condensed path the preload is condensed too, every unit recovered (the differential stiffness of a unit is
// computed from its own displacements), the units statically condensed (the static keys of the cache).
template <typename EigenOptions>
void shareWithPreload(const EigenOptions& options, const AnalysisModel& model, AnalysisKind analysis,
                      StaticOptions& statics)
{
    statics.pool = options.pool;
    statics.cornerResults = options.cornerResults;
    statics.kernel = options.kernel;
    statics.cancellation = options.cancellation;
    statics.monitor = options.monitor;
    statics.analysis = analysis;
    statics.recoveryRangeElements = options.recoveryRangeElements;
    statics.structures = options.structures;
    statics.condensation = nullptr;
    if (options.condensation && !options.condensation->isFullPath())
    {
        statics.condensation = options.condensation;
        statics.recoveredUnits = condensedUnitsOf(*options.condensation);
        statics.cache = options.cache;
        statics.snapshotIndex = options.snapshotIndex;
        statics.cacheModelTag = options.cacheModelTag;
        statics.designStamps = options.designStamps;
        if (options.plansCondensedMemory)
            statics.condensedStage = CondensedStage::MemoryPlan;
    }
    // PERFORMANCE: on the full path too the preload takes the index of this model, with what it computed once (the
    // model of a formulation with unknowns on edges and faces, and the element kernels it keeps): the preload built
    // them a second time. Measured on hexahedra of MixedHybridFormulation of degree 4 (WebAssembly): 125 of them on
    // eight threads from 61.6 s to 51.8 s and from 2.1 GB to 2.0 GB of memory, 27 of them on one thread from 9.9 s to
    // 8.9 s.
    if (statics.snapshotIndex == nullptr)
        statics.snapshotIndex = model.sharedIndex();
}

// Adds the displacements of a subcase to those the static solution keeps.
void keepDisplacementsOf(base::EntityId subcase, StaticOptions& statics);

} // namespace oos::solutions
