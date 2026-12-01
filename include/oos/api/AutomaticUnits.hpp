#pragma once

#include "oos/api/Threading.hpp"
#include "oos/base/arrow/ImportedTable.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"
#include "oos/reduction/units/UnitSet.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <vector>

namespace oos::reduction
{
class Regrouping;
}

namespace oos::api
{

struct KeptPlanner;

// What the automatic units of a model are made with.
struct AutomaticUnitSettings
{
    // The bound of a unit: the bytes its recovery takes (its interior factor and the working storage of its
    // factorisation, as the symbolic analysis counts them). 0: the solver's (automaticUnitBytes, lowered on several
    // threads until the model gives AUTOMATIC_UNITS_PER_THREAD units a thread).
    std::uint64_t maxUnitBytes = 0;
    // The memory the dissection may use and the default bound is taken from, in bytes; 0: what the machine has left.
    std::uint64_t memoryBytes = 0;
    // The threads of the dissection and of the default bound; AUTOMATIC_THREADS: every core.
    std::size_t threads = AUTOMATIC_THREADS;
};

// A group of elements whose points, boundary and revision stamp the model library is asked for: a unit to be.
struct UnitGroup
{
    std::int64_t id = 0;
    std::vector<std::int32_t> elementIds; // sorted
};

// The answer of the model library about the groups (input/contract/GroupContracts.hpp): its groupRevisions(groups)
// with detail "elements", "nodes" and "groups", and its componentBoundaries(groups).
struct UnitGroupTables
{
    base::ImportedTable elements;
    base::ImportedTable nodes;
    base::ImportedTable boundaries;
    base::ImportedTable summary;
};

// What the dissection found.
struct AutomaticUnitSummary
{
    std::int64_t unitCount = 0;
    std::int64_t dofCount = 0;          // the DOFs of the model the dissection ordered
    std::int64_t interfaceDofs = 0;     // those above the units: the interface problem of a plan of every unit
    std::uint64_t maxUnitBytes = 0;     // the bound in force
    std::uint64_t largestUnitBytes = 0; // the recovery of the largest unit
};

// The units of a model for its condensed analyses, as the solver made them (AutomaticUnits::unitsFrom): given to
// CondensationSettings::unitSet of the analyses of the snapshot they were made from.
//
// Thread-safety: the units and the summary are immutable; takePlanner() is safe from several threads (the planner goes
// to one caller). Ownership: owns its units; holds the planner they were made with until it is taken.
class ModelUnits
{
public:
    ModelUnits(reduction::UnitSet units, const AutomaticUnitSummary& summary,
               std::shared_ptr<const KeptPlanner> planner);
    ~ModelUnits();
    ModelUnits(const ModelUnits&) = delete;
    ModelUnits& operator=(const ModelUnits&) = delete;

    [[nodiscard]] const reduction::UnitSet& units() const noexcept { return m_units; }
    [[nodiscard]] const AutomaticUnitSummary& summary() const noexcept { return m_summary; }
    // The planner the units were made with, for the first static analysis of the model to plan its condensation with
    // (the analysis model of the snapshot is then built once for both); null once taken. The caller releases it when
    // its plan is made: no later analysis holds its memory. The planner reads the snapshot the units were made from:
    // the caller uses it for an analysis of that snapshot alone (KeptPlanner::isOf), and releases it otherwise.
    [[nodiscard]] std::shared_ptr<const KeptPlanner> takePlanner() const;

private:
    reduction::UnitSet m_units;
    AutomaticUnitSummary m_summary;
    mutable std::mutex m_mutex;
    mutable std::shared_ptr<const KeptPlanner> m_planner;
};

// The largest bound of an automatic unit when the caller gives none: AUTOMATIC_UNIT_MEMORY_SHARE of `memoryBytes`
// divided between the threads, and at least MIN_AUTOMATIC_UNIT_BYTES. A wave of one unit per thread then holds at
// most that share of the memory, which leaves the rest to the interface problem, the condensed stiffness of the
// units and the results.
//
// On several threads the units are made smaller than that bound where the model allows: the bound is the largest
// one, at least MIN_AUTOMATIC_UNIT_BYTES, that gives AUTOMATIC_UNITS_PER_THREAD units a thread
// (reduction::DissectionRequest::preferredUnitCount); a model too small to give them at MIN_AUTOMATIC_UNIT_BYTES
// keeps the bound of the memory. The units of a wave are condensed side by side, one a thread; units fewer than the
// threads are condensed one after the other, each with the pool, which is slower. Measured on twelve threads, the
// displacements of every grid point asked: 2 532 shells of the mixed hybrid formulation (230 602 DOFs) 3.4 s in the
// 2 units of the memory bound, 2.8 s in 23 units; 164 952 ShellQuad4 (979 325 DOFs) 9.9 s in 18 units, 9.4 s in 40.
// On one thread, or with a bound from the caller, the bound is not lowered: a model whose whole factor fits it is
// one unit, and takes the full path.
inline constexpr std::int64_t AUTOMATIC_UNITS_PER_THREAD = 2;
[[nodiscard]] std::uint64_t automaticUnitBytes(std::uint64_t memoryBytes, std::size_t threads) noexcept;

// The automatic units of a model: the units of condensation made by the solver from the structure of the stiffness
// matrix, in place of the components of the model.
//
// The node graph of the stiffness (every element, rigid element, multipoint constraint and fastener an edge) is ordered
// by nested dissection and its elimination tree analysed; the units are the largest subtrees whose recovery fits the
// bound, and the top of the tree is the interface problem (reduction::DissectionUnits gives the method). A fastener or
// a rigid element whose points fall in one unit is then inside it, and the interface is the separators of the
// dissection: what a factorisation of the whole model would eliminate last.
//
// The solver decides which elements make each unit; the model library says what each unit is made of beside them (the
// connections whose points are all in it), its boundary and its revision stamp, so that both packages agree and a
// condensation cache finds an unchanged unit. Hence two steps, with a question to the model library between them:
//
//     const AutomaticUnits automatic(snapshot);
//     // ask the model library for the tables of automatic.groups(), each group named by the decimal text of its ID
//     settings.condensation.unitSet = automatic.unitsFrom(std::move(tables));
//     settings.condensation.units = CondensedUnits::Automatic;
//
// The units serve every analysis of the snapshot they were made from, and no other snapshot.
//
// Thread-safety: immutable once built. Ownership: owns its groups; borrows nothing of the snapshot after construction.
class AutomaticUnits
{
public:
    // Throws SolverError when the snapshot has no component tables or no unit fits the bound, and as
    // solutions::CondensationPlanner (the model's own errors), MemoryBudgetError.
    explicit AutomaticUnits(const input::ModelSnapshot& snapshot, const AutomaticUnitSettings& settings = {});
    ~AutomaticUnits();
    AutomaticUnits(const AutomaticUnits&) = delete;
    AutomaticUnits& operator=(const AutomaticUnits&) = delete;

    // What the model library is asked for, by increasing ID.
    [[nodiscard]] const std::vector<UnitGroup>& groups() const noexcept { return m_groups; }
    [[nodiscard]] const AutomaticUnitSummary& summary() const noexcept { return m_summary; }

    // The units, from the model library's tables of groups(). Throws ContractError when a table is not what the
    // contract says, lacks a group or disagrees with the groups asked for.
    [[nodiscard]] std::shared_ptr<const ModelUnits> unitsFrom(UnitGroupTables tables) const;
    // The same from table packages (the bytes of QueryTable.toPackage()).
    [[nodiscard]] std::shared_ptr<const ModelUnits> unitsFromPackages(std::vector<std::uint8_t> elements,
                                                                      std::vector<std::uint8_t> nodes,
                                                                      std::vector<std::uint8_t> boundaries,
                                                                      std::vector<std::uint8_t> summary) const;

private:
    // The planner the dissection read the model with, handed to the units for the first static analysis.
    std::shared_ptr<const KeptPlanner> m_planner;
    std::unique_ptr<const reduction::Regrouping> m_regrouping;
    std::vector<UnitGroup> m_groups;
    AutomaticUnitSummary m_summary;
};

} // namespace oos::api
