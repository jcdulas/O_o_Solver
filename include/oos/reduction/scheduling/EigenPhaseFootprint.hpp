#pragma once

#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/reduction/plan/InterfaceEstimate.hpp"
#include "oos/reduction/plan/UnitCostEstimate.hpp"
#include "oos/reduction/scheduling/InterfaceFootprint.hpp"
#include "oos/reduction/scheduling/UnitFootprint.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace oos::reduction
{

// One condensed unit of a Craig-Bampton analysis, as the eigenvalue phases see it.
struct EigenPhaseUnit
{
    const UnitFootprint* footprint = nullptr; // of the memory plan of its condensation
    const UnitCostEstimate* cost = nullptr;   // of the condensation plan
    std::int64_t localDofCount = 0;           // the DOFs of its points
    // The fixed-interface modes it keeps: the count of the plan, or what the caller assumes of a cut-off (0: none
    // counted).
    std::int64_t modeCount = 0;
    // Whether its modes stay in memory after its reduction: a recovered unit (they give its interior), every unit of
    // a buckling analysis (they project its differential stiffness).
    bool keepsModes = false;
};

// The sizes the eigenvalue phases of a Craig-Bampton analysis are estimated from, all known before any unit is
// condensed but the fixed-interface modes a cut-off keeps.
struct EigenPhaseInputs
{
    std::span<const EigenPhaseUnit> units;
    const InterfaceEstimate* interface = nullptr; // the plan's (its graph with the K* cliques and its factor)
    InterfaceFootprint interfaceFootprint;        // of that estimate, without load case
    std::int64_t interfaceLocalDofCount = 0;      // the DOFs of the interface points
    std::int64_t modelDofCount = 0;               // the g set
    std::size_t requestedModeCount = 0;           // the modes the analysis asks (0: every mode of a range)
    bool hasPreload = false;                      // a differential stiffness is projected on every unit
    std::size_t reducedMatrixCount = 1; // the reduced matrices a unit brings beside its stiffness (mass, preloads)
};

// What a Craig-Bampton analysis (normal modes, buckling: solutions::CondensedStatics with isCraigBampton) holds after
// the condensation of its units, in bytes beyond what the units keep of their condensation (UnitFootprint::keptBytes:
// their equations with their mass, K* and the reduced boundary mass), with no interior factor kept but the one in
// use:
// - keptBytes: what every unit keeps of its reduction to the end, its modal part (the coupling mass M_aq, K_qq and
//   M_qq) and, when it keeps them, its fixed-interface modes on its interior equations;
// - unitPeakBytes: the reduction of the unit that needs the most (CraigBampton::computeModes then reduceModes): the
//   factorisation of its shifted interior with the basis of the Lanczos solver and its modes, or its interior
//   factor made again with the products of its modes by its mass and its stiffness;
// - interfacePeakBytes: the reduced eigenvalue problem (CondensedStatics::solveEigenGroup): each unit's second matrix
//   on its boundary DOFs and its modal coordinates, all at once, then the interface problem made with its second
//   matrix (the mass or the differential stiffness) and the modal coordinates, then its shifted factorisation with
//   the basis of the Lanczos solver; for buckling, the projection of the differential stiffness of the unit that
//   needs the most, with its interior factor;
// - recoveryPeakBytes: the shapes (CondensedStatics::recoverModes): the interface problem, its eigenvectors, the
//   shapes on the g set, and the recovery of the unit that needs the most, with its interior factor.
// laterBytes() is keptBytes and the largest of the three phases.
//
// Upper bounds built on those of the plan: the factorisation of a shifted matrix is taken as that of the unit (or
// of the interface) on one thread with the share an indefinite factorisation holds beyond it
// (INDEFINITE_FRONT_SHARE), the basis of the Lanczos solver as linalg::BlockLanczos::estimateMemoryBytes gives it.
// Not counted: the result tables (the caller's), and the modes a cut-off keeps beyond the counts given.
//
// Thread-safety: a value. Ownership: none.
struct EigenPhaseFootprint
{
    std::uint64_t keptBytes = 0;
    std::uint64_t unitPeakBytes = 0;
    std::uint64_t interfacePeakBytes = 0;
    std::uint64_t recoveryPeakBytes = 0;

    [[nodiscard]] std::uint64_t laterBytes() const noexcept;
    // Its parts by name, largest first (for a report).
    [[nodiscard]] std::vector<base::MemoryConsumer> consumers() const;

    // Throws std::invalid_argument without the plan's interface estimate or with a unit without its footprint and
    // cost.
    [[nodiscard]] static EigenPhaseFootprint estimate(const EigenPhaseInputs& inputs);
};

} // namespace oos::reduction
