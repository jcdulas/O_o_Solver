#include "oos/solutions/common/PathCosts.hpp"

#include "oos/reduction/plan/UnitCostEstimate.hpp"

#include <algorithm>
#include <array>

namespace oos::solutions
{

namespace
{

// The copies of the stiffness the full path holds beside its factor: Kgg and Knn, which the factorisation reads in
// their node blocks (linalg::BlockFrontSource).
constexpr std::uint64_t FULL_PATH_STIFFNESS_COPIES = 2;

constexpr std::array<output::OutputKind, 5> NODAL_KINDS{
    output::OutputKind::Displacement, output::OutputKind::SpcForces, output::OutputKind::MpcForces,
    output::OutputKind::AppliedLoads, output::OutputKind::GridPointForces};
constexpr std::array<output::OutputKind, 4> ELEMENT_KINDS{output::OutputKind::Stress, output::OutputKind::Strain,
                                                          output::OutputKind::Force, output::OutputKind::StrainEnergy};

// Whether a request of `kinds` of `outputs` takes one of `ids`. A request of every point or element takes the unit
// at once; a request of a SET is read against the sorted IDs of the unit.
template <std::size_t Count>
bool isAsked(const output::OutputPlan& outputs, const std::array<output::OutputKind, Count>& kinds,
             std::span<const base::EntityId> ids)
{
    for (const output::OutputKind kind : kinds)
    {
        const output::OutputRequestPlan& request = outputs.of(kind);
        if (!request.isRequested || ids.empty())
            continue;
        if (request.isAll)
            return true;
        for (const std::int32_t member : request.members)
            if (std::binary_search(ids.begin(), ids.end(), member))
                return true;
    }
    return false;
}

// Whether an output request reaches a unit: the estimate of the units the condensed path recovers
// (CondensedStatics decides them the same way on the interior points of each unit; a boundary point alone needs no
// recovery, which this estimate takes as one).
bool isRecovered(const reduction::UnitPlan& unit, std::span<const output::OutputPlan> outputs)
{
    for (const output::OutputPlan& plan : outputs)
        if (isAsked(plan, NODAL_KINDS, unit.nodeIds) || isAsked(plan, ELEMENT_KINDS, unit.elementIds))
            return true;
    return false;
}

} // namespace

PathCostEstimate estimatePathCosts(const reduction::CondensationPlan& plan,
                                   std::span<const output::OutputPlan> outputs)
{
    PathCostEstimate estimate;
    const reduction::InterfaceEstimate& full = plan.fullPathEstimate();
    estimate.dofCount = full.dofCount;
    estimate.fullFactorBytes = full.memoryPeakBytes;
    estimate.full.memoryBytes = full.memoryPeakBytes + FULL_PATH_STIFFNESS_COPIES * sizeof(double) *
                                                           static_cast<std::uint64_t>(full.matrixValueCount);
    estimate.full.seconds = full.flopCount / reduction::ESTIMATE_FLOP_RATE;

    double condensedFlops = plan.interfaceEstimate().flopCount;
    for (const reduction::UnitPlan& unit : plan.units())
    {
        if (unit.decision != reduction::UnitDecision::Condensed)
            continue; // the elements of a unit kept full are in the interface problem
        ++estimate.condensedUnitCount;
        condensedFlops += unit.cost.flopCount;
        if (isRecovered(unit, outputs))
        {
            ++estimate.recoveredUnitCount;
            condensedFlops += RECOVERY_FLOP_SHARE * unit.cost.flopCount;
        }
    }
    estimate.condensed.seconds = condensedFlops / reduction::ESTIMATE_FLOP_RATE;
    return estimate;
}

} // namespace oos::solutions
