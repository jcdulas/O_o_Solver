#include "oos/solutions/common/ReactionLoads.hpp"

#include "oos/assembly/assemble/MassAssembler.hpp"
#include "oos/assembly/constraints/FormulationConstraints.hpp"
#include "oos/assembly/constraints/SpcSet.hpp"
#include "oos/assembly/loads/LoadVectorBuilder.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"

#include <memory>

namespace oos::solutions
{

assembly::DeterminateSupports determinateSupportsOf(const assembly::ElementSet& set, const assembly::DofMap& dofMap,
                                                    const StaticSubcase& subcase, base::MemoryBudget& budget)
{
    if (dofMap.formulation() == nullptr)
        return {};
    const input::ModelSnapshot& snapshot = set.index().snapshot();
    const input::ConstraintTable* constraints =
        snapshot.hasTable(input::TableRole::Spc) ? &snapshot.constraints() : nullptr;
    base::DiagnosticSink unreported; // the analysis reported the problems of the constraints
    const assembly::SpcSet spc(constraints, snapshot.findLoads(), dofMap, subcase.spc, subcase.load, budget,
                               unreported);
    return {assembly::heldGridComponentsOf(spc, dofMap), dofMap, *dofMap.formulation()};
}

void addReactionLoads(const assembly::ElementSet& set, const assembly::DofMap& dofMap, const StaticSubcase& subcase,
                      const std::function<const linalg::SparsePattern&()>& massPattern, base::ThreadPool* pool,
                      base::MemoryBudget& budget, std::span<double> loadsG)
{
    if (!subcase.load)
        return;
    const assembly::DeterminateSupports supports = determinateSupportsOf(set, dofMap, subcase, budget);
    if (!supports.hasSpreadReactions())
        return;
    const input::ModelSnapshot& snapshot = set.index().snapshot();
    const input::ParamTable* params = snapshot.hasTable(input::TableRole::Params) ? &snapshot.params() : nullptr;
    base::DiagnosticSink unreported; // the analysis reported the loads it could not apply
    const assembly::LoadVectorBuilder builder(set, dofMap, budget);
    std::unique_ptr<linalg::BlockSparseMatrix> mass;
    if (builder.needsMass(*subcase.load))
    {
        mass = std::make_unique<linalg::BlockSparseMatrix>(massPattern(), budget, "mass of the reaction loads");
        const assembly::NonStructuralMassShares shares(set, subcase.nonStructuralMass, budget, unreported);
        assembly::MassAssembler(set, dofMap, shares,
                                assembly::MassAssemblyOptions::fromParams(params, subcase.label, unreported))
            .assemble(*mass, pool);
    }
    base::BudgetedBuffer<double> loads(budget, loadsG.size(), "loads the determinate supports balance");
    builder.addLoads(*subcase.load, mass.get(), loads.span(), budget, unreported);
    base::BudgetedBuffer<double> pointLoads(budget, loadsG.size(), "point loads of the determinate supports");
    builder.addPointLoads(*subcase.load, pointLoads.span());
    for (const auto& [dof, value] : supports.reactionLoads(loads.span(), pointLoads.span(), dofMap))
        loadsG[static_cast<std::size_t>(dof)] += value;
}

} // namespace oos::solutions
