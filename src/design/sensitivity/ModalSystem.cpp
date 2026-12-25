#include "ModalSystem.hpp"

#include "oos/assembly/assemble/DifferentialStiffnessAssembler.hpp"
#include "oos/base/errors/OptimisationError.hpp"
#include "oos/solutions/common/GlueLayerScope.hpp"
#include "oos/solutions/sol101/StaticSubcases.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace oos::design::detail
{

ExtendedPreload::ExtendedPreload(const assembly::PreloadState& state, const assembly::DofMap& dofMap) : m_state(state)
{
    const auto size = static_cast<std::size_t>(dofMap.gSetSize());
    if (state.isEmpty() || state.displacements.size() >= size)
        return;
    m_extended.assign(state.displacements.begin(), state.displacements.end());
    m_extended.resize(size, 0.0);
}

std::optional<std::size_t> modalNormalisationPivot(const solutions::EigenMethod& method,
                                                  std::span<const double> shape,
                                                  const linalg::DofSelection& selection,
                                                  const assembly::DofMap& dofMap)
{
    if (method.normalization == solutions::EigenNormalization::Mass)
        return std::nullopt;
    if (method.normalization == solutions::EigenNormalization::Point)
        if (const auto dof = dofMap.findDof(method.normalizationPoint, method.normalizationComponent))
            if (selection.equationOfDof(*dof) != linalg::DofSelection::ELIMINATED &&
                shape[static_cast<std::size_t>(*dof)] != 0.0)
                return static_cast<std::size_t>(*dof);
    std::size_t pivot = 0;
    double largest = 0.0, second = 0.0;
    for (std::int32_t equation = 0; equation < selection.keptDofCount(); ++equation)
    {
        const auto dof = static_cast<std::size_t>(selection.dofOfEquation(equation));
        const double magnitude = std::abs(shape[dof]);
        if (magnitude > largest)
        {
            second = largest;
            largest = magnitude;
            pivot = dof;
        }
        else
            second = std::max(second, magnitude);
    }
    if (largest - second <= 1e-10 * largest)
        throw base::OptimisationError(
            "modal field derivatives have tied MAX normalisation components; use Mass or an explicit Point");
    return pivot;
}

ModalSystem::ModalSystem(const solutions::AnalysisModel& model, std::int32_t subcase, base::MemoryBudget& budget,
                         base::ThreadPool* pool, bool needsMass, const assembly::PreloadState& constantPreload)
{
    solutions::refuseGlueLayerOn(model.snapshot(), "design sensitivities");
    base::DiagnosticSink sink; // the analysis of the subcase reported the problems of its selections and parameters
    const auto subcases = solutions::staticSubcasesOf(model.snapshot(), {subcase}, sink);
    const auto& selected = subcases.front();
    m_selectedMass = selected.nonStructuralMass;
    const solutions::ConstraintSelection selection{selected.label, selected.spc, selected.mpc, std::nullopt,
                                                   selected.contact};
    const assembly::DifferentialStiffnessAssembler differential(model.elementSet(), model.dofMap());
    const ExtendedPreload constant(constantPreload, model.dofMap());
    solutions::ConstrainedSystemOptions options;
    if (!constantPreload.isEmpty())
        options.addStiffness = [&](linalg::BlockSparseMatrix& stiffness)
        { differential.assemble(constant.state(), stiffness, pool); };
    m_constraints =
        std::make_unique<solutions::ConstrainedSystem>(model, selection, budget, pool, nullptr, sink, options);
    m_ordering = std::make_unique<solutions::FsetOrdering>(m_constraints->graph(), model.dofMap(),
        m_constraints->solveSets(), assembly::DofSet::F, linalg::OrderingMethod::Automatic, budget, pool);
    m_blocks.emplace(m_constraints->pattern(), m_ordering->selection(), budget);
    m_stiffnessProduct.emplace(m_constraints->knn(), m_ordering->selection(), budget);
    if (needsMass)
    {
        m_massOptions = assembly::MassAssemblyOptions::fromParams(model.params(), subcase, sink);
        linalg::BlockSparseMatrix mgg(m_constraints->pattern(), budget, "modal derivative mass Mgg");
        // With the non-structural mass set the subcase selects, as the eigensolution assembles its mass (the subcases
        // of one solve select the same set): without it K − λ·M would not be the pencil of the modes.
        m_shares.emplace(model.elementSet(), m_selectedMass, budget, sink);
        assembly::MassAssembler(model.elementSet(), model.dofMap(), *m_shares, m_massOptions).assemble(mgg, pool);
        m_mass.emplace(toAnalysisSet(std::move(mgg), budget, pool));
        m_massProduct.emplace(*m_mass, m_ordering->selection(), budget);
    }
}

void ModalSystem::multiplyStiffness(std::span<const double> x, std::span<double> y) const
{
    m_stiffnessProduct->multiply(x, y);
}

void ModalSystem::multiplyMass(std::span<const double> x, std::span<double> y) const
{
    m_massProduct->multiply(x, y);
}

linalg::BlockSparseMatrix ModalSystem::toAnalysisSet(linalg::BlockSparseMatrix gg, base::MemoryBudget& budget,
                                                     base::ThreadPool* pool) const
{
    // In place: the g-set matrix is not read again (nothing changes without dependent DOFs).
    m_constraints->reduce(gg, budget, pool);
    return gg;
}

} // namespace oos::design::detail
