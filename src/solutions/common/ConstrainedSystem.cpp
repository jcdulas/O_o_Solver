#include "oos/solutions/common/ConstrainedSystem.hpp"

#include "oos/assembly/assemble/StiffnessAssembler.hpp"
#include "oos/assembly/constraints/MsetCouplings.hpp"
#include "oos/assembly/constraints/MsetElimination.hpp"
#include "oos/assembly/relief/InertiaRelief.hpp"
#include "oos/assembly/relief/RigidBodyModes.hpp"
#include "oos/assembly/singularities/GridPointSingularities.hpp"
#include "oos/assembly/singularities/NodeDiagonalBlockSet.hpp"
#include "oos/base/threading/Stopwatch.hpp"
#include "oos/linalg/sparse/SavedBlocks.hpp"
#include "oos/solutions/common/RunChecks.hpp"

#include <algorithm>
#include <optional>
#include <sstream>
#include <utility>
#include <vector>

namespace oos::solutions
{

ConstrainedSystem::ConstrainedSystem(const AnalysisModel& model, const ConstraintSelection& selection,
                                     base::MemoryBudget& budget, base::ThreadPool* pool,
                                     const base::CancellationToken* cancellation, base::DiagnosticSink& sink,
                                     const ConstrainedSystemOptions& options)
    : m_model(&model), m_supportDofs(options.choosesSupports ? std::vector<base::DofIndex>{} : options.supportDofs)
{
    base::Stopwatch watch;
    const input::ModelSnapshot& snapshot = model.snapshot();
    const assembly::DofMap& dofMap = model.dofMap();
    const input::ConstraintTable* constraints =
        snapshot.hasTable(input::TableRole::Spc) ? &snapshot.constraints() : nullptr;
    const input::RigidTable* rigidElements =
        snapshot.hasTable(input::TableRole::RigidElements) ? &snapshot.rigidElements() : nullptr;
    const input::FastenerPiercingTable* fastenerPiercings =
        snapshot.hasTable(input::TableRole::FastenerPiercings) ? &snapshot.fastenerPiercings() : nullptr;

    m_mpc = std::make_unique<assembly::MpcEquations>(constraints, dofMap, selection.mpc, budget, sink);
    m_fasteners =
        std::make_unique<assembly::FastenerConstraints>(fastenerPiercings, dofMap, budget, sink, model.formulation());
    if (options.spc != nullptr)
    {
        m_spc = options.spc;
    }
    else
    {
        m_ownSpc = std::make_unique<assembly::SpcSet>(assembly::withFormulationSupports(
            assembly::SpcSet(constraints, snapshot.findLoads(), dofMap, selection.spc, selection.load, budget, sink),
            dofMap, model.formulation(), model.layoutKind(), budget, sink, options.supportReading));
        m_spc = m_ownSpc.get();
    }
    // The glue leaves out the grid points the other constraints hold or make dependent: built after them.
    const assembly::GlueContext glueContext{rigidElements,   m_mpc.get(),         m_fasteners.get(), m_spc->sbDofs(),
                                            m_spc->sgDofs(), model.formulation(), &model.index(),    pool};
    m_glue = std::make_unique<assembly::GlueConstraints>(snapshot, selection.contact, selection.subcase, dofMap,
                                                         glueContext, budget, sink);
    // With an element formulation that has relations of its own, the model's relations are eliminated a first time
    // to know which DOFs they make dependent or read (their diagnostics reported by the final elimination below).
    const elements::FormulationModel* formulation = model.formulation();
    base::DiagnosticSink firstPass;
    m_gm = std::make_shared<assembly::RigidElimination>(rigidElements, m_mpc.get(), dofMap, budget,
                                                        formulation != nullptr ? firstPass : sink, m_fasteners.get(),
                                                        m_glue.get());
    // The element formulation's relations (docs/mixed-hybrid-formulation-spec.md sections 3.4 and 5.4), then the
    // elimination made again with them first.
    if (formulation != nullptr)
    {
        assembly::UsedElsewhere usedElsewhere;
        usedElsewhere.flags.assign(static_cast<std::size_t>(dofMap.gSetSize()), 0);
        usedElsewhere.markConcentratedLoads(snapshot, dofMap);
        usedElsewhere.markStiffened(model.connectivity().usedComponents(), dofMap);
        usedElsewhere.markIndependentTerms(*m_gm);
        usedElsewhere.undetermined = options.undeterminedDofs;
        // The grid points the dense K* of an external unit couples: its matrix may act on any of their components.
        const linalg::NodeGroupList& couplings = options.extraCouplings;
        for (std::size_t g = 0; g < couplings.groupCount(); ++g)
            for (const std::int32_t node : couplings.group(g))
                if (node < dofMap.gridCount())
                    for (int component = 1; component <= 6; ++component)
                        usedElsewhere.flags[static_cast<std::size_t>(dofMap.gridDof(node, component))] = 1;
        m_formulation = std::make_shared<const assembly::FormulationConstraints>(
            *formulation, model.layoutKind(), dofMap, *m_spc, usedElsewhere, *m_gm, sink, m_glue.get());
        m_excludedDofs.assign(m_formulation->excludedDofs().begin(), m_formulation->excludedDofs().end());
        m_gm = std::make_shared<assembly::RigidElimination>(
            rigidElements, m_mpc.get(), dofMap, budget, sink, m_fasteners.get(), m_glue.get(),
            assembly::ConstraintRowFilter{}, &m_formulation->relations());
    }
    // The interior DOFs of the external units join the permanent constraints (GRID PS): held in every subcase.
    if (!options.heldDofs.empty())
    {
        m_permanentDofs.assign(m_spc->sgDofs().begin(), m_spc->sgDofs().end());
        m_permanentDofs.insert(m_permanentDofs.end(), options.heldDofs.begin(), options.heldDofs.end());
    }
    const std::span<const base::DofIndex> permanentDofs =
        options.heldDofs.empty() ? m_spc->sgDofs() : std::span<const base::DofIndex>(m_permanentDofs);
    const auto makeSets = [&]
    {
        return std::make_unique<assembly::DofSets>(
            dofMap,
            assembly::DofSetInputs{m_gm->mDofs(), m_spc->sbDofs(), permanentDofs, {}, m_supportDofs, m_excludedDofs},
            budget, sink);
    };
    m_sets = makeSets();
    stopOnErrors(sink, "the assembly");
    m_timings.constraints = watch.lap();

    const assembly::MsetCouplings couplings(model.connectivity().groups(), *m_gm, dofMap, budget);
    std::vector<linalg::NodeGroupList> groupLists{model.connectivity().groups(), couplings.groups()};
    // The dense blocks of the external units and superelements couple their nodes as an element does, and through the
    // relations of their dependent DOFs (an observer relation of the element formulation at a contour grid point).
    std::optional<assembly::MsetCouplings> extraMsetCouplings;
    if (options.extraCouplings.groupCount() > 0)
    {
        groupLists.push_back(options.extraCouplings);
        extraMsetCouplings.emplace(options.extraCouplings, *m_gm, dofMap, budget);
        groupLists.push_back(extraMsetCouplings->groups());
    }
    m_graph = std::make_unique<linalg::NodeGraph>(dofMap.nodeCount(), groupLists, budget, pool);
    std::optional<assembly::NodeDiagonalBlockSet> givenBlocks;
    if (options.diagonalBlocks)
    {
        m_timings.graph = watch.lap();
        givenBlocks.emplace(options.diagonalBlocks(*m_gm, *m_sets));
        m_timings.stiffness = watch.lap();
    }
    else
    {
        if (options.structures != nullptr)
        {
            const StructurePattern taken = options.structures->pattern(*m_graph, model.nodeDofCounts());
            m_pattern = taken.kept->lend(budget, "sparse pattern (kept)");
            m_isPatternReused = taken.isReused;
        }
        else
        {
            m_pattern = std::make_shared<const linalg::SparsePattern>(*m_graph, model.nodeDofCounts(), budget);
        }
        m_timings.graph = watch.lap();
        // PERFORMANCE: the stiffness zeroed on the pool (measured when a second matrix was held for Knn: their
        // 2 × 345 MB at 1 M DOFs took 0.09 s of first touches on one thread).
        m_stiffness = std::make_shared<linalg::BlockSparseMatrix>(*m_pattern, budget, "stiffness", pool);
        assembly::StiffnessAssembler(model.elementSet(), dofMap)
            .assemble(*m_stiffness, pool, cancellation, options.keptStiffness);
        if (options.keptStiffness != nullptr && options.releasesKeptStiffness)
            options.keptStiffness->release();
        if (options.addStiffness)
            options.addStiffness(*m_stiffness);
        // Knn over Kgg; without an m set the two are one matrix and nothing is saved.
        m_savedStiffness = std::make_shared<const linalg::SavedBlocks>(
            reduceSaving(*m_stiffness, budget, "stiffness Kgg (blocks the elimination changed)", pool));
        m_timings.stiffness = watch.lap();
    }

    // The grid point singularity processor on Knn (always on the stiffness, whatever the analysis).
    const assembly::NodeDiagonalBlockSet diagonalBlocks =
        givenBlocks ? std::move(*givenBlocks) : assembly::NodeDiagonalBlockSet(*m_stiffness, dofMap, budget);
    const assembly::GridPointSingularities singularities(
        dofMap, *m_sets, diagonalBlocks.blocks(),
        assembly::SingularityOptions::fromParams(model.params(), selection.subcase, sink), budget, sink);
    // The DOFs the processor must leave free (ConstrainedSystemOptions::uncheckedDofs) taken out of its findings.
    const auto isChecked = [&](base::DofIndex dof)
    { return !std::binary_search(options.uncheckedDofs.begin(), options.uncheckedDofs.end(), dof); };
    std::vector<base::DofIndex> autoSpcDofs; // bounded by the singular DOFs
    for (const base::DofIndex dof : singularities.autoSpcDofs())
        if (isChecked(dof))
            autoSpcDofs.push_back(dof);
    m_solveSets = std::make_shared<assembly::DofSets>(m_sets->withAutoSpc(autoSpcDofs));
    if (options.choosesSupports)
    {
        // The supports of InertiaRelief = −2 among the free DOFs left by the singularity processor.
        const assembly::RigidBodyModes geometric(dofMap, options.referencePoint, budget);
        m_supportDofs = assembly::chooseAutomaticSupports(geometric, *m_solveSets);
        m_sets = makeSets();
        m_solveSets = std::make_shared<assembly::DofSets>(m_sets->withAutoSpc(autoSpcDofs));
    }
    std::ostringstream table;
    if (options.uncheckedDofs.empty())
        singularities.writeTable(table);
    else
    {
        std::vector<assembly::SingularityRow> rows; // bounded by the singular DOFs
        for (const assembly::SingularityRow& row : singularities.rows())
            if (isChecked(row.dof))
                rows.push_back(row);
        assembly::writeSingularityTable(table, rows, singularities.options());
    }
    m_singularityTable = table.str();

    const auto gSize = static_cast<std::size_t>(dofMap.gSetSize());
    m_isConstrained = base::BudgetedBuffer<std::uint8_t>(budget, gSize, "constrained DOFs");
    for (std::size_t dof = 0; dof < gSize; ++dof)
    {
        const auto index = static_cast<base::DofIndex>(dof);
        m_isConstrained[dof] = m_solveSets->contains(assembly::DofSet::S, index) ||
                                       m_solveSets->exclusiveSetOf(index) == assembly::ExclusiveSet::R
                                   ? 1
                                   : 0;
    }
    m_timings.singularities = watch.lap();
}

void ConstrainedSystem::reduce(linalg::BlockSparseMatrix& matrix, base::MemoryBudget& budget,
                               base::ThreadPool* pool) const
{
    assembly::MsetElimination::reduce(matrix, *m_graph, *m_gm, budget, pool);
}

linalg::SavedBlocks ConstrainedSystem::reduceSaving(linalg::BlockSparseMatrix& matrix, base::MemoryBudget& budget,
                                                    const char* label, base::ThreadPool* pool) const
{
    return assembly::MsetElimination::reduceSaving(matrix, *m_graph, *m_gm, budget, label, pool);
}

} // namespace oos::solutions
