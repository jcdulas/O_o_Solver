#include "oos/assembly/assemble/DifferentialStiffnessAssembler.hpp"

#include "ElementMatrixSource.hpp"

namespace oos::assembly
{

void DifferentialStiffnessAssembler::check(base::DiagnosticSink& sink) const
{
    for (const std::size_t b : m_set->batchesWith(elements::Facet::Stiffness))
    {
        const AssemblyBatch& batch = m_set->batches()[b];
        batch.family->checkDifferentialStiffness(batch.view, sink);
    }
}

void DifferentialStiffnessAssembler::assemble(const PreloadState& state, linalg::BlockSparseMatrix& target,
                                              base::ThreadPool* pool, const base::CancellationToken* cancellation) const
{
    const PreloadOnElements preload = state.onElements(*m_dofMap);
    const ElementMatrixSource source(*m_set, m_set->batchesWith(elements::Facet::Stiffness), *m_dofMap,
                                     [&preload](std::size_t batchIndex, const AssemblyBatch& batch,
                                                elements::ElementRange range, elements::ElementMatrixBlock& block)
                                     { preload.appendDifferentialStiffness(batchIndex, batch, range, block); });
    linalg::SparseAssembler(source.sized(m_options)).assemble(
        source.elementCount(), [&source](std::size_t begin, std::size_t end, linalg::ContributionBlock& block)
        { source.writeContributions(begin, end, block); }, target, pool, cancellation);
}

} // namespace oos::assembly
