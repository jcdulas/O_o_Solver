#include "oos/assembly/assemble/DifferentialStiffnessAssembler.hpp"

#include "ElementMatrixSource.hpp"

#include <cstddef>
#include <utility>
#include <vector>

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
    std::vector<std::size_t> reached; // bounded by the number of card types
    for (std::size_t b = 0; b < m_set->batches().size(); ++b)
        if (preload.reaches(m_set->batches()[b]))
            reached.push_back(b);
    const ElementMatrixSource source(*m_set, std::move(reached), *m_dofMap,
                                     [&preload](std::size_t batchIndex, const AssemblyBatch& batch,
                                                elements::ElementRange range, elements::ElementMatrixBlock& block)
                                     { preload.appendDifferentialStiffness(batchIndex, batch, range, block); });
    linalg::SparseAssembler(source.sized(m_options)).assemble(
        source.elementCount(), [&source](std::size_t begin, std::size_t end, linalg::ContributionBlock& block)
        { source.writeContributions(begin, end, block); }, target, pool, cancellation);
}

} // namespace oos::assembly
