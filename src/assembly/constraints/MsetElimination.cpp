#include "oos/assembly/constraints/MsetElimination.hpp"

#include "oos/assembly/constraints/MsetProducts.hpp"

#include <cstddef>
#include <string>

namespace oos::assembly
{

namespace
{

RelationRows rowsOf(const RigidElimination& gm)
{
    return {gm.mDofs(), [&gm](std::size_t row) { return gm.row(row); }};
}

} // namespace

void MsetElimination::reduce(linalg::BlockSparseMatrix& matrix, const linalg::NodeGraph& graph,
                             const RigidElimination& gm, base::MemoryBudget& budget, base::ThreadPool* pool)
{
    if (gm.rowCount() > 0)
        MsetProducts(matrix.pattern(), graph, rowsOf(gm), budget, pool).addTo(matrix.values(), {});
}

linalg::SavedBlocks MsetElimination::reduceSaving(linalg::BlockSparseMatrix& matrix, const linalg::NodeGraph& graph,
                                                  const RigidElimination& gm, base::MemoryBudget& budget,
                                                  const std::string& label, base::ThreadPool* pool)
{
    if (gm.rowCount() == 0)
        return {};
    const MsetProducts products(matrix.pattern(), graph, rowsOf(gm), budget, pool);
    // The flags live through the elimination, which checks every block it writes against them.
    const base::BudgetedBuffer<std::uint8_t> isChanged = products.changedBlocks(budget);
    linalg::SavedBlocks saved(matrix, isChanged.span(), budget, label);
    products.addTo(matrix.values(), isChanged.span());
    return saved;
}

} // namespace oos::assembly
