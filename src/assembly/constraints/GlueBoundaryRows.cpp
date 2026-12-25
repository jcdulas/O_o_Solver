#include "oos/assembly/constraints/GlueBoundaryRows.hpp"

#include <algorithm>
#include <utility>

namespace oos::assembly
{

GlueBoundaryRows::GlueBoundaryRows(std::span<const base::DofIndex> unknowns, std::vector<Piece>&& pieces,
                                   base::MemoryBudget& budget)
{
    std::size_t boundaryCount = 0;
    std::size_t gridCount = 0;
    std::size_t rowCount = 0;
    std::size_t termCount = 0;
    for (const Piece& piece : pieces)
    {
        boundaryCount += piece.boundaries.size();
        gridCount += piece.gridRows.size();
        rowCount += piece.dependents.size();
        termCount += piece.terms.size();
    }
    m_unknowns = base::BudgetedBuffer<base::DofIndex>(budget, unknowns.size(), "glue edge unknowns");
    std::copy(unknowns.begin(), unknowns.end(), m_unknowns.data());
    m_boundaries = base::BudgetedBuffer<Boundary>(budget, boundaryCount, "glue edges");
    m_gridRows = base::BudgetedBuffer<std::int32_t>(budget, gridCount, "glue edges");
    m_dependents = base::BudgetedBuffer<base::DofIndex>(budget, rowCount, "glue edge rows");
    m_isRotation = base::BudgetedBuffer<std::uint8_t>(budget, rowCount, "glue edge rows");
    m_termEnds = base::BudgetedBuffer<std::int64_t>(budget, rowCount, "glue edge rows");
    m_terms = base::BudgetedBuffer<ConstraintTerm>(budget, termCount, "glue edge terms");
    std::size_t nextBoundary = 0;
    std::size_t nextGrid = 0;
    std::size_t nextRow = 0;
    std::size_t nextTerm = 0;
    for (Piece& made : pieces)
    {
        const Piece piece = std::move(made); // freed at the end of the pass
        for (Boundary boundary : piece.boundaries)
        {
            boundary.gridEnd += static_cast<std::int64_t>(nextGrid);
            boundary.rowEnd += static_cast<std::int64_t>(nextRow);
            m_boundaries[nextBoundary++] = boundary;
        }
        std::copy(piece.gridRows.begin(), piece.gridRows.end(), m_gridRows.data() + nextGrid);
        std::copy(piece.dependents.begin(), piece.dependents.end(), m_dependents.data() + nextRow);
        std::copy(piece.isRotation.begin(), piece.isRotation.end(), m_isRotation.data() + nextRow);
        for (std::size_t r = 0; r < piece.termEnds.size(); ++r)
            m_termEnds[nextRow + r] = piece.termEnds[r] + static_cast<std::int64_t>(nextTerm);
        std::copy(piece.terms.begin(), piece.terms.end(), m_terms.data() + nextTerm);
        nextGrid += piece.gridRows.size();
        nextRow += piece.dependents.size();
        nextTerm += piece.terms.size();
    }
}

} // namespace oos::assembly
