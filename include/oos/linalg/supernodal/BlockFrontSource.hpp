#pragma once

#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/linalg/sparse/OwnedBlocks.hpp"
#include "oos/linalg/supernodal/FrontSource.hpp"
#include "oos/linalg/symbolic/SymbolicFactor.hpp"

#include <cstdint>
#include <span>

namespace oos::linalg
{

// The front source of a matrix in node blocks (FrontSource): each front takes, from the blocks themselves, the terms
// of the matrix in the columns of its supernode, on the equations of a DofSelection. The factorisation then reads the
// matrix as the assembler left it, and no scalar copy of it (SymmetricCsc::fromBlocks) is made.
//
// Two matrices on one pattern give the source of S·(α·A + β·B)·S, S a scale of the equations: the shifted matrix of
// an eigenvalue pencil, K − σM, read from the blocks of K and of M. Each term is then computed as
// SymmetricCsc::combine and scaleSymmetric compute it on the scalar copies (two products and a sum, then the scales
// of its row and of its column, each rounded).
//
// PERFORMANCE: a scalar copy holds 12 bytes a term (its value and its row) beside the blocks it is made from: for a
// static factorisation, 32 MB of the 304 MB a run of 16 384 ShellQuad4 passed in, 818 MB of the 3.6 GB of 8 464
// shells of the mixed hybrid formulation. The index of the blocks (OwnedBlocks) takes 12 bytes a block.
//
// Every term of a front receives its one term of the matrix before the update matrices of its children, as it does
// from the scalar copy: the factor has the same bits. The equations of a node are consecutive and lie in one
// supernode (the symbolic analysis works on the nodes), so the rows of a block are placed in the front once for its
// first row, the others following it; a row that does not follow is looked up by itself.
//
// Thread-safety: addTerms() and diagonal() are safe concurrently (they read the matrices and the index). Ownership:
// references the matrices, the index of their blocks, the scale and the symbolic factor, which must outlive it.
class BlockFrontSource final : public FrontSource
{
public:
    // `blocks`: the blocks of the pattern of the matrix on the equations of the symbolic factor (a DofSelection built
    // with SymbolicFactor::nodeOrder()). Throws std::invalid_argument when the matrix is not on the pattern of the
    // index or the selection has not the equations of the symbolic factor.
    BlockFrontSource(const BlockSparseMatrix& matrix, const OwnedBlocks& blocks, const SymbolicFactor& symbolic);
    // S·(α·A + β·B)·S: both matrices on the pattern of the index, `scale` one value per equation.
    BlockFrontSource(double alpha, const BlockSparseMatrix& a, double beta, const BlockSparseMatrix& b,
                     std::span<const double> scale, const OwnedBlocks& blocks, const SymbolicFactor& symbolic);

    // Throws base::InternalError for a term outside the front (a matrix outside its symbolic factor's structure).
    void addTerms(FrontTerms& front) override;
    void diagonal(std::int32_t supernode, std::span<double> values) const override;

private:
    // The terms of one block of `owner`, whose column node in the pattern is `column`.
    void addBlock(FrontTerms& front, std::int32_t owner, std::int64_t block, std::int32_t column) const;
    // The term of the source at (row, column) from the value at `at` of the block: the value itself for one matrix,
    // the scaled combination for two.
    [[nodiscard]] double termOf(std::int64_t block, std::size_t at, std::int32_t row, std::int32_t column) const
    {
        const double first = m_matrix.blockValues(block)[at];
        if (m_second == nullptr)
            return first;
        // Two products and a sum, each rounded, then the two scales: the operations of SymmetricCsc::combine and
        // scaleSymmetric.
        const double left = m_alpha * first;
        const double right = m_beta * m_second->blockValues(block)[at];
        const double sum = left + right;
        return m_scale[static_cast<std::size_t>(row)] * sum * m_scale[static_cast<std::size_t>(column)];
    }

    const BlockSparseMatrix& m_matrix;
    const BlockSparseMatrix* m_second = nullptr;
    double m_alpha = 1.0;
    double m_beta = 0.0;
    std::span<const double> m_scale;
    const OwnedBlocks& m_owned;
    const SymbolicFactor& m_symbolic;
};

} // namespace oos::linalg
