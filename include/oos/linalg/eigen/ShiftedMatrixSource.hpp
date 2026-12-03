#pragma once

#include "oos/linalg/sparse/LeadingBlock.hpp"
#include "oos/linalg/sparse/SymmetricCsc.hpp"
#include "oos/linalg/supernodal/FrontSource.hpp"
#include "oos/linalg/symbolic/SymbolicFactor.hpp"

#include <cstdint>
#include <span>

namespace oos::linalg
{

// The front source of S·(α·A + β·B)·S, A and B two scalar matrices of one structure and S a scale of the equations
// (FrontSource): the shifted matrix of an eigenvalue pencil, K − σM or K + σK_d, given to the factorisation front by
// front and never formed. A and B may be the leading blocks of two matrices, read where they are (LeadingBlock: the
// interior of a unit, for its fixed-interface modes); a whole matrix is its own leading block.
//
// Each term is computed as SymmetricCsc::combine then SymmetricCsc::scaleSymmetric compute it (two products and a
// sum, then the scales of its row and of its column, each rounded), and each front receives it once before the update
// matrices of its children, as it receives the entries of a matrix: the factor has the bits of the factorisation of
// the matrix formed whole.
//
// PERFORMANCE: the matrix formed at each shift held 12 bytes a term beside the two matrices it was made from: 32 MB of
// the 504 MB the normal modes of 16 384 ShellQuad4 passed in, 324 MB of the 2.8 GB of 3 364 shells of the mixed hybrid
// formulation.
//
// Thread-safety: addTerms() and diagonal() are safe concurrently (they read the matrices). Ownership: references the
// matrices (and the column ends of leading blocks), the scale and the symbolic factor, which must outlive it.
class ShiftedMatrixSource final : public FrontSource
{
public:
    // The matrices in the order of `symbolic`. Throws std::invalid_argument when they differ in structure or the scale
    // has not one value per equation.
    ShiftedMatrixSource(double alpha, const LeadingBlock& a, double beta, const LeadingBlock& b,
                        std::span<const double> scale, const SymbolicFactor& symbolic);

    // Throws base::InternalError for a term outside the front (matrices outside the structure of the symbolic factor).
    void addTerms(FrontTerms& front) override;
    void diagonal(std::int32_t supernode, std::span<double> values) const override;

private:
    // The term k of the matrices, at (row, column).
    [[nodiscard]] double termOf(std::size_t k, std::size_t row, std::size_t column) const noexcept
    {
        // Two products and a sum, each rounded, then the two scales: the operations of combine and scaleSymmetric.
        const double left = m_alpha * m_a.values()[k];
        const double right = m_beta * m_b.values()[k];
        const double sum = left + right;
        return m_scale[row] * sum * m_scale[column];
    }

    double m_alpha;
    LeadingBlock m_a;
    double m_beta;
    LeadingBlock m_b;
    std::span<const double> m_scale;
    const SymbolicFactor& m_symbolic;
};

} // namespace oos::linalg
