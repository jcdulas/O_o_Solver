#pragma once

#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/dense/DenseKernels.hpp"
#include "oos/linalg/eigen/PencilScaling.hpp"
#include "oos/linalg/eigen/ShiftedPencil.hpp"
#include "oos/linalg/sparse/BlockProduct.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/linalg/sparse/DofSelection.hpp"
#include "oos/linalg/sparse/LeadingBlock.hpp"
#include "oos/linalg/sparse/OwnedBlocks.hpp"
#include "oos/linalg/sparse/SymmetricCsc.hpp"
#include "oos/linalg/supernodal/SupernodalFactor.hpp"
#include "oos/linalg/symbolic/SymbolicFactor.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>

namespace oos::linalg
{

// The pencil (K, M) of two sparse symmetric matrices assembled on one pattern and converted with one DOF selection
// (the order of the symbolic factor): K − σM has that pattern at each shift, so the one symbolic factor serves every
// shift; it is given to the supernodal driver front by front (ShiftedMatrixSource: the shifted matrix is not formed)
// and factorised in indefinite mode (Bunch-Kaufman pivots, delayed pivots). The mass products use the pool of the
// kernels. K and M may be the leading blocks of two matrices, read where they are (LeadingBlock: the interior of a
// unit, for its fixed-interface modes): the pencil of the copies of the blocks, to the bit, without the copies.
//
// Given K and M in their node blocks instead (the full path of normal modes), the pencil reads them as the assembler
// left them: K − σM goes to the factorisation from the blocks (BlockFrontSource), no scalar copy of K is made, and
// of M the pencil keeps what its products take alone: its diagonal when it is lumped, a scalar copy of its terms
// that are not zero when it is coupled and stores mostly zeros, and nothing otherwise: the products of any other
// coupled mass read its blocks (BlockProduct). The factors and the solves have the bits of the pencil of the scalar
// copies, and so have the products from the diagonal or from the terms that are not zero; the products from the
// blocks sum their terms in the order of the blocks, not of the equations, so the roots and the shapes of such a
// mass differ from those of the scalar copies by rounding, in their last bits.
// PERFORMANCE: the scalar copies of K and of M held 12 bytes a term each beside their blocks through the solve: with
// the shifted matrix, 1.08 GB of the 2.8 GB the normal modes of 3 364 shells of the mixed hybrid formulation passed
// in.
//
// Invariants: K and M have the same structure; the diagonal of M is finite and not negative (a positive semi-definite
// M has a non-negative diagonal; the converse is not checked). The factor of the last shift is kept; the previous one
// is released before the next is made, so at most one factor is alive.
//
// Thread-safety: as ShiftedPencil. Ownership: references the symbolic factor, the matrices (with the column ends of
// leading blocks, or the selection of matrices in blocks), the kernels and the budget, which must outlive it; owns
// the factor and what it keeps of the mass (budgeted).
class SparsePencil final : public ShiftedPencil
{
public:
    // Throws std::invalid_argument when the matrices differ in structure or are not of the dimension of the symbolic
    // factor; SolverError when a diagonal term of M is negative or not finite (the Lanczos method needs a positive
    // semi-definite mass). The pivoting of the options is replaced by PivotingMode::Indefinite.
    SparsePencil(const SymbolicFactor& symbolic, const LeadingBlock& stiffness, const LeadingBlock& mass,
                 const DenseKernels& kernels, const FactorOptions& options, base::MemoryBudget& budget);
    // The same pencil of K and M in node blocks on one pattern, on the equations of `selection` (those of the
    // symbolic factor). Throws std::invalid_argument when the matrices are not on one pattern or the selection has
    // not the equations of the symbolic factor, and as above.
    SparsePencil(const SymbolicFactor& symbolic, const BlockSparseMatrix& stiffness, const BlockSparseMatrix& mass,
                 const DofSelection& selection, const DenseKernels& kernels, const FactorOptions& options,
                 base::MemoryBudget& budget);

    [[nodiscard]] std::int32_t dimension() const noexcept override { return m_dimension; }
    // MemoryBudgetError or OperationCancelledError from the factorisation propagate.
    [[nodiscard]] ShiftFactorisation factorise(double shift) override;
    // Throws std::logic_error before the first factorisation; SingularityError on a singular factor.
    void solve(DenseMatrixView block) const override;
    void multiplyMass(ConstDenseMatrixView x, DenseMatrixView y) const override;
    [[nodiscard]] double diagonalRayleighBound() const override { return m_diagonalRayleighBound; }

    // True when every off-diagonal term of M is zero (a lumped mass): the products with M then use its diagonal.
    [[nodiscard]] bool hasDiagonalMass() const noexcept { return !m_massDiagonal.empty(); }

    // The factorisations made so far (one per shift tried).
    [[nodiscard]] std::size_t factorisationCount() const noexcept { return m_factorisationCount; }
    // The factor of the last shift (for reports and tests); empty before the first factorisation.
    [[nodiscard]] const SupernodalFactor& factor() const noexcept { return m_factor; }

    // A mass matrix whose terms that are not zero are at most this share of its pattern is copied without its zero
    // terms for its products (the pattern is that of K: a mass that couples fewer DOFs than the stiffness, as a lumped
    // mass with the terms of an offset, stores mostly zeros).
    static constexpr double COMPACT_MASS_SHARE = 1.0 / 3.0;

    // An upper bound of the bytes the pencil holds at once: the diagonal or the non-zero terms of the mass, and one
    // factor (before the growth of delayed pivots).
    [[nodiscard]] static std::uint64_t estimateMemoryBytes(const SymbolicFactor& symbolic,
                                                           const SymmetricCsc& stiffness, std::size_t threadCount);

private:
    // Keeps the terms of a coupled scalar mass that are not zero, when it stores mostly zeros: its products then
    // read them. Returns whether it kept them.
    bool keepMassTermsOf(const LeadingBlock& mass);

    const SymbolicFactor& m_symbolic;
    std::int32_t m_dimension = 0;
    // The matrices: scalar (the leading blocks of the caller's, or the whole of them), or in node blocks with the
    // index of their blocks, and the product of a coupled mass in blocks that does not store mostly zeros.
    LeadingBlock m_stiffness;
    LeadingBlock m_mass;
    const BlockSparseMatrix* m_stiffnessBlocks = nullptr;
    const BlockSparseMatrix* m_massBlocks = nullptr;
    std::optional<OwnedBlocks> m_blocks;
    std::optional<BlockProduct> m_massProduct;
    const DenseKernels& m_kernels;
    FactorOptions m_options;
    base::MemoryBudget& m_budget;
    double m_diagonalRayleighBound = 0.0;
    std::size_t m_factorisationCount = 0;
    bool m_hasFactor = false;
    // The scale of each equation for the factorisations (PencilScaling): S·(K − σM)·S is factorised, and a solve
    // scales its right-hand sides and its solutions by S.
    base::BudgetedBuffer<double> m_scale;
    // The diagonal of a lumped M (empty for a coupled one).
    base::BudgetedBuffer<double> m_massDiagonal;
    // The non-zero terms of a coupled M that stores mostly zeros (COMPACT_MASS_SHARE), which its products then read.
    SymmetricCsc m_massTerms;
    bool m_hasMassTerms = false;
    SupernodalFactor m_factor;
};

} // namespace oos::linalg
