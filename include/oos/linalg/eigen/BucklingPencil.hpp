#pragma once

#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/dense/DenseKernels.hpp"
#include "oos/linalg/eigen/PencilScaling.hpp"
#include "oos/linalg/eigen/ShiftedPencil.hpp"
#include "oos/linalg/sparse/BlockProduct.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/linalg/sparse/DofSelection.hpp"
#include "oos/linalg/sparse/OwnedBlocks.hpp"
#include "oos/linalg/sparse/SymmetricCsc.hpp"
#include "oos/linalg/supernodal/SupernodalFactor.hpp"
#include "oos/linalg/symbolic/SymbolicFactor.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>

namespace oos::linalg
{

// The buckling pencil of SOL 105, (K + λ K_d) φ = 0, written K φ = λ B φ with B = −K_d (SpectralTransform::
// Buckling): K the stiffness (positive definite once the constraints are applied: the preload's static solve needs
// it), K_d the differential stiffness of the preload, assembled on the pattern of K and converted with the same DOF
// selection (the order of the symbolic factor). At each shift K − σB = K + σK_d, which has that pattern, is given
// to the supernodal driver front by front (ShiftedMatrixSource: the shifted matrix is not formed) and factorised in
// indefinite mode (Bunch-Kaufman pivots): one symbolic factor serves every shift. The operator is
// Op = (K − σB)⁻¹·B in the K-inner product (ShiftedPencil).
//
// Given K and K_d in their node blocks instead (the full path of a buckling analysis), the pencil reads them as the
// assembler left them: K + σK_d goes to the factorisation from the blocks (BlockFrontSource) and the products with K
// and with K_d read the blocks (BlockProduct). No scalar copy of either is made. The factors and the solves have the
// bits of the pencil of the scalar copies; the products sum their terms in the order of the blocks, not of the
// equations, so the roots and the shapes differ from those of the scalar copies by rounding, in their last bits.
// PERFORMANCE: the scalar copies of K and of K_d held 12 bytes a term each through the solve, beside the blocks of
// K, where K_d now holds the 8 bytes a term of its blocks alone. Measured, the smallest budget a buckling analysis
// passes in: 415 MB to 377 MB for 16 384 ShellQuad4, 1.94 GB to 1.75 GB for a cylinder of 66 576; the peak of 1 600
// shells of the mixed hybrid formulation from 1.04 GB to 0.87 GB. The eigenvalue solve is no longer: 12.6 s to
// 12.1 s on the cylinder with six threads (the products of the blocks are faster than those of the copies).
//
// Invariants: K and K_d have the same structure. The factor of the last shift is kept; the previous one is released
// before the next is made, so at most one factor is alive. Whether K is positive definite is not checked here:
// BlockLanczos factorises at σ = 0 first and refuses a K with a negative or zero pivot.
//
// Thread-safety: as ShiftedPencil. Ownership: references the symbolic factor, the matrices (and the selection of
// matrices in blocks), the kernels and the budget, which must outlive it; owns the factor and the index of the
// blocks (budgeted).
class BucklingPencil final : public ShiftedPencil
{
public:
    // Throws std::invalid_argument when the matrices differ in structure or are not of the dimension of the symbolic
    // factor. The pivoting of the options is replaced by PivotingMode::Indefinite.
    BucklingPencil(const SymbolicFactor& symbolic, const SymmetricCsc& stiffness, const SymmetricCsc& differential,
                   const DenseKernels& kernels, const FactorOptions& options, base::MemoryBudget& budget);
    // The same pencil of K and K_d in node blocks on one pattern, on the equations of `selection` (those of the
    // symbolic factor). Throws std::invalid_argument when the matrices are not on one pattern or the selection has
    // not the equations of the symbolic factor.
    BucklingPencil(const SymbolicFactor& symbolic, const BlockSparseMatrix& stiffness,
                   const BlockSparseMatrix& differential, const DofSelection& selection, const DenseKernels& kernels,
                   const FactorOptions& options, base::MemoryBudget& budget);

    [[nodiscard]] std::int32_t dimension() const noexcept override { return m_dimension; }
    // K + σK_d. MemoryBudgetError or OperationCancelledError from the factorisation propagate.
    [[nodiscard]] ShiftFactorisation factorise(double shift) override;
    // Throws std::logic_error before the first factorisation; SingularityError on a singular factor.
    void solve(DenseMatrixView block) const override;
    // Y ← B·X = −K_d·X.
    void multiplyMass(ConstDenseMatrixView x, DenseMatrixView y) const override;
    [[nodiscard]] SpectralTransform transform() const noexcept override { return SpectralTransform::Buckling; }
    // Y ← K·X.
    void multiplyInnerProduct(ConstDenseMatrixView x, DenseMatrixView y) const override;
    // min K_ii / |K_d,ii| over the equations with K_d,ii ≠ 0 and K_ii > 0 (+∞ when there is none).
    [[nodiscard]] double diagonalRayleighBound() const override { return m_diagonalRayleighBound; }

    [[nodiscard]] std::size_t factorisationCount() const noexcept { return m_factorisationCount; }

    // An upper bound of the bytes the pencil holds at once: one factor (before the growth of delayed pivots).
    [[nodiscard]] static std::uint64_t estimateMemoryBytes(const SymbolicFactor& symbolic, std::size_t threadCount);

private:
    const SymbolicFactor& m_symbolic;
    std::int32_t m_dimension = 0;
    // The matrices: scalar, or in node blocks with the index of their blocks and their products.
    const SymmetricCsc* m_stiffness = nullptr;
    const SymmetricCsc* m_differential = nullptr;
    const BlockSparseMatrix* m_stiffnessBlocks = nullptr;
    const BlockSparseMatrix* m_differentialBlocks = nullptr;
    std::optional<OwnedBlocks> m_blocks;
    std::optional<BlockProduct> m_stiffnessProduct;
    std::optional<BlockProduct> m_differentialProduct;
    const DenseKernels& m_kernels;
    FactorOptions m_options;
    base::MemoryBudget& m_budget;
    double m_diagonalRayleighBound = 0.0;
    std::size_t m_factorisationCount = 0;
    bool m_hasFactor = false;
    // The scale of each equation for the factorisations (PencilScaling): S·(K + σK_d)·S is factorised, and a solve
    // scales its right-hand sides and its solutions by S.
    base::BudgetedBuffer<double> m_scale;
    SupernodalFactor m_factor;
};

} // namespace oos::linalg
