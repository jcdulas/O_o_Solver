#include "oos/linalg/eigen/BucklingPencil.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/linalg/eigen/ShiftedMatrixSource.hpp"
#include "oos/linalg/supernodal/BlockFrontSource.hpp"
#include "oos/linalg/supernodal/FactorSolve.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>

namespace oos::linalg
{
namespace
{

// The diagonal of a scalar matrix, one value per equation (0 where it is not stored): the diagonal term of a column
// is its first.
base::BudgetedBuffer<double> diagonalOf(const SymmetricCsc& matrix, base::MemoryBudget& budget)
{
    const auto dimension = static_cast<std::size_t>(matrix.dimension());
    base::BudgetedBuffer<double> diagonal(budget, dimension, "buckling pencil: diagonal");
    const auto offsets = matrix.columnOffsets();
    for (std::size_t j = 0; j < dimension; ++j)
    {
        const auto first = static_cast<std::size_t>(offsets[j]);
        if (offsets[j] < offsets[j + 1] && static_cast<std::size_t>(matrix.rowIndices()[first]) == j)
            diagonal[j] = matrix.values()[first];
    }
    return diagonal;
}

// min K_ii / |K_d,ii| over K_d,ii ≠ 0 and K_ii > 0: the Rayleigh quotient of a unit vector e_i of K φ = λ B φ is
// K_ii / B_ii, and for K positive definite the lowest root on the side of the sign of B_ii is at most its magnitude.
double diagonalRayleighBoundOf(std::span<const double> stiffness, std::span<const double> differential)
{
    double bound = std::numeric_limits<double>::infinity();
    for (std::size_t j = 0; j < stiffness.size(); ++j)
    {
        const double d = differential[j];
        const double k = stiffness[j];
        if (d != 0.0 && std::isfinite(d) && k > 0.0)
            bound = std::min(bound, k / std::abs(d));
    }
    return bound;
}

} // namespace

BucklingPencil::BucklingPencil(const SymbolicFactor& symbolic, const SymmetricCsc& stiffness,
                               const SymmetricCsc& differential, const DenseKernels& kernels,
                               const FactorOptions& options, base::MemoryBudget& budget)
    : m_symbolic(symbolic),
      m_dimension(stiffness.dimension()),
      m_stiffness(&stiffness),
      m_differential(&differential),
      m_kernels(kernels),
      m_options(options),
      m_budget(budget)
{
    if (!stiffness.hasSameStructure(differential))
        throw std::invalid_argument(base::concatenate(
            {"BucklingPencil: the stiffness and differential stiffness matrices must have the same structure, found ",
             std::to_string(stiffness.nonZeroCount()), " and ", std::to_string(differential.nonZeroCount()),
             " terms (or other rows); assemble both on one sparse pattern and convert them with one DOF selection"}));
    if (static_cast<std::int64_t>(stiffness.dimension()) != symbolic.dofCount())
        throw std::invalid_argument(
            base::concatenate({"BucklingPencil: the matrices have ", std::to_string(stiffness.dimension()),
                               " equations, the symbolic factor ", std::to_string(symbolic.dofCount()),
                               "; analyse the pattern the matrices were converted on"}));
    m_options.pivoting = PivotingMode::Indefinite;
    const base::BudgetedBuffer<double> stiffnessDiagonal = diagonalOf(stiffness, budget);
    const base::BudgetedBuffer<double> differentialDiagonal = diagonalOf(differential, budget);
    m_diagonalRayleighBound = diagonalRayleighBoundOf(stiffnessDiagonal.span(), differentialDiagonal.span());
    m_scale = pencilScaleOf(stiffnessDiagonal.span(), budget);
}

BucklingPencil::BucklingPencil(const SymbolicFactor& symbolic, const BlockSparseMatrix& stiffness,
                               const BlockSparseMatrix& differential, const DofSelection& selection,
                               const DenseKernels& kernels, const FactorOptions& options, base::MemoryBudget& budget)
    : m_symbolic(symbolic),
      m_dimension(selection.keptDofCount()),
      m_stiffnessBlocks(&stiffness),
      m_differentialBlocks(&differential),
      m_kernels(kernels),
      m_options(options),
      m_budget(budget)
{
    if (&stiffness.pattern() != &differential.pattern())
        throw std::invalid_argument("BucklingPencil: the stiffness and differential stiffness matrices must be on "
                                    "one sparse pattern; assemble both on the pattern of the stiffness");
    if (static_cast<std::int64_t>(selection.keptDofCount()) != symbolic.dofCount())
        throw std::invalid_argument(
            base::concatenate({"BucklingPencil: the selection has ", std::to_string(selection.keptDofCount()),
                               " equations, the symbolic factor ", std::to_string(symbolic.dofCount()),
                               "; give the selection the symbolic factor was analysed with"}));
    m_options.pivoting = PivotingMode::Indefinite;
    m_blocks.emplace(stiffness.pattern(), selection, budget);
    m_stiffnessProduct.emplace(stiffness, selection, budget);
    m_differentialProduct.emplace(differential, selection, budget);
    const base::BudgetedBuffer<double> stiffnessDiagonal = m_blocks->diagonalOf(stiffness, budget);
    const base::BudgetedBuffer<double> differentialDiagonal = m_blocks->diagonalOf(differential, budget);
    m_diagonalRayleighBound = diagonalRayleighBoundOf(stiffnessDiagonal.span(), differentialDiagonal.span());
    m_scale = pencilScaleOf(stiffnessDiagonal.span(), budget);
}

ShiftFactorisation BucklingPencil::factorise(double shift)
{
    // The previous factor is given back first: one factor alive at a time.
    m_hasFactor = false;
    m_factor = SupernodalFactor();
    // S·(K − σB)·S = S·(K + σK_d)·S, given front by front from the blocks or from the scalar matrices: the shifted
    // matrix is not formed.
    if (m_blocks)
    {
        BlockFrontSource shifted(1.0, *m_stiffnessBlocks, shift, *m_differentialBlocks, m_scale.span(), *m_blocks,
                                 m_symbolic);
        m_factor = SupernodalFactor::factorise(m_symbolic, shifted, m_kernels, m_options, m_budget);
    }
    else
    {
        ShiftedMatrixSource shifted(1.0, *m_stiffness, shift, *m_differential, m_scale.span(), m_symbolic);
        m_factor = SupernodalFactor::factorise(m_symbolic, shifted, m_kernels, m_options, m_budget);
    }
    m_hasFactor = true;
    ++m_factorisationCount;
    return {shift, m_factor.inertia()};
}

void BucklingPencil::solve(DenseMatrixView block) const
{
    if (!m_hasFactor)
        throw std::logic_error("BucklingPencil::solve: no factor yet; call factorise(shift) first");
    // (K + σK_d)⁻¹ = S·(S·(K + σK_d)·S)⁻¹·S.
    scaleRows(block, m_scale.span());
    FactorSolve(m_factor, m_kernels).solve(block, m_options.cancellation);
    scaleRows(block, m_scale.span());
}

void BucklingPencil::multiplyMass(ConstDenseMatrixView x, DenseMatrixView y) const
{
    base::ThreadPool* pool = m_kernels.options().pool;
    if (m_blocks)
        m_differentialProduct->multiply(x, y, pool, m_options.cancellation);
    else
        m_differential->multiply(x, y, pool, m_options.cancellation);
    for (std::size_t j = 0; j < y.columns; ++j)
    {
        for (std::size_t i = 0; i < y.rows; ++i)
            y(i, j) = -y(i, j);
    }
}

void BucklingPencil::multiplyInnerProduct(ConstDenseMatrixView x, DenseMatrixView y) const
{
    base::ThreadPool* pool = m_kernels.options().pool;
    if (m_blocks)
        m_stiffnessProduct->multiply(x, y, pool, m_options.cancellation);
    else
        m_stiffness->multiply(x, y, pool, m_options.cancellation);
}

std::uint64_t BucklingPencil::estimateMemoryBytes(const SymbolicFactor& symbolic, std::size_t threadCount)
{
    return SupernodalFactor::estimateMemoryBytes(symbolic, threadCount, PivotingMode::Indefinite);
}

} // namespace oos::linalg
