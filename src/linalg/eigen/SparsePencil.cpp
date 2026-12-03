#include "oos/linalg/eigen/SparsePencil.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/InternalError.hpp"
#include "oos/base/errors/SolverError.hpp"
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
#include <utility>

namespace oos::linalg
{
namespace
{

// The diagonal of a scalar matrix, one value per equation (0 where it is not stored).
base::BudgetedBuffer<double> diagonalOf(const LeadingBlock& matrix, base::MemoryBudget& budget)
{
    const auto dimension = static_cast<std::size_t>(matrix.dimension());
    base::BudgetedBuffer<double> diagonal(budget, dimension, "eigenvalue pencil: diagonal");
    const auto begins = matrix.columnBegins();
    const auto ends = matrix.columnEnds();
    for (std::size_t j = 0; j < dimension; ++j)
        for (auto k = static_cast<std::size_t>(begins[j]); k < static_cast<std::size_t>(ends[j]); ++k)
            if (static_cast<std::size_t>(matrix.rowIndices()[k]) == j)
            {
                diagonal[j] = matrix.values()[k];
                break;
            }
    return diagonal;
}

// min K_ii / M_ii over M_ii > 0 and K_ii > 0, after checking that the mass diagonal is finite and not negative.
double diagonalRayleighBoundOf(std::span<const double> stiffness, std::span<const double> mass)
{
    double bound = std::numeric_limits<double>::infinity();
    for (std::size_t j = 0; j < mass.size(); ++j)
    {
        const double m = mass[j];
        if (!std::isfinite(m) || m < 0.0)
            throw base::SolverError(base::concatenate(
                {"eigenvalue analysis: the mass matrix has the diagonal term ", std::to_string(m), " at equation ",
                 std::to_string(j),
                 "; the Lanczos method needs a positive semi-definite mass matrix (no negative or infinite mass): "
                 "check the masses and densities of the model"}));
        const double k = stiffness[j];
        if (m > 0.0 && k > 0.0)
            bound = std::min(bound, k / m);
    }
    return bound;
}

// Whether every off-diagonal term of a scalar matrix is zero.
bool isDiagonal(const LeadingBlock& matrix)
{
    const auto values = matrix.values();
    const auto rows = matrix.rowIndices();
    const auto begins = matrix.columnBegins();
    const auto ends = matrix.columnEnds();
    for (std::size_t j = 0; j < static_cast<std::size_t>(matrix.dimension()); ++j)
        for (auto k = static_cast<std::size_t>(begins[j]); k < static_cast<std::size_t>(ends[j]); ++k)
            if (static_cast<std::size_t>(rows[k]) != j && values[k] != 0.0)
                return false;
    return true;
}

// Whether the terms that are not zero are few enough beside the stored terms for a copy of them alone
// (SparsePencil::COMPACT_MASS_SHARE).
bool storesMostlyZeros(std::int64_t terms, std::int64_t zeroTerms)
{
    return static_cast<double>(terms - zeroTerms) <= SparsePencil::COMPACT_MASS_SHARE * static_cast<double>(terms);
}

// Whether a matrix in node blocks stores mostly zeros on the equations of its index.
bool storesMostlyZeros(const BlockSparseMatrix& matrix, const OwnedBlocks& blocks)
{
    std::int64_t terms = 0;
    std::int64_t zeroTerms = 0;
    for (const std::int32_t owner : blocks.owners())
        blocks.forEachTerm(matrix, owner,
                           [&](std::int32_t, std::int32_t, double value)
                           {
                               ++terms;
                               zeroTerms += value == 0.0 ? 1 : 0;
                           });
    return storesMostlyZeros(terms, zeroTerms);
}

// Whether every off-diagonal term of a matrix in node blocks is zero on the equations of its index.
bool isDiagonal(const BlockSparseMatrix& matrix, const OwnedBlocks& blocks)
{
    bool isDiagonalSoFar = true;
    for (const std::int32_t owner : blocks.owners())
    {
        blocks.forEachTerm(matrix, owner, [&](std::int32_t row, std::int32_t column, double value)
                           { isDiagonalSoFar = isDiagonalSoFar && (row == column || value == 0.0); });
        if (!isDiagonalSoFar)
            return false;
    }
    return true;
}

} // namespace

SparsePencil::SparsePencil(const SymbolicFactor& symbolic, const LeadingBlock& stiffness, const LeadingBlock& mass,
                           const DenseKernels& kernels, const FactorOptions& options, base::MemoryBudget& budget)
    : m_symbolic(symbolic),
      m_dimension(stiffness.dimension()),
      m_stiffness(stiffness),
      m_mass(mass),
      m_kernels(kernels),
      m_options(options),
      m_budget(budget)
{
    if (!stiffness.hasSameStructure(mass))
        throw std::invalid_argument(base::concatenate(
            {"SparsePencil: the stiffness and mass matrices must have the same structure, found ",
             std::to_string(stiffness.termCount()), " and ", std::to_string(mass.termCount()),
             " terms (or other rows); assemble both on one sparse pattern and convert them with one DOF selection"}));
    if (static_cast<std::int64_t>(stiffness.dimension()) != symbolic.dofCount())
        throw std::invalid_argument(
            base::concatenate({"SparsePencil: the matrices have ", std::to_string(stiffness.dimension()),
                               " equations, the symbolic factor ", std::to_string(symbolic.dofCount()),
                               "; analyse the pattern the matrices were converted on"}));
    m_options.pivoting = PivotingMode::Indefinite;
    base::BudgetedBuffer<double> massDiagonal = diagonalOf(mass, budget);
    {
        const base::BudgetedBuffer<double> stiffnessDiagonal = diagonalOf(stiffness, budget);
        m_diagonalRayleighBound = diagonalRayleighBoundOf(stiffnessDiagonal.span(), massDiagonal.span());
        m_scale = pencilScaleOf(stiffnessDiagonal.span(), budget);
    }
    // PERFORMANCE: a lumped mass is stored on the pattern of K (one structure for both, so that K − σM is read term
    // by term), but only its diagonal is non-zero: its products use the diagonal, n multiplications per column in
    // place of a pass over the whole pattern. The bits are those of the general product (the zero terms add ±0).
    // Measured: 3 000-DOF space truss, 20 modes: the mass products from 99 ms to 0.7 ms, the solve from 231 to 128 ms.
    if (isDiagonal(mass))
        m_massDiagonal = std::move(massDiagonal);
    else
        keepMassTermsOf(mass);
}

SparsePencil::SparsePencil(const SymbolicFactor& symbolic, const BlockSparseMatrix& stiffness,
                           const BlockSparseMatrix& mass, const DofSelection& selection, const DenseKernels& kernels,
                           const FactorOptions& options, base::MemoryBudget& budget)
    : m_symbolic(symbolic),
      m_dimension(selection.keptDofCount()),
      m_stiffnessBlocks(&stiffness),
      m_massBlocks(&mass),
      m_kernels(kernels),
      m_options(options),
      m_budget(budget)
{
    if (&stiffness.pattern() != &mass.pattern())
        throw std::invalid_argument("SparsePencil: the stiffness and mass matrices must be on one sparse pattern; "
                                    "assemble both on the pattern of the stiffness");
    if (static_cast<std::int64_t>(selection.keptDofCount()) != symbolic.dofCount())
        throw std::invalid_argument(
            base::concatenate({"SparsePencil: the selection has ", std::to_string(selection.keptDofCount()),
                               " equations, the symbolic factor ", std::to_string(symbolic.dofCount()),
                               "; give the selection the symbolic factor was analysed with"}));
    m_options.pivoting = PivotingMode::Indefinite;
    m_blocks.emplace(stiffness.pattern(), selection, budget);
    base::BudgetedBuffer<double> massDiagonal = m_blocks->diagonalOf(mass, budget);
    {
        const base::BudgetedBuffer<double> stiffnessDiagonal = m_blocks->diagonalOf(stiffness, budget);
        m_diagonalRayleighBound = diagonalRayleighBoundOf(stiffnessDiagonal.span(), massDiagonal.span());
        m_scale = pencilScaleOf(stiffnessDiagonal.span(), budget);
    }
    if (isDiagonal(mass, *m_blocks))
    {
        m_massDiagonal = std::move(massDiagonal);
        return;
    }
    // A coupled mass that stores mostly zeros: its terms that are not zero, taken from a scalar copy that is given
    // back at once (the products of a pencil of scalar matrices, to the bit).
    if (storesMostlyZeros(mass, *m_blocks))
    {
        const SymmetricCsc scalarMass = SymmetricCsc::fromBlocks(mass, selection, budget, kernels.options().pool);
        if (!keepMassTermsOf(scalarMass))
            throw base::InternalError("SparsePencil: the mass in blocks and its scalar copy disagree on their "
                                      "zero terms (a bug of O_o_Solver, report it)");
        return;
    }
    // PERFORMANCE: any other coupled mass is multiplied from its blocks: no scalar copy of it is kept (12 bytes a
    // term beside its blocks through the solve). Measured on normal modes with the coupled mass of the elements, the
    // smallest budget the run passes in and its eigenvalue solve on six threads: a block of solids of 92 160
    // equations from 1 046 MB to 1 008 MB and from 4.2 s to 3.7 s; a frame of bars of 48 000 equations from 788 MB to
    // 770 MB and from 2.7 s to 2.3 s. The coupled mass of shells stores mostly zeros and keeps its terms that are
    // not zero.
    m_massProduct.emplace(mass, selection, budget);
}

bool SparsePencil::keepMassTermsOf(const LeadingBlock& mass)
{
    // PERFORMANCE: a coupled mass that stores mostly zeros is multiplied by its non-zero terms alone, the same bits
    // (SymmetricCsc::withoutZeroTerms). Measured on the eigenvalue solve of 10 000 quadrilateral shells of the
    // classic formulation (60 006 equations, 1.6 M terms of which 58 000 are not zero): the solve from 6.8 s to
    // 6.1 s; of 1 152 triangular shells of the mixed hybrid formulation (2.9 M terms, 0.85 M not zero): from 6.8 s to
    // 5.9 s.
    if (storesMostlyZeros(mass.termCount(), mass.zeroTermCount()))
    {
        m_massTerms = SymmetricCsc::withoutZeroTerms(mass, m_budget);
        m_hasMassTerms = true;
    }
    return m_hasMassTerms;
}

ShiftFactorisation SparsePencil::factorise(double shift)
{
    // The previous factor is given back first: one factor alive at a time.
    m_hasFactor = false;
    m_factor = SupernodalFactor();
    // S·(K − σM)·S, given front by front from the blocks or from the scalar matrices: the shifted matrix is not
    // formed.
    if (m_blocks)
    {
        BlockFrontSource shifted(1.0, *m_stiffnessBlocks, -shift, *m_massBlocks, m_scale.span(), *m_blocks,
                                 m_symbolic);
        m_factor = SupernodalFactor::factorise(m_symbolic, shifted, m_kernels, m_options, m_budget);
    }
    else
    {
        ShiftedMatrixSource shifted(1.0, m_stiffness, -shift, m_mass, m_scale.span(), m_symbolic);
        m_factor = SupernodalFactor::factorise(m_symbolic, shifted, m_kernels, m_options, m_budget);
    }
    m_hasFactor = true;
    ++m_factorisationCount;
    return {shift, m_factor.inertia()};
}

void SparsePencil::solve(DenseMatrixView block) const
{
    if (!m_hasFactor)
        throw std::logic_error("SparsePencil::solve: no factor yet; call factorise(shift) first");
    // (K − σM)⁻¹ = S·(S·(K − σM)·S)⁻¹·S.
    scaleRows(block, m_scale.span());
    FactorSolve(m_factor, m_kernels).solve(block, m_options.cancellation);
    scaleRows(block, m_scale.span());
}

void SparsePencil::multiplyMass(ConstDenseMatrixView x, DenseMatrixView y) const
{
    if (m_massDiagonal.empty())
    {
        // A coupled mass: its terms that are not zero when they were kept, else the matrix where it is.
        base::ThreadPool* pool = m_kernels.options().pool;
        if (m_hasMassTerms)
            m_massTerms.multiply(x, y, pool, m_options.cancellation);
        else if (m_massProduct)
            m_massProduct->multiply(x, y, pool, m_options.cancellation);
        else
            m_mass.multiply(x, y, pool, m_options.cancellation);
        return;
    }
    const auto dimension = static_cast<std::size_t>(m_dimension);
    if (x.rows != dimension || y.rows != dimension || x.columns != y.columns)
        throw std::invalid_argument(base::concatenate(
            {"SparsePencil::multiplyMass: expected blocks of ", std::to_string(dimension),
             " rows with the same columns, found ", std::to_string(x.rows), " x ", std::to_string(x.columns), " and ",
             std::to_string(y.rows), " x ", std::to_string(y.columns)}));
    for (std::size_t j = 0; j < x.columns; ++j)
    {
        for (std::size_t i = 0; i < dimension; ++i)
            y(i, j) = m_massDiagonal[i] * x(i, j);
    }
}

std::uint64_t SparsePencil::estimateMemoryBytes(const SymbolicFactor& symbolic, const SymmetricCsc& stiffness,
                                                std::size_t threadCount)
{
    const auto dimension = static_cast<std::uint64_t>(stiffness.dimension());
    const auto nonZeros = static_cast<std::uint64_t>(stiffness.nonZeroCount());
    // The diagonal of a lumped mass or the non-zero terms of a coupled one that stores mostly zeros (the larger of the
    // two).
    const std::uint64_t termBytes = sizeof(std::int32_t) + sizeof(double);
    const auto compactTerms = static_cast<std::uint64_t>(COMPACT_MASS_SHARE * static_cast<double>(nonZeros));
    const std::uint64_t massCopy = std::max<std::uint64_t>(
        dimension * sizeof(double), (dimension + 1) * sizeof(std::int64_t) + compactTerms * termBytes);
    return massCopy + SupernodalFactor::estimateMemoryBytes(symbolic, threadCount, PivotingMode::Indefinite);
}

} // namespace oos::linalg
