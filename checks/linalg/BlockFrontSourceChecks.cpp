// The checks of the factorisation of a matrix in node blocks read front by front (linalg::BlockFrontSource): its
// factor and its ratio test have the bits of the factorisation of the scalar copy of the matrix
// (linalg::SymmetricCsc::fromBlocks), in both pivoting modes, with DOFs eliminated and nodes of several sizes. And
// of the shifted matrix of an eigenvalue pencil, S·(K − σM)·S, given front by front from the scalar matrices
// (linalg::ShiftedMatrixSource) or from the blocks: the factor of the matrix formed whole. And of what else reads the
// blocks in place of a scalar copy: the products (linalg::BlockProduct, the products of the copy to rounding, the
// same bits whatever the grouping of the columns), the pencils of normal modes and of buckling on blocks and the
// bordered system of an eigenpair made from blocks. And of a matrix read as it was before a change made in place,
// from the blocks saved before the change (linalg::SavedBlocks, linalg::OriginalMatrix).

#include "CheckRunner.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/dense/DenseKernels.hpp"
#include "oos/linalg/dense/DenseMatrix.hpp"
#include "oos/linalg/eigen/BorderedEigenSystem.hpp"
#include "oos/linalg/eigen/BucklingPencil.hpp"
#include "oos/linalg/eigen/ShiftedMatrixSource.hpp"
#include "oos/linalg/eigen/SparsePencil.hpp"
#include "oos/linalg/kernels/KernelKind.hpp"
#include "oos/linalg/ordering/ApproximateMinimumDegree.hpp"
#include "oos/linalg/ordering/NodeGraph.hpp"
#include "oos/linalg/ordering/NodePermutation.hpp"
#include "oos/linalg/sparse/BlockProduct.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/linalg/sparse/DofSelection.hpp"
#include "oos/linalg/sparse/OriginalMatrix.hpp"
#include "oos/linalg/sparse/OwnedBlocks.hpp"
#include "oos/linalg/sparse/SavedBlocks.hpp"
#include "oos/linalg/sparse/SparsePattern.hpp"
#include "oos/linalg/sparse/SymmetricCsc.hpp"
#include "oos/linalg/supernodal/BlockFrontSource.hpp"
#include "oos/linalg/supernodal/SupernodalFactor.hpp"
#include "oos/linalg/symbolic/Amalgamation.hpp"
#include "oos/linalg/symbolic/SymbolicFactor.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <random>
#include <span>
#include <string>
#include <vector>

using oos::linalg::BlockSparseMatrix;
using oos::linalg::DenseKernels;
using oos::linalg::DenseMatrix;
using oos::linalg::DofSelection;
using oos::linalg::FactorOptions;
using oos::linalg::FactorPanel;
using oos::linalg::KernelKind;
using oos::linalg::NodeGraph;
using oos::linalg::PivotingMode;
using oos::linalg::SparsePattern;
using oos::linalg::SupernodalFactor;
using oos::linalg::SymbolicFactor;
using oos::linalg::SymmetricCsc;

namespace
{

// A grid of SIDE × SIDE nodes, each next to its eight neighbours (the pattern of quadrilaterals), with 6 DOFs at a
// node, or 1 at every seventh (a scalar point), and a DOF in eleven eliminated (a constraint).
constexpr std::int32_t SIDE = 23;
constexpr std::int32_t NODE_COUNT = SIDE * SIDE;
constexpr std::uint64_t BUDGET_BYTES = std::uint64_t{1} << 28;
constexpr std::uint32_t SEED = 11;
constexpr int GRID_DOFS = 6;
constexpr std::int32_t SCALAR_EVERY = 7;
constexpr std::int32_t ELIMINATED_EVERY = 11;
// Added to the diagonal: 60 makes the matrix positive definite (each row holds at most 53 terms within ±1), 2 leaves
// it indefinite (a shifted matrix).
constexpr double DEFINITE_DIAGONAL = 60.0;
constexpr double INDEFINITE_DIAGONAL = 2.0;
// The shift of the pencil of the third check (both matrices have the same raised diagonal: K - M is indefinite), and
// the seed of its second matrix.
constexpr double SHIFT = 1.0;
constexpr std::uint32_t SECOND_SEED = 29;
// The scales of its equations: the powers of two 1, 1/2, ... 1/16 in turn (a pencil's scales are powers of two).
constexpr int SCALE_PERIOD = 5;
// The seeds of the vectors of the checks of the products, and the root of the bordered system (not an eigenvalue of
// its pencil: the system is then regular).
constexpr std::uint32_t VECTOR_SEED = 43;
constexpr double BORDER_ROOT = 0.37;
// One block in this many is changed in the check of the matrix read as it was before a change.
constexpr std::int64_t CHANGED_EVERY = 7;
// More columns than two tasks of the product of a matrix in node blocks take (16 each).
constexpr std::size_t MANY_COLUMNS = 37;
// The most columns of a product made in one pass (SymmetricCsc::MULTIPLY_GROUP_COLUMNS).
constexpr std::size_t GROUP_COLUMNS = SymmetricCsc::MULTIPLY_GROUP_COLUMNS;
// The largest difference, beside the largest value, of two sums of the same terms in two orders: a row of the
// matrices of the checks holds some 50 terms, each sum rounding to 1.1e-16 of its partial value.
constexpr double ROUNDING_TOLERANCE = 1e-13;
// The same on the solution of the bordered system of the last check.
constexpr double BORDER_TOLERANCE = 1e-9;

double uniform(std::mt19937& random)
{
    return static_cast<double>(random()) / 4294967296.0;
}

NodeGraph gridGraph(oos::base::MemoryBudget& budget)
{
    std::vector<std::int64_t> offsets{0};
    std::vector<std::int32_t> neighbours;
    for (std::int32_t j = 0; j < SIDE; ++j)
        for (std::int32_t i = 0; i < SIDE; ++i)
        {
            for (std::int32_t dj = -1; dj <= 1; ++dj)
                for (std::int32_t di = -1; di <= 1; ++di)
                {
                    const std::int32_t a = i + di;
                    const std::int32_t b = j + dj;
                    if ((di != 0 || dj != 0) && a >= 0 && b >= 0 && a < SIDE && b < SIDE)
                        neighbours.push_back(a + SIDE * b);
                }
            offsets.push_back(static_cast<std::int64_t>(neighbours.size()));
        }
    return NodeGraph::fromAdjacency(NODE_COUNT, offsets, neighbours, budget);
}

// The model of a check: the graph, the DOFs of its nodes and those eliminated.
struct Model
{
    std::vector<std::uint8_t> dofCounts;
    std::vector<std::uint8_t> isEliminated; // per node-major DOF
    std::vector<std::int32_t> weights;      // the kept DOFs of each node
};

Model makeModel()
{
    Model model;
    std::int64_t dof = 0;
    for (std::int32_t node = 0; node < NODE_COUNT; ++node)
    {
        const int count = node % SCALAR_EVERY == 3 ? 1 : GRID_DOFS;
        model.dofCounts.push_back(static_cast<std::uint8_t>(count));
        std::int32_t kept = 0;
        for (int c = 0; c < count; ++c, ++dof)
        {
            // A scalar point keeps its DOF: every node of the graph then has an equation.
            const bool isRemoved = count > 1 && dof % ELIMINATED_EVERY == 5;
            model.isEliminated.push_back(isRemoved ? 1 : 0);
            kept += isRemoved ? 0 : 1;
        }
        model.weights.push_back(kept);
    }
    return model;
}

// A symmetric matrix on the pattern: random terms within ±1 in every block, `diagonal` added to the diagonal.
BlockSparseMatrix randomMatrix(const SparsePattern& pattern, double diagonal, oos::base::MemoryBudget& budget,
                               std::uint32_t seed = SEED)
{
    BlockSparseMatrix matrix(pattern, budget, "check: matrix");
    std::mt19937 random(seed);
    for (std::int32_t column = 0; column < pattern.nodeCount(); ++column)
        for (std::int64_t block = pattern.columnBegin(column); block < pattern.columnBegin(column + 1); ++block)
        {
            const auto rows = static_cast<std::size_t>(pattern.nodeDofCount(pattern.blockRow(block)));
            const auto columns = static_cast<std::size_t>(pattern.nodeDofCount(column));
            const std::span<double> values = matrix.blockValues(block);
            for (std::size_t c = 0; c < columns; ++c)
                for (std::size_t r = 0; r < rows; ++r)
                    values[c * rows + r] = 2.0 * uniform(random) - 1.0;
            if (pattern.blockRow(block) != column)
                continue;
            // A diagonal block is stored whole: made symmetric, the diagonal raised.
            for (std::size_t c = 0; c < columns; ++c)
            {
                for (std::size_t r = 0; r < c; ++r)
                    values[c * rows + r] = values[r * rows + c];
                values[c * rows + c] += diagonal;
            }
        }
    return matrix;
}

// The matrix with the terms of its blocks off the diagonal set to zero, but the first of each: a coupled matrix that
// stores mostly zeros (a mass that couples fewer DOFs than the stiffness whose pattern it is stored on).
BlockSparseMatrix mostlyZeros(const SparsePattern& pattern, BlockSparseMatrix matrix)
{
    for (std::int32_t column = 0; column < pattern.nodeCount(); ++column)
        for (std::int64_t block = pattern.columnBegin(column) + 1; block < pattern.columnBegin(column + 1); ++block)
        {
            const std::span<double> values = matrix.blockValues(block);
            std::fill(values.begin() + 1, values.end(), 0.0);
        }
    return matrix;
}

// Whether two factors hold the same panels, bit by bit.
bool haveSamePanels(const SupernodalFactor& a, const SupernodalFactor& b)
{
    if (a.supernodeCount() != b.supernodeCount())
        return false;
    for (std::int32_t s = 0; s < a.supernodeCount(); ++s)
    {
        const FactorPanel first = a.panel(s);
        const FactorPanel second = b.panel(s);
        if (first.rows.size() != second.rows.size() || first.values.columns != second.values.columns ||
            std::memcmp(first.rows.data(), second.rows.data(), first.rows.size() * sizeof(std::int32_t)) != 0)
            return false;
        for (std::size_t c = 0; c < first.values.columns; ++c)
            if (std::memcmp(first.values.pointer(0, c), second.values.pointer(0, c),
                            first.values.rows * sizeof(double)) != 0)
                return false;
    }
    return true;
}

// The pattern, the symbolic factor and the selection two matrices of a check are made on.
struct Assembly
{
    explicit Assembly(oos::base::MemoryBudget& budget)
        : graph(gridGraph(budget)),
          model(makeModel()),
          symbolic(SymbolicFactor::analyse(
              graph, model.weights, oos::linalg::ApproximateMinimumDegree().order(graph, model.weights, {}, budget),
              0, oos::linalg::AmalgamationThresholds{}, budget)),
          pattern(graph, model.dofCounts, budget),
          selection(model.dofCounts, model.isEliminated, symbolic.nodeOrder().nodes(), budget)
    {
    }

    NodeGraph graph;
    Model model;
    SymbolicFactor symbolic;
    SparsePattern pattern;
    DofSelection selection;
};

// A block of random vectors within ±1.
DenseMatrix randomVectors(std::size_t rows, std::size_t columns, std::uint32_t seed, oos::base::MemoryBudget& budget)
{
    std::mt19937 random(seed);
    DenseMatrix block(budget, rows, columns, "check: vectors");
    for (std::size_t c = 0; c < columns; ++c)
        for (std::size_t r = 0; r < rows; ++r)
            block(r, c) = 2.0 * uniform(random) - 1.0;
    return block;
}

// Whether two blocks hold the same values, bit by bit.
bool haveSameBits(const DenseMatrix& a, const DenseMatrix& b)
{
    if (a.rows() != b.rows() || a.columns() != b.columns())
        return false;
    for (std::size_t c = 0; c < a.columns(); ++c)
        if (std::memcmp(a.view().pointer(0, c), b.view().pointer(0, c), a.rows() * sizeof(double)) != 0)
            return false;
    return true;
}

// The largest difference between two blocks, beside the largest value of the first.
double relativeDifference(const DenseMatrix& a, const DenseMatrix& b)
{
    double largest = 0.0;
    double difference = 0.0;
    for (std::size_t c = 0; c < a.columns(); ++c)
        for (std::size_t r = 0; r < a.rows(); ++r)
        {
            largest = std::max(largest, std::abs(a(r, c)));
            difference = std::max(difference, std::abs(a(r, c) - b(r, c)));
        }
    return largest > 0.0 ? difference / largest : difference;
}

void checkMode(oos::checks::CheckRunner& runner, PivotingMode pivoting, double diagonal, const std::string& name)
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const NodeGraph graph = gridGraph(budget);
    const Model model = makeModel();
    const oos::linalg::NodePermutation order =
        oos::linalg::ApproximateMinimumDegree().order(graph, model.weights, {}, budget);
    const SymbolicFactor symbolic =
        SymbolicFactor::analyse(graph, model.weights, order, 0, oos::linalg::AmalgamationThresholds{}, budget);
    const SparsePattern pattern(graph, model.dofCounts, budget);
    const BlockSparseMatrix matrix = randomMatrix(pattern, diagonal, budget);
    const DofSelection selection(model.dofCounts, model.isEliminated, symbolic.nodeOrder().nodes(), budget);
    runner.expect(selection.keptDofCount() == symbolic.dofCount(), name + ": the equations of the symbolic factor");

    const DenseKernels kernels(KernelKind::Reference);
    FactorOptions options;
    options.pivoting = pivoting;
    const SymmetricCsc scalar = SymmetricCsc::fromBlocks(matrix, selection, budget);
    const SupernodalFactor fromScalar = SupernodalFactor::factorise(symbolic, scalar, kernels, options, budget);
    const oos::linalg::OwnedBlocks blocks(pattern, selection, budget);
    oos::linalg::BlockFrontSource source(matrix, blocks, symbolic);
    const SupernodalFactor fromBlocks = SupernodalFactor::factorise(symbolic, source, kernels, options, budget);

    runner.expect(haveSamePanels(fromScalar, fromBlocks), name + ": the panels of the factor of the scalar copy");
    runner.expect(fromScalar.inertia().negative == fromBlocks.inertia().negative &&
                      fromScalar.inertia().positive == fromBlocks.inertia().positive,
                  name + ": the same inertia");
    if (pivoting == PivotingMode::PositiveDefinite)
    {
        const double ratio = fromScalar.pivotDiagnostics().largestRatio();
        runner.expect(ratio > 1.0 && ratio == fromBlocks.pivotDiagnostics().largestRatio(),
                      name + ": the largest ratio of the ratio test, read on the diagonal of the blocks");
    }
}

} // namespace

CHECK_CASE("block front source: a positive definite factor has the bits of the factor of the scalar copy")
{
    checkMode(runner, PivotingMode::PositiveDefinite, DEFINITE_DIAGONAL, "positive definite");
}

CHECK_CASE("block front source: an indefinite factor has the bits of the factor of the scalar copy")
{
    checkMode(runner, PivotingMode::Indefinite, INDEFINITE_DIAGONAL, "indefinite");
}

CHECK_CASE("shifted sources: K - sigma M given front by front has the factor of the shifted matrix formed whole")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const NodeGraph graph = gridGraph(budget);
    const Model model = makeModel();
    const oos::linalg::NodePermutation order =
        oos::linalg::ApproximateMinimumDegree().order(graph, model.weights, {}, budget);
    const SymbolicFactor symbolic =
        SymbolicFactor::analyse(graph, model.weights, order, 0, oos::linalg::AmalgamationThresholds{}, budget);
    const SparsePattern pattern(graph, model.dofCounts, budget);
    const BlockSparseMatrix stiffness = randomMatrix(pattern, DEFINITE_DIAGONAL, budget);
    const BlockSparseMatrix mass = randomMatrix(pattern, DEFINITE_DIAGONAL, budget, SECOND_SEED);
    const DofSelection selection(model.dofCounts, model.isEliminated, symbolic.nodeOrder().nodes(), budget);
    std::vector<double> scale(static_cast<std::size_t>(selection.keptDofCount())); // one per equation
    for (std::size_t equation = 0; equation < scale.size(); ++equation)
        scale[equation] = 1.0 / static_cast<double>(1 << (equation % SCALE_PERIOD));

    const DenseKernels kernels(KernelKind::Reference);
    FactorOptions options;
    options.pivoting = PivotingMode::Indefinite;
    // The reference: the shifted matrix formed whole, as the pencils formed it, then factorised.
    const SymmetricCsc scalarStiffness = SymmetricCsc::fromBlocks(stiffness, selection, budget);
    const SymmetricCsc scalarMass = SymmetricCsc::fromBlocks(mass, selection, budget);
    SymmetricCsc shifted = SymmetricCsc::combine(1.0, scalarStiffness, -SHIFT, scalarMass, budget);
    shifted.scaleSymmetric(scale);
    const SupernodalFactor reference = SupernodalFactor::factorise(symbolic, shifted, kernels, options, budget);
    runner.expect(reference.inertia().negative > 0 && reference.inertia().positive > 0,
                  "the shifted matrix of the check is indefinite");

    oos::linalg::ShiftedMatrixSource fromScalars(1.0, scalarStiffness, -SHIFT, scalarMass, scale, symbolic);
    const SupernodalFactor ofScalars = SupernodalFactor::factorise(symbolic, fromScalars, kernels, options, budget);
    runner.expect(haveSamePanels(reference, ofScalars), "from the two scalar matrices: the panels of the reference");

    const oos::linalg::OwnedBlocks blocks(pattern, selection, budget);
    oos::linalg::BlockFrontSource fromBlocks(1.0, stiffness, -SHIFT, mass, scale, blocks, symbolic);
    const SupernodalFactor ofBlocks = SupernodalFactor::factorise(symbolic, fromBlocks, kernels, options, budget);
    runner.expect(haveSamePanels(reference, ofBlocks),
                  "from the blocks of the two matrices: the panels of the reference");
    runner.expect(reference.inertia().negative == ofScalars.inertia().negative &&
                      reference.inertia().negative == ofBlocks.inertia().negative,
                  "the same inertia from the three");
}

CHECK_CASE("block product: the products of the scalar copy to rounding, the same bits whatever the columns")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const Assembly assembly(budget);
    const BlockSparseMatrix matrix = randomMatrix(assembly.pattern, INDEFINITE_DIAGONAL, budget);
    const SymmetricCsc scalar = SymmetricCsc::fromBlocks(matrix, assembly.selection, budget);
    const oos::linalg::BlockProduct product(matrix, assembly.selection, budget);
    const auto equations = static_cast<std::size_t>(assembly.selection.keptDofCount());
    runner.expect(product.dimension() == scalar.dimension(), "the equations of the scalar copy");

    // Fewer columns than a group, a whole group, and more than two groups.
    for (const std::size_t columns : {std::size_t{1}, std::size_t{3}, GROUP_COLUMNS, 2 * GROUP_COLUMNS + 3})
    {
        const DenseMatrix block = randomVectors(equations, columns, VECTOR_SEED + 1, budget);
        DenseMatrix ofScalar(budget, equations, columns, "check: product");
        DenseMatrix ofBlocks(budget, equations, columns, "check: product");
        scalar.multiply(block.view(), ofScalar.view());
        product.multiply(block.view(), ofBlocks.view());
        runner.expect(relativeDifference(ofScalar, ofBlocks) < ROUNDING_TOLERANCE,
                      std::to_string(columns) + " columns: the products of the scalar copy");
        // Each column alone, by the serial product: the bits it has in the block.
        bool hasBitsOfColumns = true;
        std::vector<double> alone(equations);
        for (std::size_t c = 0; c < columns; ++c)
        {
            product.multiply({block.view().pointer(0, c), equations}, alone);
            hasBitsOfColumns =
                hasBitsOfColumns && std::memcmp(alone.data(), &ofBlocks(0, c), equations * sizeof(double)) == 0;
        }
        runner.expect(hasBitsOfColumns, std::to_string(columns) + " columns: the bits of the products one by one");
    }
}

CHECK_CASE("buckling pencil: on blocks, the solves of the pencil of the scalar copies and its products to rounding")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const Assembly assembly(budget);
    const BlockSparseMatrix stiffness = randomMatrix(assembly.pattern, DEFINITE_DIAGONAL, budget);
    const BlockSparseMatrix differential = randomMatrix(assembly.pattern, INDEFINITE_DIAGONAL, budget, SECOND_SEED);
    const SymmetricCsc scalarStiffness = SymmetricCsc::fromBlocks(stiffness, assembly.selection, budget);
    const SymmetricCsc scalarDifferential = SymmetricCsc::fromBlocks(differential, assembly.selection, budget);
    const DenseKernels kernels(KernelKind::Reference);
    oos::linalg::BucklingPencil ofScalars(assembly.symbolic, scalarStiffness, scalarDifferential, kernels, {},
                                          budget);
    oos::linalg::BucklingPencil ofBlocks(assembly.symbolic, stiffness, differential, assembly.selection, kernels, {},
                                         budget);
    runner.expect(ofScalars.dimension() == ofBlocks.dimension(), "the same equations");
    runner.expect(ofScalars.diagonalRayleighBound() == ofBlocks.diagonalRayleighBound(),
                  "the same bound of the diagonal Rayleigh quotients");

    const auto equations = static_cast<std::size_t>(ofScalars.dimension());
    const std::size_t columns = GROUP_COLUMNS + 1;
    const DenseMatrix x = randomVectors(equations, columns, VECTOR_SEED, budget);
    DenseMatrix first(budget, equations, columns, "check: product");
    DenseMatrix second(budget, equations, columns, "check: product");
    ofScalars.multiplyMass(x.view(), first.view());
    ofBlocks.multiplyMass(x.view(), second.view());
    runner.expect(relativeDifference(first, second) < ROUNDING_TOLERANCE, "the products with B = -K_d");
    ofScalars.multiplyInnerProduct(x.view(), first.view());
    ofBlocks.multiplyInnerProduct(x.view(), second.view());
    runner.expect(relativeDifference(first, second) < ROUNDING_TOLERANCE, "the products with K");

    // K + sigma K_d at a shift where it is indefinite: the same inertia, and the same solutions to the bit (the
    // factorisation reads each term once, whatever the order).
    const oos::linalg::ShiftFactorisation scalarShift = ofScalars.factorise(SHIFT * DEFINITE_DIAGONAL);
    const oos::linalg::ShiftFactorisation blockShift = ofBlocks.factorise(SHIFT * DEFINITE_DIAGONAL);
    runner.expect(scalarShift.inertia.negative > 0 && scalarShift.inertia.negative == blockShift.inertia.negative,
                  "the same inertia of an indefinite shifted matrix");
    DenseMatrix solvedScalar = randomVectors(equations, columns, VECTOR_SEED + 2, budget);
    DenseMatrix solvedBlocks = randomVectors(equations, columns, VECTOR_SEED + 2, budget);
    ofScalars.solve(solvedScalar.view());
    ofBlocks.solve(solvedBlocks.view());
    runner.expect(haveSameBits(solvedScalar, solvedBlocks), "the solutions of a solve");
}

CHECK_CASE("bordered eigen system: from blocks, the solution of the system of the scalar copies to rounding")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const Assembly assembly(budget);
    const BlockSparseMatrix stiffness = randomMatrix(assembly.pattern, DEFINITE_DIAGONAL, budget);
    const BlockSparseMatrix mass = randomMatrix(assembly.pattern, DEFINITE_DIAGONAL, budget, SECOND_SEED);
    const SymmetricCsc scalarStiffness = SymmetricCsc::fromBlocks(stiffness, assembly.selection, budget);
    const SymmetricCsc scalarMass = SymmetricCsc::fromBlocks(mass, assembly.selection, budget);
    const oos::linalg::OwnedBlocks blocks(assembly.pattern, assembly.selection, budget);
    const DenseKernels kernels(KernelKind::Reference);
    const auto equations = static_cast<std::size_t>(assembly.selection.keptDofCount());
    const DenseMatrix vectors = randomVectors(equations, 2, VECTOR_SEED, budget);
    const std::span<const double> shape(vectors.view().pointer(0, 0), equations);
    const std::span<const double> weights(vectors.view().pointer(0, 1), equations);

    const oos::linalg::BorderedEigenSystem ofScalars(scalarStiffness, scalarMass, BORDER_ROOT, shape, kernels, budget);
    const oos::linalg::BorderedEigenSystem ofBlocks(stiffness, mass, blocks, BORDER_ROOT, shape, kernels, budget);
    DenseMatrix scalarAdjoint(budget, equations, 1, "check: adjoint");
    DenseMatrix blockAdjoint(budget, equations, 1, "check: adjoint");
    const double scalarMultiplier = ofScalars.solve(weights, {&scalarAdjoint(0, 0), equations}, 1.0);
    const double blockMultiplier = ofBlocks.solve(weights, {&blockAdjoint(0, 0), equations}, 1.0);
    // The border M·phi differs by the rounding of its sums: the solution by that rounding times the conditioning of
    // the system (a few hundred here).
    runner.expect(scalarMultiplier != 0.0 &&
                      std::abs(scalarMultiplier - blockMultiplier) < BORDER_TOLERANCE * std::abs(scalarMultiplier),
                  "the same multiplier");
    runner.expect(relativeDifference(scalarAdjoint, blockAdjoint) < BORDER_TOLERANCE, "the same adjoint");
}

CHECK_CASE("sparse pencil: on blocks with a coupled mass, the factor of the scalar copies and their mass products")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const Assembly assembly(budget);
    const BlockSparseMatrix stiffness = randomMatrix(assembly.pattern, DEFINITE_DIAGONAL, budget);
    const SymmetricCsc scalarStiffness = SymmetricCsc::fromBlocks(stiffness, assembly.selection, budget);
    const DenseKernels kernels(KernelKind::Reference);
    const auto equations = static_cast<std::size_t>(assembly.selection.keptDofCount());
    const std::size_t columns = GROUP_COLUMNS + 1;
    const DenseMatrix x = randomVectors(equations, columns, VECTOR_SEED, budget);
    DenseMatrix first(budget, equations, columns, "check: product");
    DenseMatrix second(budget, equations, columns, "check: product");

    // A mass with every term of its pattern: its products read the blocks, in their order.
    {
        const BlockSparseMatrix mass = randomMatrix(assembly.pattern, DEFINITE_DIAGONAL, budget, SECOND_SEED);
        const SymmetricCsc scalarMass = SymmetricCsc::fromBlocks(mass, assembly.selection, budget);
        oos::linalg::SparsePencil ofScalars(assembly.symbolic, scalarStiffness, scalarMass, kernels, {}, budget);
        oos::linalg::SparsePencil ofBlocks(assembly.symbolic, stiffness, mass, assembly.selection, kernels, {},
                                           budget);
        runner.expect(!ofBlocks.hasDiagonalMass(), "dense mass: coupled");
        runner.expect(ofScalars.diagonalRayleighBound() == ofBlocks.diagonalRayleighBound(),
                      "dense mass: the same bound of the diagonal Rayleigh quotients");
        ofScalars.multiplyMass(x.view(), first.view());
        ofBlocks.multiplyMass(x.view(), second.view());
        runner.expect(relativeDifference(first, second) < ROUNDING_TOLERANCE,
                      "dense mass: the products of the scalar copy, to rounding");
        const oos::linalg::ShiftFactorisation scalarShift = ofScalars.factorise(SHIFT);
        const oos::linalg::ShiftFactorisation blockShift = ofBlocks.factorise(SHIFT);
        runner.expect(scalarShift.inertia.negative > 0 && scalarShift.inertia.negative == blockShift.inertia.negative,
                      "dense mass: the same inertia of an indefinite shifted matrix");
        runner.expect(haveSamePanels(ofScalars.factor(), ofBlocks.factor()),
                      "dense mass: the panels of the factor of the scalar copies");
    }
    // A coupled mass that stores mostly zeros: its products read its terms that are not zero, as those of the
    // pencil of the scalar copies do, to the bit.
    {
        const BlockSparseMatrix mass =
            mostlyZeros(assembly.pattern, randomMatrix(assembly.pattern, DEFINITE_DIAGONAL, budget, SECOND_SEED));
        const SymmetricCsc scalarMass = SymmetricCsc::fromBlocks(mass, assembly.selection, budget);
        runner.expect(3 * (scalarMass.nonZeroCount() - scalarMass.zeroTermCount()) < scalarMass.nonZeroCount(),
                      "sparse mass: fewer than a third of its terms are not zero");
        oos::linalg::SparsePencil ofScalars(assembly.symbolic, scalarStiffness, scalarMass, kernels, {}, budget);
        oos::linalg::SparsePencil ofBlocks(assembly.symbolic, stiffness, mass, assembly.selection, kernels, {},
                                           budget);
        runner.expect(!ofBlocks.hasDiagonalMass(), "sparse mass: coupled");
        ofScalars.multiplyMass(x.view(), first.view());
        ofBlocks.multiplyMass(x.view(), second.view());
        runner.expect(haveSameBits(first, second), "sparse mass: the bits of the products of the scalar copy");
    }
}

CHECK_CASE("original matrix: with the blocks saved before a change, the values and the products of the matrix before")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const Assembly assembly(budget);
    const SparsePattern& pattern = assembly.pattern;
    // The matrix before the change, twice: one is kept as the reference, the other is changed in place.
    const BlockSparseMatrix before = randomMatrix(pattern, INDEFINITE_DIAGONAL, budget);
    BlockSparseMatrix changed = randomMatrix(pattern, INDEFINITE_DIAGONAL, budget);
    std::vector<std::uint8_t> isChanged(static_cast<std::size_t>(pattern.blockCount()), 0);
    std::size_t changedCount = 0;
    for (std::int64_t block = 0; block < pattern.blockCount(); ++block)
        if (block % CHANGED_EVERY == 2)
        {
            isChanged[static_cast<std::size_t>(block)] = 1;
            ++changedCount;
        }
    const oos::linalg::SavedBlocks saved(changed, isChanged, budget, "check: saved blocks");
    std::mt19937 random(SECOND_SEED);
    for (std::int64_t block = 0; block < pattern.blockCount(); ++block)
        if (isChanged[static_cast<std::size_t>(block)] != 0)
            for (double& value : changed.blockValues(block))
                value = 2.0 * uniform(random) - 1.0;
    const oos::linalg::OriginalMatrix original(changed, saved);

    runner.expect(saved.blocks().size() == changedCount && changedCount > 0, "the flagged blocks are saved");
    runner.expect(saved.valueCount() < pattern.valueCount() / 4, "fewer values saved than a copy of the matrix");
    bool hasValues = true;
    for (std::int64_t block = 0; block < pattern.blockCount(); ++block)
    {
        const std::span<const double> expected = before.blockValues(block);
        const std::span<const double> found = original.blockValues(block);
        hasValues = hasValues && found.size() == expected.size() &&
                    std::memcmp(found.data(), expected.data(), expected.size() * sizeof(double)) == 0;
    }
    runner.expect(hasValues, "every block has the values it had before the change");

    const auto dofs = static_cast<std::size_t>(pattern.dofCount());
    for (const std::size_t columns : {std::size_t{1}, std::size_t{3}, MANY_COLUMNS})
    {
        const DenseMatrix x = randomVectors(dofs, columns, VECTOR_SEED, budget);
        DenseMatrix ofBefore(budget, dofs, columns, "check: product");
        DenseMatrix ofOriginal(budget, dofs, columns, "check: product");
        DenseMatrix ofChanged(budget, dofs, columns, "check: product");
        before.multiply(x.view(), ofBefore.view());
        original.multiply(x.view(), ofOriginal.view());
        changed.multiply(x.view(), ofChanged.view());
        runner.expect(haveSameBits(ofBefore, ofOriginal),
                      std::to_string(columns) + " columns: the bits of the products of the matrix before the change");
        runner.expect(!haveSameBits(ofBefore, ofChanged),
                      std::to_string(columns) + " columns: the changed matrix alone gives other products");
        // The serial product of each column: the bits it has in the block.
        bool hasBitsOfColumns = true;
        std::vector<double> alone(dofs);
        for (std::size_t c = 0; c < columns; ++c)
        {
            original.multiply({x.view().pointer(0, c), dofs}, alone);
            hasBitsOfColumns = hasBitsOfColumns && std::memcmp(alone.data(), &ofBefore(0, c), dofs * sizeof(double)) == 0;
        }
        runner.expect(hasBitsOfColumns, std::to_string(columns) + " columns: the bits of the products one by one");
    }

    // A matrix that was not changed is its own original, with or without an empty set of saved blocks.
    const oos::linalg::SavedBlocks none;
    const DenseMatrix x = randomVectors(dofs, 2, VECTOR_SEED + 1, budget);
    DenseMatrix expected(budget, dofs, 2, "check: product");
    DenseMatrix found(budget, dofs, 2, "check: product");
    before.multiply(x.view(), expected.view());
    oos::linalg::OriginalMatrix(before, none).multiply(x.view(), found.view());
    runner.expect(none.blocks().empty() && haveSameBits(expected, found), "no block saved: the matrix itself");
}
