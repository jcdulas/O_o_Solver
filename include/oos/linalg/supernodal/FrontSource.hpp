#pragma once

#include "oos/linalg/dense/DenseMatrixView.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>

namespace oos::linalg
{

// The front of one supernode as a front source fills it: its positions are its columns [0, columnCount) (equations
// firstColumn + k) then its rows R(s), ascending; `panel` holds the columns over every position (order × columnCount),
// `contribution` the block of the rows (rowCount × rowCount, lower triangle, column-major of its leading dimension).
// The caller adds to them; they hold the children's terms afterwards. In an indefinite factorisation's front (the
// factor out of core of a front source, MultifrontalDriver) the `delayedCount` columns its children delayed lie
// between its columns and its rows in the panel's rows: the positions stay those above (a source's terms never reach a
// delayed equation), at() skips them.
struct FrontTerms
{
    std::int32_t supernode = 0;
    std::int32_t firstColumn = 0;
    std::int32_t columnCount = 0;
    std::int32_t delayedCount = 0;
    std::span<const std::int32_t> rows;
    DenseMatrixView panel;
    DenseMatrixView contribution;

    [[nodiscard]] std::int32_t order() const noexcept { return columnCount + static_cast<std::int32_t>(rows.size()); }
    // The position of an equation in the front, or −1 when the front does not hold it.
    [[nodiscard]] std::int32_t positionOf(std::int32_t equation) const noexcept;
    // The term (i, j) of the front, for positions i and j in either order (the lower triangle is stored).
    [[nodiscard]] double& at(std::int32_t i, std::int32_t j) noexcept
    {
        if (i < j)
            std::swap(i, j);
        if (j < columnCount)
            return panel(static_cast<std::size_t>(i < columnCount ? i : i + delayedCount), static_cast<std::size_t>(j));
        return contribution(static_cast<std::size_t>(i - columnCount), static_cast<std::size_t>(j - columnCount));
    }
};

// A matrix given front by front, no matrix assembled (the pencils from the elements, a matrix held whole through
// MatrixFrontSource): when the front of a supernode is assembled, the source adds its terms (each term of the matrix
// once over all the fronts: a term (i, j) in the front of a supernode that holds both i and j, eliminated there or
// carried up to an ancestor by the update matrices). Its terms come before the children's update matrices in each
// sum, the order a matrix's entries take (assembleFront).
//
// Thread-safety: addTerms() is called once for each supernode by every factorisation that makes it, concurrently for
// distinct supernodes (the subtrees run in parallel): it must give the same terms in the same order every time and be
// safe concurrently.
class FrontSource
{
public:
    virtual ~FrontSource() = default;
    // Adds the terms of the front of supernode s (FrontTerms; cleared before).
    virtual void addTerms(FrontTerms& front) = 0;
    // The diagonal of the matrix (every term on it summed) on the columns of supernode s, for the MaxDiagonalRatio
    // ratio of the pivot diagnostics (a_jj / d_j): `values` holds columnCount(s) values.
    virtual void diagonal(std::int32_t supernode, std::span<double> values) const = 0;
};

} // namespace oos::linalg
