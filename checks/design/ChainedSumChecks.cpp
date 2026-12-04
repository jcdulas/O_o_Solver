// The checks of the sums of scaled sparse vectors and rows (design::sumScaledSparse, sumScaledRows), which form the
// weights of an equation item from those of its arguments in one pass: they give, to the bit, what the additions of
// the terms one after the other give (design::addScaledSparse, addScaledRow), in the order of the terms.

#include "CheckRunner.hpp"
#include "oos/design/sensitivity/ResponseLinearisation.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <random>
#include <string>
#include <vector>

using oos::design::ScaledRow;
using oos::design::ScaledSparse;
using oos::design::SparseVector;
using oos::design::VariableRow;

namespace
{

constexpr std::uint32_t SEED = 11;
constexpr std::size_t TERM_COUNT = 40;
constexpr std::int64_t INDEX_COUNT = 60;
// An index is in a term with this chance: most indices are in several terms, a few in none.
constexpr double ENTRY_CHANCE = 0.25;

double uniform(std::mt19937& random)
{
    return static_cast<double>(random()) / 4294967296.0;
}

// Sorted entries of distinct indices, values of both signs and of several magnitudes (so that the order of the
// additions shows in the last bits), a few of them zero.
template <typename Entries>
Entries randomEntries(std::mt19937& random)
{
    Entries entries;
    for (std::int64_t index = 0; index < INDEX_COUNT; ++index)
    {
        if (uniform(random) >= ENTRY_CHANCE)
            continue;
        const double magnitude = uniform(random) < 0.1 ? 0.0 : std::pow(10.0, 6.0 * uniform(random) - 3.0);
        entries.emplace_back(static_cast<typename Entries::value_type::first_type>(index),
                             (uniform(random) < 0.5 ? -1.0 : 1.0) * magnitude);
    }
    return entries;
}

template <typename Entries>
bool hasSameBits(const Entries& a, const Entries& b)
{
    if (a.size() != b.size())
        return false;
    for (std::size_t k = 0; k < a.size(); ++k)
        if (a[k].first != b[k].first || std::memcmp(&a[k].second, &b[k].second, sizeof(double)) != 0)
            return false;
    return true;
}

} // namespace

CHECK_CASE("chained sums: a sum of scaled sparse vectors has the bits of the terms added one after the other")
{
    std::mt19937 random(SEED);
    std::vector<SparseVector> vectors;
    std::vector<double> scales;
    for (std::size_t k = 0; k < TERM_COUNT; ++k)
    {
        vectors.push_back(randomEntries<SparseVector>(random));
        scales.push_back(2.0 * uniform(random) - 1.0);
    }
    std::vector<ScaledSparse> terms;
    SparseVector reference;
    for (std::size_t k = 0; k < TERM_COUNT; ++k)
    {
        terms.push_back({scales[k], &vectors[k]});
        reference = oos::design::addScaledSparse(reference, scales[k], vectors[k]);
    }
    const SparseVector sum = oos::design::sumScaledSparse(terms);
    runner.expect(!sum.empty(), "the sum of the check has entries");
    runner.expect(hasSameBits(sum, reference), "the same indices and the same bits");
    runner.expect(oos::design::sumScaledSparse({}).empty(), "no term gives an empty vector");
}

CHECK_CASE("chained sums: a sum of scaled rows that starts from a row has the bits of the additions on that row")
{
    std::mt19937 random(SEED + 1);
    // The explicit part of an equation item: its own row, then each argument's scaled by its partial derivative.
    const VariableRow own = randomEntries<VariableRow>(random);
    std::vector<VariableRow> rows;
    std::vector<double> scales;
    for (std::size_t k = 0; k < TERM_COUNT; ++k)
    {
        rows.push_back(randomEntries<VariableRow>(random));
        scales.push_back(2.0 * uniform(random) - 1.0);
    }
    std::vector<ScaledRow> terms{{1.0, &own}};
    VariableRow reference = own;
    for (std::size_t k = 0; k < TERM_COUNT; ++k)
    {
        terms.push_back({scales[k], &rows[k]});
        reference = oos::design::addScaledRow(reference, scales[k], rows[k]);
    }
    runner.expect(hasSameBits(oos::design::sumScaledRows(terms), reference), "the same columns and the same bits");
}
