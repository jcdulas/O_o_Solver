#include "oos/design/sensitivity/ChainedAdjoint.hpp"

#include "oos/design/sensitivity/AdjointSensitivity.hpp"

#include <vector>

namespace oos::design
{

void ChainedAdjoint::chain(const ItemKey& key, LinearisedItems& linearised)
{
    ItemLinearisation& item = linearised.at(key);
    // The sparse rows add as the dense ones did, column by column in the order of the arguments: the item's own
    // explicit part first, then each argument's; the weights of the arguments that read the displacements. Summed in
    // one pass each (sumScaledRows, sumScaledSparse): an aggregate has thousands of arguments.
    std::vector<ScaledRow> rows{{1.0, &item.ownExplicit}}; // bounded by the arguments of the item
    std::vector<ScaledSparse> weights;                     // the same
    for (const auto& [argument, weight] : item.arguments)
    {
        const ItemLinearisation& source = linearised.at(argument);
        rows.push_back({weight, &source.explicitPart});
        if (source.readsDisplacements())
            weights.push_back({weight, &source.weights});
    }
    item.explicitPart = sumScaledRows(rows);
    item.weights = sumScaledSparse(weights);
}

std::int64_t ChainedAdjoint::solve(const SubcaseSolve& context, std::span<const ItemKey> equationItems,
                                   LinearisedItems& linearised)
{
    return AdjointSensitivity::solve(context, equationItems, linearised);
}

} // namespace oos::design
