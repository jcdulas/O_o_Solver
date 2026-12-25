// The checks of the graph of the nodes (linalg::NodeGraph) built from groups: the neighbours of a node are the nodes of
// its groups, sorted and distinct, for the short lists that are sorted and for the long ones, whose repeats are dropped
// by marks.

#include "CheckRunner.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/linalg/ordering/NodeGraph.hpp"
#include "oos/linalg/ordering/NodeGroupList.hpp"

#include <cstddef>
#include <cstdint>
#include <set>
#include <span>
#include <vector>

namespace
{

using oos::linalg::NodeGraph;
using oos::linalg::NodeGroupList;

constexpr std::uint64_t BUDGET_BYTES = std::uint64_t{1} << 26;
constexpr std::int32_t NODE_COUNT = 5000; // three pieces of the parallel build

struct Groups
{
    std::vector<std::int64_t> offsets{0};
    std::vector<std::int32_t> nodes;

    void add(std::span<const std::int32_t> group)
    {
        nodes.insert(nodes.end(), group.begin(), group.end());
        offsets.push_back(static_cast<std::int64_t>(nodes.size()));
    }
};

} // namespace

CHECK_CASE("node graph: long lists with many repeats give the neighbours of the groups")
{
    // A chain of pairs, and on the first 60 nodes every pair, each extended with the same 40 nodes far away (as the
    // relations of a glued surface extend the pairs of an interface): these nodes meet each other thousands of times.
    Groups chain;
    for (std::int32_t i = 0; i + 1 < NODE_COUNT; ++i)
    {
        const std::vector<std::int32_t> pair{i, i + 1};
        chain.add(pair);
    }
    Groups extended;
    for (std::int32_t a = 0; a < 60; ++a)
        for (std::int32_t b = a + 1; b < 60; ++b)
        {
            std::vector<std::int32_t> group{b, a, a}; // out of order, a node twice
            for (std::int32_t k = 0; k < 40; ++k)
                group.push_back(NODE_COUNT - 1 - 7 * k);
            extended.add(group);
        }
    const std::vector<NodeGroupList> lists{{chain.offsets, chain.nodes}, {extended.offsets, extended.nodes}};
    std::vector<std::set<std::int32_t>> expected(static_cast<std::size_t>(NODE_COUNT));
    for (const NodeGroupList& list : lists)
        for (std::size_t g = 0; g < list.groupCount(); ++g)
            for (const std::int32_t i : list.group(g))
                for (const std::int32_t j : list.group(g))
                    if (i != j)
                        expected[static_cast<std::size_t>(i)].insert(j);

    oos::base::ThreadPool pool(4);
    for (oos::base::ThreadPool* const threads : {static_cast<oos::base::ThreadPool*>(nullptr), &pool})
    {
        oos::base::MemoryBudget budget(BUDGET_BYTES);
        const NodeGraph graph(NODE_COUNT, lists, budget, threads);
        std::size_t wrongCount = 0;
        for (std::int32_t i = 0; i < NODE_COUNT; ++i)
        {
            const std::span<const std::int32_t> found = graph.neighbours(i);
            const std::set<std::int32_t>& wanted = expected[static_cast<std::size_t>(i)];
            wrongCount += std::vector<std::int32_t>(found.begin(), found.end()) ==
                                  std::vector<std::int32_t>(wanted.begin(), wanted.end())
                              ? 0
                              : 1;
        }
        runner.expect(wrongCount == 0, threads == nullptr ? "on one thread" : "on four threads");
    }
}
