// The checks of the working blocks the threads of a pool keep and take again (base::RecycledBlocks): the capacity of
// a block is that of its size class whoever serves it, a thread takes again the block it has just given, a block
// crosses from a thread that keeps none to one that keeps them and back, and a thread keeps no more than its limit.

#include "CheckRunner.hpp"
#include "oos/base/memory/RecycledBlocks.hpp"
#include "oos/base/threading/ParallelFor.hpp"
#include "oos/base/threading/ThreadPool.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace base = oos::base;

CHECK_CASE("recycled blocks: the capacity of a block is that of its size class")
{
    runner.expect(base::blockCapacity(100) == 100, "a small size keeps its own size");
    runner.expect(base::blockCapacity(base::RECYCLED_LARGEST + 1) == base::RECYCLED_LARGEST + 1,
                  "a size above the largest keeps its own size");
    runner.expect(base::blockCapacity(base::RECYCLED_SMALLEST) == base::RECYCLED_SMALLEST, "the smallest class");
    runner.expect(base::blockCapacity(base::RECYCLED_LARGEST) == base::RECYCLED_LARGEST, "the largest class");
    // a capacity holds the size, is at most a quarter larger, never decreases, and is its own capacity
    bool holds = true;
    bool isClose = true;
    bool isMonotone = true;
    bool isStable = true;
    std::size_t before = 0;
    for (std::size_t bytes = base::RECYCLED_SMALLEST; bytes <= base::RECYCLED_LARGEST; bytes += 331)
    {
        const std::size_t capacity = base::blockCapacity(bytes);
        holds = holds && capacity >= bytes;
        isClose = isClose && 4 * capacity <= 5 * bytes + 4;
        isMonotone = isMonotone && capacity >= before;
        isStable = isStable && base::blockCapacity(capacity) == capacity;
        before = capacity;
    }
    runner.expect(holds, "a capacity holds the size asked");
    runner.expect(isClose, "a capacity is at most a quarter larger than the size asked");
    runner.expect(isMonotone, "the capacities do not decrease");
    runner.expect(isStable, "a capacity is its own capacity");
}

CHECK_CASE("recycled blocks: a thread takes again the blocks it gives, within its limit")
{
    const std::size_t bytes = 40000;
    runner.expect(!base::keepsRecycledBlocks(), "no list outside a scope");
    // without lists: every block goes back to the heap (nothing to observe but that it runs)
    base::giveBlock(base::takeBlock(bytes), bytes);
    {
        base::RecycledBlocks blocks;
        const base::RecycledBlocksScope scope(blocks);
        runner.expect(base::keepsRecycledBlocks(), "lists inside a scope");
        void* first = base::takeBlock(bytes);
        static_cast<double*>(first)[0] = 1.0;
        base::giveBlock(first, bytes);
        // a size of the same class takes the block again; a size of another class does not
        void* other = base::takeBlock(4 * bytes);
        void* again = base::takeBlock(bytes - 100);
        runner.expect(again == first, "the block given is taken again for a size of its class");
        runner.expect(other != first, "a size of another class takes another block");
        base::giveBlock(other, 4 * bytes);
        base::giveBlock(again, bytes - 100);
        // more than the limit: the blocks beyond it go to the heap, and those kept, as many as the limit holds, are
        // taken again
        const std::size_t large = base::RECYCLED_LARGEST;
        const std::size_t count = base::RECYCLED_KEPT_BYTES / large + 4;
        std::vector<void*> taken;
        for (std::size_t k = 0; k < count; ++k)
            taken.push_back(base::takeBlock(large));
        for (void* block : taken)
            base::giveBlock(block, large);
        std::size_t takenAgain = 0;
        std::vector<void*> second;
        for (std::size_t k = 0; k < count; ++k)
        {
            second.push_back(base::takeBlock(large));
            for (void* block : taken)
                takenAgain += block == second.back() ? 1 : 0;
        }
        // (no upper bound is checked: the heap may hand out again, by itself, a block that was given back to it)
        // (one less than the limit holds: the two smaller blocks given above are kept too)
        runner.expect(takenAgain + 1 >= base::RECYCLED_KEPT_BYTES / large,
                      "the blocks kept are taken again: " + std::to_string(takenAgain));
        for (void* block : second)
            base::giveBlock(block, large);
        // a block taken outside the scope may be given inside it, and the other way round
        blocks.releaseAll();
    }
    runner.expect(!base::keepsRecycledBlocks(), "no list after the scope");
    void* outside = base::takeBlock(bytes);
    void* inside = nullptr;
    {
        base::RecycledBlocks blocks;
        const base::RecycledBlocksScope scope(blocks);
        base::giveBlock(outside, bytes);
        inside = base::takeBlock(bytes);
        runner.expect(inside == outside, "a block of the heap is kept and taken again");
    }
    base::giveBlock(inside, bytes);
}

CHECK_CASE("recycled blocks: the tasks of a pool fill their vectors as on one thread")
{
    // Vectors of the recycled allocator, allocated, filled, grown and released in the tasks of a pool, some of them
    // handed to the caller: their values are those written, whatever the thread that held the block before.
    const std::size_t tasks = 400;
    std::vector<std::vector<double, base::RecycledAllocator<double>>> kept(tasks);
    base::ThreadPool pool(4);
    for (int run = 0; run < 3; ++run)
    {
        base::parallelFor(&pool, tasks, 3,
                          [&](std::size_t begin, std::size_t end)
                          {
                              for (std::size_t t = begin; t < end; ++t)
                              {
                                  std::vector<double, base::RecycledAllocator<double>> work(2000 + 37 * t, 1.0);
                                  for (std::size_t i = 0; i < work.size(); ++i)
                                      work[i] = static_cast<double>(t + i);
                                  work.resize(work.size() + 5000, -1.0);
                                  kept[t] = t % 3 == 0 ? work : std::vector<double, base::RecycledAllocator<double>>{};
                              }
                          });
        std::size_t wrong = 0;
        for (std::size_t t = 0; t < tasks; t += 3)
        {
            const std::size_t written = 2000 + 37 * t;
            wrong += kept[t].size() == written + 5000 ? 0 : 1;
            for (std::size_t i = 0; i < kept[t].size() && wrong == 0; ++i)
                wrong += kept[t][i] == (i < written ? static_cast<double>(t + i) : -1.0) ? 0 : 1;
        }
        runner.expect(wrong == 0, "run " + std::to_string(run) + ": the values written");
    }
}
