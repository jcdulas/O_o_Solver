// Exercise real workers, nested batches and exception propagation in the compiled runtime, and the memory query on
// the allocator the runtime links.
#include "oos/api/Threading.hpp"
#include "oos/base/platform/MemoryInfo.hpp"

#include <emscripten/bind.h>

#include <atomic>
#include <barrier>
#include <cstdint>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

int checkThreads(int count)
{
    auto pool = oos::api::acquireThreadPool(static_cast<std::size_t>(count));
    if (!pool)
        return 1;
    std::vector<std::thread::id> ids(static_cast<std::size_t>(count));
    std::barrier ready(count);
    pool->runBatch(static_cast<std::size_t>(count),
                   [&](std::size_t i)
                   {
                       ids[i] = std::this_thread::get_id();
                       ready.arrive_and_wait();
                   });
    const std::set<std::thread::id> unique(ids.begin(), ids.end());
    if (unique.size() != static_cast<std::size_t>(count))
        throw std::runtime_error("tasks did not run on distinct threads");
    std::atomic<int> completed{0};
    pool->runBatch(static_cast<std::size_t>(count * 2),
                   [&](std::size_t) { pool->runBatch(17, [&](std::size_t) { completed.fetch_add(1); }); });
    if (completed != count * 2 * 17)
        throw std::runtime_error("nested batches lost work");
    bool caught = false;
    try
    {
        pool->runBatch(19,
                       [](std::size_t i)
                       {
                           if (i == 2)
                               throw std::runtime_error("expected task failure");
                       });
    }
    catch (const std::runtime_error& error)
    {
        caught = std::string(error.what()) == "expected task failure";
    }
    if (!caught)
        throw std::runtime_error("a task exception did not reach its caller");
    pool->runBatch(3, [](std::size_t) {}); // the pool remains usable after an exception
    return static_cast<int>(unique.size());
}

// The memory query follows the bytes in use: `megabytes` taken in small blocks by each of `count` threads are counted
// while they are held, and given back once they are released. (The counts of reserved memory of an allocator only
// grow: a query made from them would leave the memory of a finished analysis taken.) Returns the megabytes the query
// saw taken.
int checkMemoryQuery(int count, int megabytes)
{
    constexpr std::size_t BYTES_PER_MEGABYTE = 1024 * 1024;
    constexpr std::size_t BLOCK_BYTES = 4096;
    // What may stay taken after the release: the arrays of the check itself and what the allocator keeps for its
    // own tables, as a share of what was taken.
    constexpr std::uint64_t LEFT_OVER_DIVISOR = 10;
    const std::size_t threads = static_cast<std::size_t>(count);
    const std::size_t blocksPerThread = static_cast<std::size_t>(megabytes) * BYTES_PER_MEGABYTE / BLOCK_BYTES;
    const std::uint64_t taken = static_cast<std::uint64_t>(threads) * blocksPerThread * BLOCK_BYTES;
    auto pool = oos::api::acquireThreadPool(threads);
    if (!pool)
        return 0;
    const auto availableBytes = [] { return oos::base::MemoryInfo::query().availableBytes; };
    const std::uint64_t before = availableBytes();
    std::vector<std::vector<std::unique_ptr<char[]>>> held(threads);
    pool->runBatch(threads,
                   [&](std::size_t i)
                   {
                       held[i].reserve(blocksPerThread);
                       for (std::size_t block = 0; block < blocksPerThread; ++block)
                           held[i].push_back(std::make_unique<char[]>(BLOCK_BYTES));
                   });
    const std::uint64_t during = availableBytes();
    held.clear(); // releases every block, on the calling thread
    const std::uint64_t after = availableBytes();
    if (before < during || before - during < taken)
        throw std::runtime_error("the memory query saw " + std::to_string(before - during) + " bytes taken of " +
                                 std::to_string(taken));
    if (after < during || before > after + taken / LEFT_OVER_DIVISOR)
        throw std::runtime_error("the memory query left " + std::to_string(before - after) + " bytes taken of " +
                                 std::to_string(taken) + " released");
    return static_cast<int>((before - during) / BYTES_PER_MEGABYTE);
}

EMSCRIPTEN_BINDINGS(oos_thread_pool_checks)
{
    emscripten::function("checkThreads", &checkThreads);
    emscripten::function("checkMemoryQuery", &checkMemoryQuery);
}
