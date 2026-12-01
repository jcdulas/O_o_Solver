// The checks of the large blocks the solver keeps when its buffers release them (base::KeptBlocks): a block is
// handed again to a request of exactly its size, small blocks are never kept, the limit holds and the oldest blocks
// give their place, a budget that yields releases them under pressure and suspends the keeping while it lives.
//
// The kept blocks are one table for the process: each case starts and ends with it empty and with its limit.

#include "CheckRunner.hpp"
#include "oos/base/memory/AlignedBuffer.hpp"
#include "oos/base/memory/KeptBlocks.hpp"
#include "oos/base/memory/MemoryBudget.hpp"

#include <cstddef>
#include <cstdint>
#include <string>

namespace base = oos::base;

namespace
{

constexpr std::size_t MEGABYTE = std::size_t{1} << 20;

// Empties the kept blocks and sets their limit for a case; puts the limit of the process back at the end.
class KeptBlocksCase
{
public:
    explicit KeptBlocksCase(std::uint64_t limit) : m_before(base::keptBlocksLimit())
    {
        base::releaseKeptBlocks();
        base::setKeptBlocksLimit(limit);
    }
    KeptBlocksCase(const KeptBlocksCase&) = delete;
    KeptBlocksCase& operator=(const KeptBlocksCase&) = delete;
    ~KeptBlocksCase()
    {
        base::releaseKeptBlocks();
        base::setKeptBlocksLimit(m_before);
    }

private:
    std::uint64_t m_before;
};

} // namespace

CHECK_CASE("kept blocks: a block released is handed to the next request of its size")
{
    const KeptBlocksCase scope(64 * MEGABYTE);
    const std::size_t bytes = 3 * MEGABYTE;
    void* first = base::takeLargeBlock(bytes);
    runner.expect(reinterpret_cast<std::uintptr_t>(first) % base::KEPT_BLOCK_ALIGNMENT == 0, "an aligned block");
    base::giveLargeBlock(first, bytes);
    runner.expect(base::keptBlocksBytes() == bytes, "the block is kept");
    void* other = base::takeLargeBlock(bytes + 64);
    runner.expect(other != first && base::keptBlocksBytes() == bytes, "another size takes a new block");
    void* again = base::takeLargeBlock(bytes);
    runner.expect(again == first && base::keptBlocksBytes() == 0, "the same size takes the kept block");
    base::giveLargeBlock(other, bytes + 64);
    base::giveLargeBlock(again, bytes);
    runner.expect(base::keptBlocksBytes() == 2 * bytes + 64, "both are kept");

    // a small block goes to the heap
    const std::size_t small = base::KEPT_BLOCK_MINIMUM_BYTES - 64;
    base::giveLargeBlock(base::takeLargeBlock(small), small);
    runner.expect(base::keptBlocksBytes() == 2 * bytes + 64, "a block below the minimum is not kept");

    base::releaseKeptBlocks();
    runner.expect(base::keptBlocksBytes() == 0, "everything is released on request");
}

CHECK_CASE("kept blocks: the limit holds and the oldest blocks give their place")
{
    const std::size_t bytes = 2 * MEGABYTE;
    const KeptBlocksCase scope(3 * bytes);
    void* blocks[5] = {};
    for (std::size_t k = 0; k < 5; ++k)
        blocks[k] = base::takeLargeBlock(bytes + 64 * k); // five sizes, to tell them apart
    for (std::size_t k = 0; k < 5; ++k)
        base::giveLargeBlock(blocks[k], bytes + 64 * k);
    runner.expect(base::keptBlocksBytes() <= 3 * bytes, "within the limit: " + std::to_string(base::keptBlocksBytes()));
    // the last ones released stayed: their sizes are served from the kept blocks, the first ones are not
    void* last = base::takeLargeBlock(bytes + 64 * 4);
    runner.expect(last == blocks[4], "the last block released is kept");
    base::giveLargeBlock(last, bytes + 64 * 4);
    const std::uint64_t before = base::keptBlocksBytes();
    void* oldest = base::takeLargeBlock(bytes);
    runner.expect(base::keptBlocksBytes() == before, "the first block released gave its place");
    base::giveLargeBlock(oldest, bytes);

    // a block larger than the limit is never kept, and a lower limit releases at once
    base::releaseKeptBlocks();
    base::giveLargeBlock(base::takeLargeBlock(4 * bytes), 4 * bytes);
    runner.expect(base::keptBlocksBytes() == 0, "a block above the limit is not kept");
    base::giveLargeBlock(base::takeLargeBlock(bytes), bytes);
    runner.expect(base::keptBlocksBytes() == bytes, "one block kept");
    base::setKeptBlocksLimit(bytes - 1);
    runner.expect(base::keptBlocksBytes() == 0, "a lower limit releases the blocks beyond it");
    base::setKeptBlocksLimit(0);
    base::giveLargeBlock(base::takeLargeBlock(bytes), bytes);
    runner.expect(base::keptBlocksBytes() == 0, "a limit of zero keeps nothing");
}

CHECK_CASE("kept blocks: a budget that yields releases them under pressure, until it ends")
{
    const KeptBlocksCase scope(64 * MEGABYTE);
    const std::size_t bytes = 4 * MEGABYTE;
    const auto keepOne = [&]
    {
        base::AlignedBuffer<double> buffer(bytes / sizeof(double), base::FOR_OVERWRITE);
        buffer[0] = 1.0;
    };
    keepOne();
    runner.expect(base::keptBlocksBytes() == bytes, "a buffer released is kept");
    {
        // a budget that does not yield leaves them
        base::MemoryBudget plain(10 * MEGABYTE);
        const base::MemoryReservation taken = plain.reserve(8 * MEGABYTE, "check");
        runner.expect(base::keptBlocksBytes() == bytes, "a budget that does not yield leaves the kept blocks");
    }
    {
        base::MemoryBudget budget(10 * MEGABYTE);
        budget.yieldKeptBlocks();
        const base::MemoryReservation little = budget.reserve(2 * MEGABYTE, "check");
        runner.expect(base::keptBlocksBytes() == bytes, "room for both: the kept blocks stay");
        const base::MemoryReservation more = budget.reserve(5 * MEGABYTE, "check");
        runner.expect(base::keptBlocksBytes() == 0, "no room for both: the kept blocks are released");
        keepOne();
        runner.expect(base::keptBlocksBytes() == 0, "nothing is kept while the budget lives");
    }
    keepOne();
    runner.expect(base::keptBlocksBytes() == bytes, "the keeping starts again when the budget ends");
}

CHECK_CASE("kept blocks: a buffer taken from them holds what is written, zeros when asked")
{
    const KeptBlocksCase scope(64 * MEGABYTE);
    const std::size_t count = MEGABYTE / sizeof(double);
    {
        base::AlignedBuffer<double> first(count, base::FOR_OVERWRITE);
        for (std::size_t i = 0; i < count; ++i)
            first[i] = static_cast<double>(i) + 0.5;
    }
    runner.expect(base::keptBlocksBytes() == count * sizeof(double), "the buffer is kept");
    // the same size, zero-initialised: the kept block is cleared
    base::AlignedBuffer<double> zeros(count);
    runner.expect(base::keptBlocksBytes() == 0, "the kept block serves the request");
    std::size_t notZero = 0;
    for (std::size_t i = 0; i < count; ++i)
        notZero += zeros[i] == 0.0 ? 0 : 1;
    runner.expect(notZero == 0, "a zero-initialised buffer is zero whatever its block held");
}
