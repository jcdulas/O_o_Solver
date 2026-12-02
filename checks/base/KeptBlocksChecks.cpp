// The checks of the large blocks the solver keeps when its buffers release them (base::KeptBlocks): a block is
// handed again to a request of exactly its size, small blocks are never kept, the limit holds and the oldest blocks
// give their place, the blocks kept and in use stay within the peak of the blocks in use, a budget that yields
// releases them under pressure and suspends the keeping while it lives.
//
// The kept blocks are one table for the process: each case starts and ends with it empty and with its limit, and
// with the peak of the blocks in use counted from what is in use then (releaseKeptBlocks).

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
    void* other = base::takeLargeBlock(bytes + 64);
    runner.expect(reinterpret_cast<std::uintptr_t>(first) % base::KEPT_BLOCK_ALIGNMENT == 0, "an aligned block");
    base::giveLargeBlock(first, bytes);
    runner.expect(base::keptBlocksBytes() == bytes, "the block is kept");
    void* again = base::takeLargeBlock(bytes);
    runner.expect(again == first && base::keptBlocksBytes() == 0, "the same size takes the kept block");

    // a small block goes to the heap
    const std::size_t small = base::KEPT_BLOCK_MINIMUM_BYTES - 64;
    base::giveLargeBlock(base::takeLargeBlock(small), small);
    runner.expect(base::keptBlocksBytes() == 0, "a block below the minimum is not kept");

    base::giveLargeBlock(other, bytes + 64);
    base::giveLargeBlock(again, bytes);
    runner.expect(base::keptBlocksBytes() == 2 * bytes + 64, "both are kept");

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

CHECK_CASE("kept blocks: the blocks kept and in use stay within the peak of the blocks in use")
{
    const KeptBlocksCase scope(64 * MEGABYTE);
    const std::size_t bytes = 2 * MEGABYTE;
    // Three blocks in use, the peak of this case, then all kept.
    void* blocks[3] = {};
    for (std::size_t k = 0; k < 3; ++k)
        blocks[k] = base::takeLargeBlock(bytes + 64 * k);
    for (std::size_t k = 0; k < 3; ++k)
        base::giveLargeBlock(blocks[k], bytes + 64 * k);
    const std::uint64_t peak = 3 * bytes + 64 * 3;
    runner.expect(base::keptBlocksBytes() == peak, "the three blocks are kept");

    // A new block of another size, below the peak: the oldest kept block gives its room, the two others stay.
    const std::size_t other = bytes / 2;
    void* small = base::takeLargeBlock(other);
    runner.expect(base::keptBlocksBytes() + other <= peak, "kept and in use within the peak");
    runner.expect(base::keptBlocksBytes() == peak - bytes, "the oldest kept block gave its room");
    void* last = base::takeLargeBlock(bytes + 64 * 2);
    runner.expect(last == blocks[2], "the last block kept is still there");

    // A block larger than the peak raises it: the kept blocks give all their room first, and come back after it.
    void* large = base::takeLargeBlock(2 * peak);
    runner.expect(base::keptBlocksBytes() == 0, "nothing is kept beside blocks in use at their peak");
    base::giveLargeBlock(large, 2 * peak);
    base::giveLargeBlock(last, bytes + 64 * 2);
    base::giveLargeBlock(small, other);
    runner.expect(base::keptBlocksBytes() == 2 * peak + bytes + 64 * 2 + other, "everything released is kept");

    // After a release the peak is counted again from what is in use: one block kept, then the room of a second one
    // of another size is that block's.
    base::releaseKeptBlocks();
    base::giveLargeBlock(base::takeLargeBlock(bytes), bytes);
    runner.expect(base::keptBlocksBytes() == bytes, "one block kept after the release");
    base::giveLargeBlock(base::takeLargeBlock(bytes + 64), bytes + 64);
    runner.expect(base::keptBlocksBytes() == bytes + 64, "a block of another size took its room");

    // Allowed beyond the peak, the kept blocks add to the blocks in use, within the limit alone; forbidden again,
    // they give back the room the blocks in use take.
    base::allowKeptBlocksBeyondPeak(true);
    runner.expect(base::keptBlocksGoBeyondPeak(), "beyond the peak when allowed");
    void* held = base::takeLargeBlock(bytes);
    runner.expect(base::keptBlocksBytes() == bytes + 64, "a new block leaves the kept one where it is");
    base::allowKeptBlocksBeyondPeak(false);
    runner.expect(base::keptBlocksBytes() == 0 && !base::keptBlocksGoBeyondPeak(),
                  "within the peak again: the kept block gave its room");
    base::giveLargeBlock(held, bytes);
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
