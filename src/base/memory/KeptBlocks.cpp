#include "oos/base/memory/KeptBlocks.hpp"

#include <algorithm>
#include <atomic>
#include <list>
#include <map>
#include <mutex>
#include <new>

namespace oos::base
{

namespace
{

// The kept blocks: by age (the oldest first, the first to give its place) and by size (a request finds its size).
// Blocks of one size are listed by size in the order they were kept, and a request takes the first of them: the
// oldest block kept is always the first of its size.
struct KeptBlocks
{
    struct Block
    {
        void* data = nullptr;
        std::size_t bytes = 0;
    };

    std::mutex mutex;
    std::list<Block> byAge;
    std::multimap<std::size_t, std::list<Block>::iterator> bySize;
    std::uint64_t limit = DEFAULT_KEPT_BLOCKS_LIMIT;
    bool goesBeyondPeak = false; // allowKeptBlocksBeyondPeak
    int suspensions = 0;
    // The bytes kept and whether any block may be kept, read without the lock by the requests that have nothing to
    // do with the kept blocks (small ones, a limit of zero) and by the memory budgets.
    std::atomic<std::uint64_t> bytes{0};
    std::atomic<bool> isKeeping{DEFAULT_KEPT_BLOCKS_LIMIT > 0};
    // The bytes of the blocks in use (taken and not given back, of any size), and the most they were since the kept
    // blocks were last released: the blocks kept and in use together stay within that peak (roomLocked).
    std::atomic<std::uint64_t> inUse{0};
    std::atomic<std::uint64_t> inUsePeak{0};
};

// Never destroyed: a buffer of the program may be released after the objects of this file would have been.
KeptBlocks& kept()
{
    static KeptBlocks* const instance = new KeptBlocks();
    return *instance;
}

void* newBlock(std::size_t bytes)
{
    return ::operator new(bytes, std::align_val_t{KEPT_BLOCK_ALIGNMENT});
}

void freeBlock(void* block) noexcept
{
    ::operator delete(block, std::align_val_t{KEPT_BLOCK_ALIGNMENT});
}

// Removes the oldest blocks until `bytesLeft` at most are kept (under the lock), and gives them in `released`.
void dropOldest(KeptBlocks& blocks, std::uint64_t bytesLeft, std::list<KeptBlocks::Block>& released)
{
    std::uint64_t now = blocks.bytes.load(std::memory_order_relaxed);
    while (!blocks.byAge.empty() && now > bytesLeft)
    {
        const auto oldest = blocks.byAge.begin();
        now -= oldest->bytes;
        blocks.bySize.erase(blocks.bySize.find(oldest->bytes));
        released.splice(released.end(), blocks.byAge, oldest);
    }
    blocks.bytes.store(now, std::memory_order_relaxed);
}

void freeAll(std::list<KeptBlocks::Block>& released) noexcept
{
    for (const KeptBlocks::Block& block : released)
        freeBlock(block.data);
    released.clear();
}

void updateKeeping(KeptBlocks& blocks) noexcept
{
    blocks.isKeeping.store(blocks.limit > 0 && blocks.suspensions == 0, std::memory_order_relaxed);
}

// Counts `bytes` more in use, and raises the peak to what is in use.
void countTaken(KeptBlocks& blocks, std::size_t bytes) noexcept
{
    const std::uint64_t inUse = blocks.inUse.fetch_add(bytes, std::memory_order_relaxed) + bytes;
    std::uint64_t peak = blocks.inUsePeak.load(std::memory_order_relaxed);
    while (peak < inUse && !blocks.inUsePeak.compare_exchange_weak(peak, inUse, std::memory_order_relaxed))
    {
    }
}

// The bytes the kept blocks may take now (under the lock): what the blocks in use leave below their peak, within
// the limit; the limit when they may go beyond that peak.
std::uint64_t roomLocked(const KeptBlocks& blocks) noexcept
{
    if (blocks.goesBeyondPeak)
        return blocks.limit;
    const std::uint64_t inUse = blocks.inUse.load(std::memory_order_relaxed);
    const std::uint64_t peak = blocks.inUsePeak.load(std::memory_order_relaxed);
    return std::min(blocks.limit, peak > inUse ? peak - inUse : 0);
}

} // namespace

void* takeLargeBlock(std::size_t bytes)
{
    KeptBlocks& blocks = kept();
    if (bytes >= KEPT_BLOCK_MINIMUM_BYTES && blocks.bytes.load(std::memory_order_relaxed) > 0)
    {
        const std::scoped_lock lock(blocks.mutex);
        if (const auto found = blocks.bySize.find(bytes); found != blocks.bySize.end())
        {
            const auto block = found->second;
            void* data = block->data;
            blocks.bytes.fetch_sub(bytes, std::memory_order_relaxed);
            blocks.bySize.erase(found);
            blocks.byAge.erase(block);
            countTaken(blocks, bytes);
            return data;
        }
    }
    // A new block: the kept ones leave it the room it takes below the peak of the blocks in use, before it is
    // allocated, so that the two never add up above that peak.
    countTaken(blocks, bytes);
    if (blocks.bytes.load(std::memory_order_relaxed) > 0)
    {
        std::list<KeptBlocks::Block> released;
        {
            const std::scoped_lock lock(blocks.mutex);
            dropOldest(blocks, roomLocked(blocks), released);
        }
        freeAll(released);
    }
    try
    {
        return newBlock(bytes);
    }
    catch (const std::bad_alloc&)
    {
        if (keptBlocksBytes() == 0)
        {
            blocks.inUse.fetch_sub(bytes, std::memory_order_relaxed);
            throw;
        }
    }
    // the memory the kept blocks hold may be what is missing
    releaseKeptBlocks();
    try
    {
        return newBlock(bytes);
    }
    catch (const std::bad_alloc&)
    {
        blocks.inUse.fetch_sub(bytes, std::memory_order_relaxed);
        throw;
    }
}

void giveLargeBlock(void* block, std::size_t bytes) noexcept
{
    if (block == nullptr)
        return;
    KeptBlocks& blocks = kept();
    blocks.inUse.fetch_sub(bytes, std::memory_order_relaxed);
    if (bytes < KEPT_BLOCK_MINIMUM_BYTES || !blocks.isKeeping.load(std::memory_order_relaxed))
    {
        freeBlock(block);
        return;
    }
    std::list<KeptBlocks::Block> released;
    bool isKept = false;
    try
    {
        // the nodes of the two tables are made before the lock is taken
        std::list<KeptBlocks::Block> entry;
        entry.push_back({block, bytes});
        const std::scoped_lock lock(blocks.mutex);
        // (the block just given back left its bytes below the peak: it fits unless another thread took them since)
        const std::uint64_t room = roomLocked(blocks);
        if (blocks.suspensions == 0 && bytes <= room)
        {
            dropOldest(blocks, room - bytes, released);
            const auto place = entry.begin();
            blocks.bySize.emplace(bytes, place);
            blocks.byAge.splice(blocks.byAge.end(), entry, place);
            blocks.bytes.fetch_add(bytes, std::memory_order_relaxed);
            isKept = true;
        }
    }
    catch (const std::bad_alloc&)
    {
        // no room to list it: the block is freed (keeping it only saves time)
    }
    if (!isKept)
        freeBlock(block);
    freeAll(released);
}

void setKeptBlocksLimit(std::uint64_t bytes) noexcept
{
    KeptBlocks& blocks = kept();
    std::list<KeptBlocks::Block> released;
    {
        const std::scoped_lock lock(blocks.mutex);
        blocks.limit = bytes;
        updateKeeping(blocks);
        dropOldest(blocks, bytes, released);
    }
    freeAll(released);
}

std::uint64_t keptBlocksLimit() noexcept
{
    KeptBlocks& blocks = kept();
    const std::scoped_lock lock(blocks.mutex);
    return blocks.limit;
}

std::uint64_t keptBlocksBytes() noexcept
{
    return kept().bytes.load(std::memory_order_relaxed);
}

void releaseKeptBlocks() noexcept
{
    KeptBlocks& blocks = kept();
    std::list<KeptBlocks::Block> released;
    {
        const std::scoped_lock lock(blocks.mutex);
        dropOldest(blocks, 0, released);
        // the peak is counted again from what is in use now
        blocks.inUsePeak.store(blocks.inUse.load(std::memory_order_relaxed), std::memory_order_relaxed);
    }
    freeAll(released);
}

void allowKeptBlocksBeyondPeak(bool isAllowed) noexcept
{
    KeptBlocks& blocks = kept();
    std::list<KeptBlocks::Block> released;
    {
        const std::scoped_lock lock(blocks.mutex);
        blocks.goesBeyondPeak = isAllowed;
        dropOldest(blocks, roomLocked(blocks), released);
    }
    freeAll(released);
}

bool keptBlocksGoBeyondPeak() noexcept
{
    KeptBlocks& blocks = kept();
    const std::scoped_lock lock(blocks.mutex);
    return blocks.goesBeyondPeak;
}

void suspendKeptBlocks() noexcept
{
    KeptBlocks& blocks = kept();
    std::list<KeptBlocks::Block> released;
    {
        const std::scoped_lock lock(blocks.mutex);
        ++blocks.suspensions;
        updateKeeping(blocks);
        dropOldest(blocks, 0, released);
    }
    freeAll(released);
}

void resumeKeptBlocks() noexcept
{
    KeptBlocks& blocks = kept();
    const std::scoped_lock lock(blocks.mutex);
    if (blocks.suspensions > 0)
        --blocks.suspensions;
    updateKeeping(blocks);
}

} // namespace oos::base
