#include "oos/base/memory/RecycledBlocks.hpp"

#include <bit>

namespace oos::base
{

namespace
{

// The lists of the calling thread, or null: a pointer, so that a thread that keeps no block pays nothing when it
// ends.
thread_local RecycledBlocks* listsOfThisThread = nullptr;

// A block kept: the next one of its list is written in its first bytes.
struct KeptBlock
{
    KeptBlock* next;
};

[[nodiscard]] bool isRecycledSize(std::size_t bytes) noexcept
{
    return bytes >= RECYCLED_SMALLEST && bytes <= RECYCLED_LARGEST;
}

// The size class of a recycled size: 0 for RECYCLED_SMALLEST, then four per doubling. For bytes in (b, 2b], b the
// smallest size times a power of two, the classes are those of b + b/4, b + b/2, b + 3b/4 and 2b.
[[nodiscard]] std::size_t classOf(std::size_t bytes) noexcept
{
    const auto doublings = static_cast<std::size_t>(std::bit_width((bytes - 1) / RECYCLED_SMALLEST));
    if (doublings == 0)
        return 0;
    const std::size_t base = RECYCLED_SMALLEST << (doublings - 1);
    const std::size_t quarter = base / 4;
    return 4 * (doublings - 1) + (bytes - base + quarter - 1) / quarter;
}

[[nodiscard]] std::size_t capacityOfClass(std::size_t sizeClass) noexcept
{
    if (sizeClass == 0)
        return RECYCLED_SMALLEST;
    const std::size_t base = RECYCLED_SMALLEST << ((sizeClass - 1) / 4);
    return base + ((sizeClass - 1) % 4 + 1) * (base / 4);
}

} // namespace

void RecycledBlocks::releaseAll() noexcept
{
    for (void*& head : m_heads)
        while (head != nullptr)
        {
            void* next = static_cast<KeptBlock*>(head)->next;
            ::operator delete(head);
            head = next;
        }
    m_keptBytes = 0;
}

RecycledBlocksScope::RecycledBlocksScope(RecycledBlocks& blocks) noexcept : m_previous(listsOfThisThread)
{
    listsOfThisThread = &blocks;
}

RecycledBlocksScope::~RecycledBlocksScope()
{
    listsOfThisThread = m_previous;
}

bool keepsRecycledBlocks() noexcept
{
    return listsOfThisThread != nullptr;
}

std::size_t blockCapacity(std::size_t bytes) noexcept
{
    return isRecycledSize(bytes) ? capacityOfClass(classOf(bytes)) : bytes;
}

void* takeBlock(std::size_t bytes)
{
    if (!isRecycledSize(bytes))
        return ::operator new(bytes);
    const std::size_t sizeClass = classOf(bytes);
    const std::size_t capacity = capacityOfClass(sizeClass);
    RecycledBlocks* lists = listsOfThisThread;
    if (lists != nullptr && lists->m_heads[sizeClass] != nullptr)
    {
        void* block = lists->m_heads[sizeClass];
        lists->m_heads[sizeClass] = static_cast<KeptBlock*>(block)->next;
        lists->m_keptBytes -= capacity;
        return block;
    }
    return ::operator new(capacity);
}

void giveBlock(void* block, std::size_t bytes) noexcept
{
    if (block == nullptr)
        return;
    RecycledBlocks* lists = listsOfThisThread;
    if (lists == nullptr || !isRecycledSize(bytes))
    {
        ::operator delete(block);
        return;
    }
    const std::size_t sizeClass = classOf(bytes);
    const std::size_t capacity = capacityOfClass(sizeClass);
    if (lists->m_keptBytes + capacity > RECYCLED_KEPT_BYTES)
    {
        ::operator delete(block);
        return;
    }
    static_cast<KeptBlock*>(block)->next = static_cast<KeptBlock*>(lists->m_heads[sizeClass]);
    lists->m_heads[sizeClass] = block;
    lists->m_keptBytes += capacity;
}

} // namespace oos::base
