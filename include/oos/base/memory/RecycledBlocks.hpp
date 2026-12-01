#pragma once

#include <array>
#include <cstddef>
#include <new>

namespace oos::base
{

// Working arrays that the tasks of a thread pool allocate and release at a high rate (the matrices of one element,
// a few tens of kilobytes each, tens of them per element): each thread of the pool keeps the blocks it releases and
// takes them again, by size.
//
// PERFORMANCE: the heap of the system serves the small blocks of each thread without the others (up to 16 KB on
// Windows), and takes one lock for the larger ones. Measured on a static analysis of 4 608 shells of the mixed hybrid
// formulation, whose elements each allocate 33 blocks of 16 KB to 64 KB: 1.93 s on six threads and 2.04 s on twelve
// with the heap alone (the load of a weight took longer on twelve threads than on six), 1.76 s and 1.52 s with the
// matrices of the elements in blocks kept by each thread.
//
// A block has the capacity of its size class whoever serves it (blockCapacity, a function of the size asked alone),
// so that a block taken on a thread that keeps none may be given back on a thread that keeps them, and the other way
// round. Sizes below RECYCLED_SMALLEST and above RECYCLED_LARGEST always go to the heap, with their own size.
//
// Thread-safety: the lists are those of one thread (RecycledBlocksScope); takeBlock and giveBlock are called from
// any thread, each on its own lists.

inline constexpr std::size_t RECYCLED_SMALLEST = std::size_t{8} << 10;
inline constexpr std::size_t RECYCLED_LARGEST = std::size_t{1} << 20;
// Four size classes per doubling, from 8 KB to 1 MB: b, 5b/4, 3b/2, 7b/4 (a block is at most a quarter larger than
// asked).
inline constexpr std::size_t RECYCLED_CLASSES = 29;
// The bytes one thread keeps at most: the working arrays of a few elements.
inline constexpr std::size_t RECYCLED_KEPT_BYTES = std::size_t{8} << 20;

// The blocks one thread keeps, by size class. Releases them to the heap when destroyed.
class RecycledBlocks
{
public:
    RecycledBlocks() = default;
    RecycledBlocks(const RecycledBlocks&) = delete;
    RecycledBlocks& operator=(const RecycledBlocks&) = delete;
    ~RecycledBlocks() { releaseAll(); }

    // Gives every block kept back to the heap (a thread that has nothing to do keeps nothing).
    void releaseAll() noexcept;

private:
    friend void* takeBlock(std::size_t bytes);
    friend void giveBlock(void* block, std::size_t bytes) noexcept;

    std::array<void*, RECYCLED_CLASSES> m_heads{};
    std::size_t m_keptBytes = 0;
};

// Makes `blocks` the lists of the calling thread until the scope ends; the lists the thread had before (none, as a
// rule) come back then. The lists must outlive the scope and be used by this thread alone meanwhile.
class RecycledBlocksScope
{
public:
    explicit RecycledBlocksScope(RecycledBlocks& blocks) noexcept;
    RecycledBlocksScope(const RecycledBlocksScope&) = delete;
    RecycledBlocksScope& operator=(const RecycledBlocksScope&) = delete;
    ~RecycledBlocksScope();

private:
    RecycledBlocks* m_previous;
};

// Whether the calling thread keeps blocks (it is inside a RecycledBlocksScope).
[[nodiscard]] bool keepsRecycledBlocks() noexcept;

// The capacity of the block that serves `bytes`: that of its size class between RECYCLED_SMALLEST and
// RECYCLED_LARGEST, `bytes` itself outside.
[[nodiscard]] std::size_t blockCapacity(std::size_t bytes) noexcept;

// A block of blockCapacity(bytes) bytes at least, aligned as operator new aligns: one the thread kept, else from the
// heap. Throws std::bad_alloc as operator new does.
[[nodiscard]] void* takeBlock(std::size_t bytes);
// Gives back a block of takeBlock(bytes), with the same `bytes`: kept by the thread while it keeps less than
// RECYCLED_KEPT_BYTES, else given to the heap.
void giveBlock(void* block, std::size_t bytes) noexcept;

// The allocator of a standard container whose storage is taken from the recycled blocks.
template <typename T> class RecycledAllocator
{
public:
    using value_type = T;

    RecycledAllocator() noexcept = default;
    template <typename U> RecycledAllocator(const RecycledAllocator<U>&) noexcept {}

    [[nodiscard]] T* allocate(std::size_t count)
    {
        if (count > static_cast<std::size_t>(-1) / sizeof(T))
            throw std::bad_array_new_length();
        return static_cast<T*>(takeBlock(count * sizeof(T)));
    }
    void deallocate(T* block, std::size_t count) noexcept { giveBlock(block, count * sizeof(T)); }

    template <typename U> [[nodiscard]] bool operator==(const RecycledAllocator<U>&) const noexcept { return true; }
};

} // namespace oos::base
