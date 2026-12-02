#pragma once

#include <cstddef>
#include <cstdint>

namespace oos::base
{

// The large aligned blocks of the solver (base::AlignedBuffer: the factors, the fronts, the matrices, the result
// arrays), kept when they are released and handed out again to the next request of exactly their size, in the place
// of going back to the system each time.
//
// PERFORMANCE: a large block freed goes back to the system, and a new one comes back as fresh pages that the first
// write faults in one by one. On the reference PC (Windows) 920 MB cost 320 ms to allocate and write and 71 ms to
// release, and the threads do it badly together: blocks of 1 MB allocated, written and released run 2.6 times faster
// on six threads than on one, where a loop that only computes runs 5.1 times faster. A block kept is mapped already.
// Measured on a static analysis of 4 608 shells of the mixed hybrid formulation run again and again in one process
// (a design loop, a session): the threads of the factorisation of its subtrees worked 2.4 times slower on six
// threads than on one with fresh blocks, 1.3 times with kept ones; the run 5 to 6 % faster on six and twelve
// threads. A first run gains little: its blocks are new whatever is done.
//
// What is kept: the blocks of KEPT_BLOCK_MINIMUM_BYTES and more, the last released first to stay, within the limit
// (setKeptBlocksLimit; DEFAULT_KEPT_BLOCKS_LIMIT at start, 0 in WebAssembly, whose memory never goes back to the
// system anyway). A block larger than the limit is never kept. A request takes a kept block of exactly its size, so
// that no block is larger than asked and the memory budgets count what is allocated.
//
// The kept blocks do not raise the peak memory of the process: the blocks kept and the blocks in use together stay
// within the most the blocks in use took since the kept blocks were last released (releaseKeptBlocks) or the process
// started. A new block that would pass that peak with them has the oldest kept blocks freed first. While the memory
// of a first analysis grows, a kept block therefore stays only until a block of another size needs its room; once
// the analysis is past its peak, and in the analyses after it, the blocks released are kept and taken again.
// Measured on the full path of 969 624 DOFs of ShellQuad4: the peak of the process is 0.6 GiB higher with blocks
// kept whatever the blocks in use (6.35 GiB against 5.74 GiB), and is that of a run that keeps nothing with this
// rule (5.73 GiB), the run 2 % faster than with nothing kept either way.
//
// An application that runs analyses again and again and has the memory may let the kept blocks add to the blocks in
// use, up to the limit (allowKeptBlocksBeyondPeak): the blocks of the factorisation are then found mapped too.
// Measured on 4 608 shells of the mixed hybrid formulation run again on twelve threads: 1 to 3 % faster than with
// nothing kept within the peak (the recovery 25 %), 6 % beyond it (the factorisation 13 % too).
//
// The kept blocks never take the memory an analysis needs: a budget that asked for it (MemoryBudget::
// yieldKeptBlocks) releases them all and suspends the keeping, for as long as it lives, as soon as its reservations
// and the kept blocks together would pass its limit.
//
// Thread-safety: every function is thread-safe (one lock, held for a look-up or an insertion; thousands of calls in a
// run, never on a hot path). The blocks are uninitialised, kept or new.

inline constexpr std::size_t KEPT_BLOCK_ALIGNMENT = 64;
inline constexpr std::size_t KEPT_BLOCK_MINIMUM_BYTES = std::size_t{64} << 10;
#if defined(OOS_WASM)
inline constexpr std::uint64_t DEFAULT_KEPT_BLOCKS_LIMIT = 0;
#else
inline constexpr std::uint64_t DEFAULT_KEPT_BLOCKS_LIMIT = std::uint64_t{1} << 30;
#endif

// A block of `bytes` bytes aligned on KEPT_BLOCK_ALIGNMENT: a kept one of that size, else a new one. When the system
// has not the memory, the kept blocks are released and the request made once more; then std::bad_alloc.
[[nodiscard]] void* takeLargeBlock(std::size_t bytes);
// Takes back a block of takeLargeBlock(bytes): kept when it is large enough and fits the limit (older blocks give it
// their place), else freed.
void giveLargeBlock(void* block, std::size_t bytes) noexcept;

// The bytes the kept blocks may take in all; 0 keeps none. Lowering it releases the blocks beyond it at once.
void setKeptBlocksLimit(std::uint64_t bytes) noexcept;
[[nodiscard]] std::uint64_t keptBlocksLimit() noexcept;
// The bytes of the blocks kept now.
[[nodiscard]] std::uint64_t keptBlocksBytes() noexcept;
// Gives every kept block back to the system, and counts the peak of the blocks in use again from what is in use now.
void releaseKeptBlocks() noexcept;
// Whether the kept blocks may add to the blocks in use beyond the peak of the blocks in use (false at start: they
// stay within it). Forbidding it again frees the oldest kept blocks beyond the room the blocks in use leave.
void allowKeptBlocksBeyondPeak(bool isAllowed) noexcept;
[[nodiscard]] bool keptBlocksGoBeyondPeak() noexcept;

// Releases every kept block and keeps none until resumeKeptBlocks() has been called as many times (a memory budget
// under pressure: MemoryBudget::yieldKeptBlocks).
void suspendKeptBlocks() noexcept;
void resumeKeptBlocks() noexcept;

} // namespace oos::base
