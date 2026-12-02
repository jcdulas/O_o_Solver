#pragma once

#include <cstdint>

namespace oos::api
{

// The large working blocks the solver keeps between two analyses (the factors, the fronts, the matrices and the result
// arrays it released: base/memory/KeptBlocks.hpp), so that the next analysis of the process finds them mapped in the
// place of asking the system for fresh memory.
//
// They do not raise the peak memory of the process: the blocks kept and the blocks in use together stay within the
// most the blocks in use took so far (1 to 3 % of a static analysis of 4 608 shells of the mixed hybrid formulation
// run again on twelve threads, 2 % of a first analysis of 969 624 DOFs of ShellQuad4). An application that runs
// analyses again and again and has the memory lets them add to the blocks in use, up to the limit
// (setKeptMemoryBeyondPeak: 5 to 6 % on the first case, for up to the limit more memory).
//
// They never take the memory an analysis needs: they count as free in the memory an analysis gives itself, and are
// released as soon as it comes near that memory. An application that wants the memory back between two analyses
// calls releaseKeptMemory(); one that wants none kept sets the limit to 0. Nothing is kept in WebAssembly.
// Thread-safety: every function is thread-safe.
struct KeptMemoryInfo
{
    std::uint64_t bytes = 0;      // what the kept blocks take now
    std::uint64_t limitBytes = 0; // what they may take at most
    bool goesBeyondPeak = false;  // whether they may add to the blocks in use beyond the peak of those
};

[[nodiscard]] KeptMemoryInfo keptMemory() noexcept;
// The bytes the kept blocks may take (1 GB at start, 0 in WebAssembly); 0 keeps none. Lowering the limit releases the
// blocks beyond it at once.
void setKeptMemoryLimit(std::uint64_t bytes) noexcept;
// Gives every kept block back to the system (the peak of the blocks in use is then counted again from what is in
// use).
void releaseKeptMemory() noexcept;
// Whether the kept blocks may add to the blocks in use beyond their peak, up to the limit (false at start).
void setKeptMemoryBeyondPeak(bool isAllowed) noexcept;

} // namespace oos::api
