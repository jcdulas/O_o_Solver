#pragma once

#include <cstdint>

namespace oos::api
{

// The large working blocks the solver keeps between two analyses (the factors, the fronts, the matrices and the result
// arrays it released: base/memory/KeptBlocks.hpp), so that the next analysis of the process finds them mapped in the
// place of asking the system for fresh memory: 5 to 6 % of a static analysis of 4 608 shells of the mixed hybrid
// formulation run again on six or twelve threads; little on the first analysis of a process.
//
// They never take the memory an analysis needs: they count as free in the memory an analysis gives itself, and are
// released as soon as it comes near that memory. An application that wants the memory back between two analyses
// calls releaseKeptMemory(); one that wants none kept sets the limit to 0. Nothing is kept in WebAssembly.
// Thread-safety: every function is thread-safe.
struct KeptMemoryInfo
{
    std::uint64_t bytes = 0;      // what the kept blocks take now
    std::uint64_t limitBytes = 0; // what they may take at most
};

[[nodiscard]] KeptMemoryInfo keptMemory() noexcept;
// The bytes the kept blocks may take (1 GB at start, 0 in WebAssembly); 0 keeps none. Lowering the limit releases the
// blocks beyond it at once.
void setKeptMemoryLimit(std::uint64_t bytes) noexcept;
// Gives every kept block back to the system.
void releaseKeptMemory() noexcept;

} // namespace oos::api
