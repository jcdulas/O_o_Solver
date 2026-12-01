#pragma once

#include <cstdint>

namespace oos::api
{

// The memory a run may give itself when its caller names none: what the system has left, with what the kept blocks
// of the solver hold (base/memory/KeptBlocks.hpp), which give way to the run: its budget is made with
// MemoryBudget::yieldKeptBlocks. 0 when the system does not say what it has left.
[[nodiscard]] std::uint64_t availableRunBytes() noexcept;

} // namespace oos::api
