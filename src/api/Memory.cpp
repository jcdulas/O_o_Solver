#include "oos/api/Memory.hpp"

#include "RunMemory.hpp"
#include "oos/base/memory/KeptBlocks.hpp"
#include "oos/base/platform/MemoryInfo.hpp"

namespace oos::api
{

KeptMemoryInfo keptMemory() noexcept
{
    return {base::keptBlocksBytes(), base::keptBlocksLimit(), base::keptBlocksGoBeyondPeak()};
}

void setKeptMemoryLimit(std::uint64_t bytes) noexcept
{
    base::setKeptBlocksLimit(bytes);
}

void releaseKeptMemory() noexcept
{
    base::releaseKeptBlocks();
}

void setKeptMemoryBeyondPeak(bool isAllowed) noexcept
{
    base::allowKeptBlocksBeyondPeak(isAllowed);
}

std::uint64_t availableRunBytes() noexcept
{
    const std::uint64_t available = base::MemoryInfo::query().availableBytes;
    return available > 0 ? available + base::keptBlocksBytes() : 0;
}

} // namespace oos::api
