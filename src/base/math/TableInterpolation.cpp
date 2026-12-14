#include "oos/base/math/TableInterpolation.hpp"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace oos::base
{

std::optional<double> interpolatedTable(std::span<const double> xs, std::span<const double> ys, double x, bool logX,
                                        bool logY, std::string& problem)
{
    const std::size_t count = std::min(xs.size(), ys.size());
    if (count == 0)
    {
        problem = "the table has no point";
        return std::nullopt;
    }
    const auto onAxis = [&problem](double value, bool isLog) -> std::optional<double>
    {
        if (!isLog)
            return value;
        if (value <= 0.0)
        {
            problem = "a logarithmic axis of the table meets a value that is not above zero";
            return std::nullopt;
        }
        return std::log(value);
    };
    // the points in increasing x, on their axes
    std::vector<std::pair<double, double>> points;
    points.reserve(count);
    for (std::size_t k = 0; k < count; ++k)
    {
        const std::optional<double> px = onAxis(xs[k], logX);
        const std::optional<double> py = onAxis(ys[k], logY);
        if (!px || !py)
            return std::nullopt;
        points.emplace_back(*px, *py);
    }
    std::stable_sort(points.begin(), points.end(),
                     [](const auto& left, const auto& right) { return left.first < right.first; });
    const std::optional<double> at = onAxis(x, logX);
    if (!at)
        return std::nullopt;
    double y = points.front().second;
    if (count > 1)
    {
        // the segment of x, or the first or the last one beyond the table; a segment of no length is passed over
        std::size_t first = 0;
        while (first + 2 < count && (*at > points[first + 1].first || points[first + 1].first == points[first].first))
            ++first;
        const auto& [x0, y0] = points[first];
        const auto& [x1, y1] = points[first + 1];
        y = x1 == x0 ? 0.5 * (y0 + y1) : y0 + (y1 - y0) * (*at - x0) / (x1 - x0);
    }
    return logY ? std::exp(y) : y;
}

} // namespace oos::base
