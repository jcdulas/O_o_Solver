#include "oos/elements/planes/PlaneSides.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/elements/core/SolidIntegrationRules.hpp"

#include <cmath>
#include <string>

namespace oos::elements
{

std::optional<PlaneSide> planeSideOf(PlaneShape shape, std::span<const std::int32_t> gridIds,
                                     const ElementPressure& pressure)
{
    if (!pressure.tractionAngle || pressure.faceNodes.size() != 2)
        return std::nullopt;
    const std::size_t corners = planeCornerCount(shape);
    for (std::size_t c = 0; c < corners; ++c)
    {
        const std::size_t next = (c + 1) % corners;
        if (gridIds[c] == pressure.faceNodes[0] && gridIds[next] == pressure.faceNodes[1])
            return PlaneSide{c, next};
        if (gridIds[next] == pressure.faceNodes[0] && gridIds[c] == pressure.faceNodes[1])
            return PlaneSide{next, c};
    }
    return std::nullopt;
}

base::Diagnostic planeSideProblem(const ElementBatchView& view, const ElementPressure& pressure)
{
    base::Diagnostic diagnostic;
    diagnostic.code = "unsupported-load";
    diagnostic.card = std::string(pressure.card);
    diagnostic.id = pressure.setId;
    diagnostic.field = "elemId";
    diagnostic.message = base::concatenate(
        {"expected an AxisymTractionLoad between two neighbouring corners of ", view.card(), " ",
         std::to_string(view.elementId(pressure.elementRow)),
         ", found another card or another pair of grid points; give the traction on a side of the element"});
    return diagnostic;
}

std::vector<double> planeSideTractionLoads(PlaneShape shape, const std::vector<double>& a, const std::vector<double>& b,
                                           const PlaneSide& side, const std::array<double, 2>& tractions, double angle,
                                           const SideWidth& widthAt)
{
    const std::size_t n = planeNodeCount(shape);
    const std::size_t corners = planeCornerCount(shape);
    // The grid point in the middle of the side: the mid-side nodes follow the corners, that of the side k, k + 1 at
    // corners + k.
    const std::size_t place = side.second == (side.first + 1) % corners ? side.first : side.second;
    const std::optional<std::size_t> middle = n > corners ? std::optional<std::size_t>(corners + place) : std::nullopt;
    // The side the element lies on: that of the middle of its corners.
    double centreA = 0.0;
    double centreB = 0.0;
    for (std::size_t c = 0; c < corners; ++c)
    {
        centreA += a[c] / static_cast<double>(corners);
        centreB += b[c] / static_cast<double>(corners);
    }
    std::vector<double> loads(2 * n, 0.0);
    const GaussLegendreRule rule = gaussLegendreRule(4); // exact: N_i, t, w and the tangent of degrees 2, 1, 2 and 1
    for (std::size_t g = 0; g < rule.count; ++g)
    {
        const double s = rule.abscissae[g]; // −1 at the first corner, 1 at the second
        std::array<double, 3> values{0.5 * (1.0 - s), 0.5 * (1.0 + s), 0.0};
        std::array<double, 3> slopes{-0.5, 0.5, 0.0};
        const std::array<std::size_t, 3> nodes{side.first, side.second, middle.value_or(side.first)};
        const std::size_t count = middle ? 3 : 2;
        const double traction = values[0] * tractions[0] + values[1] * tractions[1];
        if (middle)
        {
            values = {0.5 * s * (s - 1.0), 0.5 * s * (s + 1.0), 1.0 - s * s};
            slopes = {s - 0.5, s + 0.5, -2.0 * s};
        }
        double x = 0.0;
        double y = 0.0;
        double tangentA = 0.0;
        double tangentB = 0.0;
        for (std::size_t i = 0; i < count; ++i)
        {
            x += values[i] * a[nodes[i]];
            y += values[i] * b[nodes[i]];
            tangentA += slopes[i] * a[nodes[i]];
            tangentB += slopes[i] * b[nodes[i]];
        }
        // The normal times ds, into the element.
        double normalA = -tangentB;
        double normalB = tangentA;
        if (normalA * (centreA - x) + normalB * (centreB - y) < 0.0)
        {
            normalA = -normalA;
            normalB = -normalB;
        }
        const double forceA = std::cos(angle) * normalA - std::sin(angle) * normalB;
        const double forceB = std::sin(angle) * normalA + std::cos(angle) * normalB;
        const double factor = widthAt(s, x) * traction * rule.weights[g];
        for (std::size_t i = 0; i < count; ++i)
        {
            loads[2 * nodes[i]] += factor * values[i] * forceA;
            loads[2 * nodes[i] + 1] += factor * values[i] * forceB;
        }
    }
    return loads;
}

} // namespace oos::elements
