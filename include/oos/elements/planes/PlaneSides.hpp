#pragma once

#include "oos/elements/core/ElementFamily.hpp"
#include "oos/elements/planes/PlaneShapes.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <optional>
#include <span>
#include <vector>

// The sides of the plane and axisymmetric elements, and the tractions on them (AxisymTractionLoad, which the plane
// elements take as well).
namespace oos::elements
{

// The side of an element between two neighbouring corners: their places in the order of the shape.
struct PlaneSide
{
    std::size_t first = 0;
    std::size_t second = 0;
};

// The side that a traction names by its two grid points (`gridIds` those of the element in the order of the shape), or
// nothing when they are not two neighbouring corners or the load is another one.
[[nodiscard]] std::optional<PlaneSide> planeSideOf(PlaneShape shape, std::span<const std::int32_t> gridIds,
                                                   const ElementPressure& pressure);
// Reports a pressure that names no side of the element of its row.
[[nodiscard]] base::Diagnostic planeSideProblem(const ElementBatchView& view, const ElementPressure& pressure);

// The width of a side at a point, from its place s (−1 at the first corner, 1 at the second) and its first coordinate:
// a thickness, or the circumference 2π·r of a ring.
using SideWidth = std::function<double(double s, double firstCoordinate)>;

// The equivalent loads (2 N values) of a traction per unit area on a side, linear from `tractions[0]` at its first
// corner to `tractions[1]`, along the normal into the element turned by `angle` (radians) from the first axis towards
// the second, with the grid point in the middle of the side when the shape has one:
//     f_i = ∫ N_i t w ds.
// `a`, `b`: the coordinates of the grid points in the plane of the element.
[[nodiscard]] std::vector<double> planeSideTractionLoads(PlaneShape shape, const std::vector<double>& a,
                                                         const std::vector<double>& b, const PlaneSide& side,
                                                         const std::array<double, 2>& tractions, double angle,
                                                         const SideWidth& widthAt);

} // namespace oos::elements
