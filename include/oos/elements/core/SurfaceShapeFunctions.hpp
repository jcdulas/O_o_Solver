#pragma once

#include <array>
#include <cstddef>
#include <span>

namespace oos::elements
{

// The shape functions of a surface of 3 or 4 corners, with or without mid-side nodes (3, 4, 6 or 8 nodes), and their
// derivatives along its parameters (a, b): a quadrilateral on [−1, 1]² with corners (−1, −1), (1, −1), (1, 1), (−1, 1)
// and mid-side nodes on the sides 0-1, 1-2, 2-3, 3-0 (serendipity); a triangle in area coordinates (a, b) with corners
// (0, 0), (1, 0), (0, 1) and mid-side nodes on 0-1, 1-2, 2-0 (Zienkiewicz & Taylor vol. 1, §8.5 and §8.8). The faces of
// the solids and the shells number their nodes this way.
struct SurfaceShape
{
    std::array<double, 8> n{};
    std::array<double, 8> da{};
    std::array<double, 8> db{};
    std::array<double, 4> corner{}; // the linear (bilinear) functions of the corners, which a pressure follows
};
[[nodiscard]] SurfaceShape surfaceShapeAt(std::size_t cornerCount, bool isQuadratic, double a, double b);

// A point of the rule of a pressure on the surface: 3 × 3 Gauss points on a quadrilateral, a rule of degree 4 on a
// triangle.
struct SurfacePoint
{
    double a = 0.0;
    double b = 0.0;
    double weight = 0.0;
};
[[nodiscard]] std::span<const SurfacePoint> surfacePressureRule(std::size_t cornerCount);

} // namespace oos::elements
