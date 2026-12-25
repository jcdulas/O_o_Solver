#include "oos/input/tables/GlueFace.hpp"

#include <cmath>
#include <variant>

namespace oos::input
{

FaceShapeValues GlueFace::shapeAt(FaceCoordinates at) const
{
    return std::get<FaceShapeValues>(faceShapeFunctions(grids(), at.xi, at.eta));
}

base::Vec3 GlueFace::pointAt(FaceCoordinates at) const
{
    const FaceShapeValues shape = shapeAt(at);
    base::Vec3 x{};
    for (std::size_t k = 0; k < shape.count; ++k)
        x = x + shape.values[k] * positions[k];
    return x;
}

std::array<base::Vec3, 2> GlueFace::tangentsAt(FaceCoordinates at) const
{
    const FaceShapeDerivatives d = faceShapeDerivatives(grids(), at.xi, at.eta);
    std::array<base::Vec3, 2> tangents{};
    for (std::size_t k = 0; k < d.count; ++k)
    {
        tangents[0] = tangents[0] + d.dXi[k] * positions[k];
        tangents[1] = tangents[1] + d.dEta[k] * positions[k];
    }
    return tangents;
}

base::Vec3 GlueFace::normalAt(FaceCoordinates at) const
{
    const std::array<base::Vec3, 2> tangents = tangentsAt(at);
    const base::Vec3 n = base::cross(tangents[0], tangents[1]);
    const double area = base::norm(n);
    return area > 0.0 ? n / area : base::Vec3{};
}

// The tangents by central differences of the map (exact for the bilinear and linear maps, O(h²) for the quadratic ones,
// which changes the iterations only, not the point they converge to).
std::optional<FaceCoordinates> GlueFace::footOf(base::Vec3 target) const
{
    constexpr int MAX_ITERATIONS = 30;
    constexpr double STEP = 1.0e-4;            // of the local coordinates, which span 2 (or 1 on a triangle)
    constexpr double CONVERGED_STEP = 1.0e-13; // of the local coordinates: round-off
    constexpr double TRIANGLE_CENTRE = 1.0 / 3.0;
    FaceCoordinates c =
        cornerCount() == 3 ? FaceCoordinates{TRIANGLE_CENTRE, TRIANGLE_CENTRE} : FaceCoordinates{0.0, 0.0};
    for (int iteration = 0; iteration < MAX_ITERATIONS; ++iteration)
    {
        const base::Vec3 r = target - pointAt(c);
        const base::Vec3 a = (pointAt({c.xi + STEP, c.eta}) - pointAt({c.xi - STEP, c.eta})) / (2.0 * STEP);
        const base::Vec3 b = (pointAt({c.xi, c.eta + STEP}) - pointAt({c.xi, c.eta - STEP})) / (2.0 * STEP);
        const double aa = base::dot(a, a);
        const double ab = base::dot(a, b);
        const double bb = base::dot(b, b);
        const double determinant = aa * bb - ab * ab;
        if (!(determinant > 0.0))
            return std::nullopt;
        const double dXi = (bb * base::dot(a, r) - ab * base::dot(b, r)) / determinant;
        const double dEta = (aa * base::dot(b, r) - ab * base::dot(a, r)) / determinant;
        c.xi += dXi;
        c.eta += dEta;
        if (!std::isfinite(c.xi) || !std::isfinite(c.eta))
            return std::nullopt;
        if (std::abs(dXi) + std::abs(dEta) < CONVERGED_STEP)
            break;
    }
    return c;
}

} // namespace oos::input
