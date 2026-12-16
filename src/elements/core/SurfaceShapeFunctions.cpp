#include "oos/elements/core/SurfaceShapeFunctions.hpp"

#include "oos/elements/core/SolidIntegrationRules.hpp"

#include <vector>

namespace oos::elements
{

namespace
{

// 3 × 3 Gauss points on [−1, 1]², and a triangle rule of degree 4 (the triangle of a pentahedron rule with one point
// along ζ, whose weight 2 is divided out).
constexpr std::size_t QUAD_POINTS = 3;
constexpr std::size_t TRIANGLE_DEGREE = 4;

std::vector<SurfacePoint> quadRule()
{
    std::vector<SurfacePoint> points; // QUAD_POINTS²
    const GaussLegendreRule g = gaussLegendreRule(QUAD_POINTS);
    for (std::size_t i = 0; i < g.count; ++i)
        for (std::size_t j = 0; j < g.count; ++j)
            points.push_back({g.abscissae[i], g.abscissae[j], g.weights[i] * g.weights[j]});
    return points;
}

std::vector<SurfacePoint> triangleRule()
{
    std::vector<SurfacePoint> points; // the points of the rule
    for (const SolidQuadraturePoint& point : pentahedronRule(TRIANGLE_DEGREE, 1).all())
        points.push_back({point.point.xi, point.point.eta, 0.5 * point.weight});
    return points;
}

[[nodiscard]] SurfaceShape quadShape(double a, double b, bool isQuadratic)
{
    constexpr std::array<double, 4> CA{-1.0, 1.0, 1.0, -1.0};
    constexpr std::array<double, 4> CB{-1.0, -1.0, 1.0, 1.0};
    SurfaceShape f;
    for (std::size_t i = 0; i < 4; ++i)
    {
        const double pa = 1.0 + CA[i] * a;
        const double pb = 1.0 + CB[i] * b;
        f.corner[i] = 0.25 * pa * pb;
        if (!isQuadratic)
        {
            f.n[i] = f.corner[i];
            f.da[i] = 0.25 * CA[i] * pb;
            f.db[i] = 0.25 * CB[i] * pa;
            continue;
        }
        const double s = CA[i] * a + CB[i] * b - 1.0;
        f.n[i] = 0.25 * pa * pb * s;
        f.da[i] = 0.25 * CA[i] * pb * (s + pa);
        f.db[i] = 0.25 * CB[i] * pa * (s + pb);
    }
    if (!isQuadratic)
        return f;
    // Mid-side nodes: edges 0-1 (b = −1), 1-2 (a = 1), 2-3 (b = 1), 3-0 (a = −1).
    f.n[4] = 0.5 * (1.0 - a * a) * (1.0 - b);
    f.da[4] = -a * (1.0 - b);
    f.db[4] = -0.5 * (1.0 - a * a);
    f.n[5] = 0.5 * (1.0 + a) * (1.0 - b * b);
    f.da[5] = 0.5 * (1.0 - b * b);
    f.db[5] = -b * (1.0 + a);
    f.n[6] = 0.5 * (1.0 - a * a) * (1.0 + b);
    f.da[6] = -a * (1.0 + b);
    f.db[6] = 0.5 * (1.0 - a * a);
    f.n[7] = 0.5 * (1.0 - a) * (1.0 - b * b);
    f.da[7] = -0.5 * (1.0 - b * b);
    f.db[7] = -b * (1.0 - a);
    return f;
}

[[nodiscard]] SurfaceShape triangleShape(double a, double b, bool isQuadratic)
{
    const std::array<double, 3> l{1.0 - a - b, a, b};
    constexpr std::array<double, 3> LA{-1.0, 1.0, 0.0};
    constexpr std::array<double, 3> LB{-1.0, 0.0, 1.0};
    SurfaceShape f;
    for (std::size_t i = 0; i < 3; ++i)
    {
        f.corner[i] = l[i];
        if (!isQuadratic)
        {
            f.n[i] = l[i];
            f.da[i] = LA[i];
            f.db[i] = LB[i];
            continue;
        }
        f.n[i] = l[i] * (2.0 * l[i] - 1.0);
        f.da[i] = (4.0 * l[i] - 1.0) * LA[i];
        f.db[i] = (4.0 * l[i] - 1.0) * LB[i];
    }
    if (!isQuadratic)
        return f;
    constexpr std::array<std::array<std::size_t, 2>, 3> EDGES{{{0, 1}, {1, 2}, {2, 0}}};
    for (std::size_t e = 0; e < 3; ++e)
    {
        const std::size_t i = EDGES[e][0];
        const std::size_t j = EDGES[e][1];
        f.n[3 + e] = 4.0 * l[i] * l[j];
        f.da[3 + e] = 4.0 * (LA[i] * l[j] + l[i] * LA[j]);
        f.db[3 + e] = 4.0 * (LB[i] * l[j] + l[i] * LB[j]);
    }
    return f;
}

} // namespace

SurfaceShape surfaceShapeAt(std::size_t cornerCount, bool isQuadratic, double a, double b)
{
    return cornerCount == 4 ? quadShape(a, b, isQuadratic) : triangleShape(a, b, isQuadratic);
}

std::span<const SurfacePoint> surfacePressureRule(std::size_t cornerCount)
{
    static const std::vector<SurfacePoint> QUAD = quadRule();
    static const std::vector<SurfacePoint> TRIANGLE = triangleRule();
    return cornerCount == 4 ? QUAD : TRIANGLE;
}

} // namespace oos::elements
