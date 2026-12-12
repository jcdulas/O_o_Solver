#include "oos/elements/planes/PlaneShapes.hpp"

#include "oos/elements/core/ShapeFunctions.hpp"
#include "oos/elements/shells/HigherOrderShapes.hpp"

namespace oos::elements
{

namespace
{

template <std::size_t N>
PlaneShapeValues fromShapeValues(const ShapeValues<N>& values)
{
    return {std::vector<double>(values.n.begin(), values.n.end()),
            std::vector<double>(values.dXi.begin(), values.dXi.end()),
            std::vector<double>(values.dEta.begin(), values.dEta.end())};
}

// The linear triangle in the area coordinates L1 = 1 − ξ − η, L2 = ξ, L3 = η.
PlaneShapeValues linearTriangleAt(double xi, double eta)
{
    return {{1.0 - xi - eta, xi, eta}, {-1.0, 1.0, 0.0}, {-1.0, 0.0, 1.0}};
}

PlaneShapeValues bilinearAt(double xi, double eta)
{
    const BilinearShape shape = bilinearShapeAt(xi, eta);
    return {std::vector<double>(shape.n.begin(), shape.n.end()),
            std::vector<double>(shape.dXi.begin(), shape.dXi.end()),
            std::vector<double>(shape.dEta.begin(), shape.dEta.end())};
}

// The three points of the triangle exact for quadratics, weights summing to the parent area ½.
std::vector<QuadraturePoint> triangleThreePointRule()
{
    const double w = 1.0 / 6.0;
    return {{1.0 / 6.0, 1.0 / 6.0, w}, {2.0 / 3.0, 1.0 / 6.0, w}, {1.0 / 6.0, 2.0 / 3.0, w}};
}

template <std::size_t N>
std::vector<QuadraturePoint> toVector(const std::array<QuadraturePoint, N>& rule)
{
    return std::vector<QuadraturePoint>(rule.begin(), rule.end());
}

} // namespace

std::size_t planeNodeCount(PlaneShape shape) noexcept
{
    switch (shape)
    {
    case PlaneShape::Tria3:
        return 3;
    case PlaneShape::Quad4:
        return 4;
    case PlaneShape::Tria6:
        return 6;
    case PlaneShape::Quad8:
        return 8;
    }
    return 0;
}

bool isTriangleShape(PlaneShape shape) noexcept
{
    return shape == PlaneShape::Tria3 || shape == PlaneShape::Tria6;
}

std::size_t planeCornerCount(PlaneShape shape) noexcept
{
    return isTriangleShape(shape) ? 3 : 4;
}

PlaneShapeValues planeShapeAt(PlaneShape shape, double xi, double eta)
{
    switch (shape)
    {
    case PlaneShape::Tria3:
        return linearTriangleAt(xi, eta);
    case PlaneShape::Quad4:
        return bilinearAt(xi, eta);
    case PlaneShape::Tria6:
        return fromShapeValues(QuadraticTriangleShape::at(xi, eta));
    case PlaneShape::Quad8:
        return fromShapeValues(SerendipityQuadShape::at(xi, eta));
    }
    return {};
}

PlaneShapeValues planeCornerShapeAt(PlaneShape shape, double xi, double eta)
{
    return isTriangleShape(shape) ? linearTriangleAt(xi, eta) : bilinearAt(xi, eta);
}

std::vector<QuadraturePoint> planeStiffnessRule(PlaneShape shape)
{
    switch (shape)
    {
    case PlaneShape::Tria3:
        return {{1.0 / 3.0, 1.0 / 3.0, 0.5}};
    case PlaneShape::Quad4:
        return toVector(gaussRule2x2());
    case PlaneShape::Tria6:
        return toVector(QuadraticTriangleShape::massRule());
    case PlaneShape::Quad8:
        return toVector(SerendipityQuadShape::massRule());
    }
    return {};
}

std::vector<QuadraturePoint> planeMassRule(PlaneShape shape)
{
    switch (shape)
    {
    case PlaneShape::Tria3:
        return triangleThreePointRule();
    case PlaneShape::Quad4:
    case PlaneShape::Quad8:
        return toVector(SerendipityQuadShape::massRule());
    case PlaneShape::Tria6:
        return toVector(QuadraticTriangleShape::massRule());
    }
    return {};
}

std::vector<PlanePoint> planeParentCorners(PlaneShape shape)
{
    if (isTriangleShape(shape))
        return {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};
    return {{-1.0, -1.0}, {1.0, -1.0}, {1.0, 1.0}, {-1.0, 1.0}};
}

PlanePoint planeParentCentre(PlaneShape shape)
{
    return isTriangleShape(shape) ? PlanePoint{1.0 / 3.0, 1.0 / 3.0} : PlanePoint{0.0, 0.0};
}

PlaneJacobianAt planeJacobianAt(const std::vector<double>& a, const std::vector<double>& b,
                                const PlaneShapeValues& values)
{
    PlaneJacobianAt j;
    for (std::size_t i = 0; i < values.n.size(); ++i)
    {
        j.j00 += values.dXi[i] * a[i];
        j.j01 += values.dXi[i] * b[i];
        j.j10 += values.dEta[i] * a[i];
        j.j11 += values.dEta[i] * b[i];
    }
    j.det = j.j00 * j.j11 - j.j01 * j.j10;
    if (j.det == 0.0)
        return j;
    j.dA.resize(values.n.size());
    j.dB.resize(values.n.size());
    for (std::size_t i = 0; i < values.n.size(); ++i)
    {
        // [∂/∂a; ∂/∂b] = J⁻¹ [∂/∂ξ; ∂/∂η].
        j.dA[i] = (j.j11 * values.dXi[i] - j.j01 * values.dEta[i]) / j.det;
        j.dB[i] = (-j.j10 * values.dXi[i] + j.j00 * values.dEta[i]) / j.det;
    }
    return j;
}

std::array<PlanePoint, 4> gaussPointsByCorner()
{
    const double g = GAUSS_TWO_POINT_ABSCISSA;
    return {PlanePoint{-g, -g}, PlanePoint{g, -g}, PlanePoint{g, g}, PlanePoint{-g, g}};
}

std::array<double, 4> gaussExtrapolationWeights(const PlanePoint& corner)
{
    const double scale = 1.0 / GAUSS_TWO_POINT_ABSCISSA;
    const BilinearShape weights = bilinearShapeAt(corner.xi * scale, corner.eta * scale);
    return weights.n;
}

} // namespace oos::elements
