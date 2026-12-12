#pragma once

// The shapes of the elements of a plane (the plane elements and the axisymmetric elements): the shape functions of
// the triangles of three and six grids and of the quadrilaterals of four and eight grids, the rules of their
// stiffness and of their mass, the parent coordinates of their corners and of their centre, the Jacobian of the map
// from the parent element to the plane, and the extrapolation of the 2 × 2 Gauss points of a quadrilateral to its
// corners. The grids are the corners first, in the order of the card, then the grids at the middle of the sides
// (Tria6: sides 1-2, 2-3, 3-1; Quad8: sides 1-2, 2-3, 3-4, 4-1).

#include "oos/elements/core/IntegrationRules.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace oos::elements
{

// The parent shape of an element of a plane.
enum class PlaneShape : unsigned char
{
    Tria3,
    Quad4,
    Tria6,
    Quad8
};

// The number of grid points and of corners of a shape.
[[nodiscard]] std::size_t planeNodeCount(PlaneShape shape) noexcept;
[[nodiscard]] std::size_t planeCornerCount(PlaneShape shape) noexcept;
[[nodiscard]] bool isTriangleShape(PlaneShape shape) noexcept;

// The values and parent derivatives of the shape functions of an element at a point (ξ, η).
struct PlaneShapeValues
{
    std::vector<double> n;
    std::vector<double> dXi;
    std::vector<double> dEta;
};

[[nodiscard]] PlaneShapeValues planeShapeAt(PlaneShape shape, double xi, double eta);
// The functions of the corners alone (the linear triangle or the bilinear quadrilateral): what carries a value given
// at the corners (a thickness) over the element.
[[nodiscard]] PlaneShapeValues planeCornerShapeAt(PlaneShape shape, double xi, double eta);

// The rule of the stiffness: one point for the three-node triangle, 2 × 2 for the four-node quadrilateral, seven
// points for the six-node triangle (Hammer, Marlowe & Stroud), 3 × 3 for the eight-node quadrilateral.
[[nodiscard]] std::vector<QuadraturePoint> planeStiffnessRule(PlaneShape shape);
// The rule of the mass: exact for N_i N_j times a linear factor on an element of straight sides (three points for the
// three-node triangle, 3 × 3 for the quadrilaterals, seven points for the six-node triangle).
[[nodiscard]] std::vector<QuadraturePoint> planeMassRule(PlaneShape shape);

// A point of the parent element.
struct PlanePoint
{
    double xi = 0.0;
    double eta = 0.0;
};

// The parent coordinates of the corners, in the order of the card, and of the centre.
[[nodiscard]] std::vector<PlanePoint> planeParentCorners(PlaneShape shape);
[[nodiscard]] PlanePoint planeParentCentre(PlaneShape shape);

// The Jacobian of (ξ, η) → (a, b) at a point, J = [[∂a/∂ξ, ∂b/∂ξ], [∂a/∂η, ∂b/∂η]] (core/ShapeFunctions), its
// determinant and the physical derivatives of the shape functions there (empty when the determinant is zero).
struct PlaneJacobianAt
{
    double j00 = 0.0;
    double j01 = 0.0;
    double j10 = 0.0;
    double j11 = 0.0;
    double det = 0.0;
    std::vector<double> dA;
    std::vector<double> dB;
};

[[nodiscard]] PlaneJacobianAt planeJacobianAt(const std::vector<double>& a, const std::vector<double>& b,
                                              const PlaneShapeValues& values);

// The 2 × 2 Gauss points of a quadrilateral in the order of its corners: (−g, −g), (g, −g), (g, g), (−g, g), g = 1/√3.
[[nodiscard]] std::array<PlanePoint, 4> gaussPointsByCorner();
// The weights of the four Gauss points (in that order) in the value at a corner: the bilinear function through the
// values of the Gauss points, evaluated at the corner (Hinton & Campbell 1974).
[[nodiscard]] std::array<double, 4> gaussExtrapolationWeights(const PlanePoint& corner);

} // namespace oos::elements
