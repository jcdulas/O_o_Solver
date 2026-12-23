#pragma once

#include "oos/elements/mixedHybrid/solid/VolumeGeometry.hpp"

#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <vector>

// The point of a face of a solid element of the formulation closest to a given point, on the face the element has: its
// sides may be curves (the parabolas of mid-side grid points, the normals shared across the mesh lines), and the point
// of the reference face with the coordinates of a point of the flat facet through the corners is then another point of
// the surface. Used where something outside the element reads its displacement at a place in space: the skin along the
// fibre of a shell (SolidPartTies.cpp) and the primary face of a glued contact (MixedHybridModel::facePointMotion).

namespace oos::elements::mixedHybrid
{

// One Gauss-Newton step towards the point of a surface closest to p: (Jᵀ J) δ = −Jᵀ r, r the residual (the point of the
// surface less p) and J the two tangents; empty when the tangents do not span a plane.
[[nodiscard]] std::optional<std::array<double, 2>> closestPointStep(const SolidPoint& residual,
                                                                    const std::array<SolidPoint, 2>& tangent);

// The steps of the iteration, and the size of a step of the coordinates below which it has converged.
inline constexpr std::size_t CLOSEST_POINT_STEPS = 30;
inline constexpr double CLOSEST_POINT_CONVERGED = 1.0e-13;

struct ClosestFacePoint
{
    std::array<double, 2> coordinates{}; // of the face (faceWeights); outside [0, 1] for a point beside the face
    std::vector<double> functions;       // of the element there (VolumeGeometry::functions)
    SolidPoint residual{};               // the point of the face less p
};

// The point closest to p on the face whose corners are `corners` (local to the shape of the element), sought by a
// Gauss-Newton iteration from the coordinates `guess`: X(c) the point of the element at the coordinates c of the face,
// its tangents by differences. It stops at once when the point of the guess is p within `onFace`, a length (a straight
// face whose coordinates are known: the functions are evaluated once). Empty when the iteration leaves the face far
// behind or the face is degenerate.
[[nodiscard]] std::optional<ClosestFacePoint> closestFacePoint(const VolumeGeometry& geometry,
                                                               std::span<const std::size_t> corners,
                                                               const SolidPoint& p, const std::array<double, 2>& guess,
                                                               double onFace);

} // namespace oos::elements::mixedHybrid
