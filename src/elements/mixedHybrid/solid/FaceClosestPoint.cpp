#include "oos/elements/mixedHybrid/solid/FaceClosestPoint.hpp"

#include <cmath>

namespace oos::elements::mixedHybrid
{

namespace
{

constexpr std::size_t COMPONENTS = 3;
// The step of the differences that give the tangents of the face.
constexpr double FACE_TANGENT_STEP = 1.0e-6;
// A point whose coordinates leave [−2, 2] is not on the face: it is not followed further.
constexpr double FARTHEST_COORDINATE = 2.0;

} // namespace

std::optional<std::array<double, 2>> closestPointStep(const SolidPoint& residual,
                                                      const std::array<SolidPoint, 2>& tangent)
{
    const double a00 = dot3(tangent[0], tangent[0]);
    const double a01 = dot3(tangent[0], tangent[1]);
    const double a11 = dot3(tangent[1], tangent[1]);
    const double b0 = -dot3(tangent[0], residual);
    const double b1 = -dot3(tangent[1], residual);
    const double determinant = a00 * a11 - a01 * a01;
    if (!(determinant > 0.0))
        return std::nullopt;
    return std::array<double, 2>{(a11 * b0 - a01 * b1) / determinant, (a00 * b1 - a01 * b0) / determinant};
}

std::optional<ClosestFacePoint> closestFacePoint(const VolumeGeometry& geometry, std::span<const std::size_t> corners,
                                                 const SolidPoint& p, const std::array<double, 2>& guess, double onFace)
{
    const auto functionsOf = [&](const std::array<double, 2>& c)
    { return geometry.functions(facePoint(geometry.shape, corners, c)); };
    const SolidPoint localTarget = sub3(p, geometry.corners.front());
    const auto positionOf = [&](const std::vector<double>& functions)
    {
        SolidPoint x{};
        for (std::size_t j = 0; j < functions.size(); ++j)
            for (std::size_t m = 0; m < COMPONENTS; ++m)
                x[m] += functions[j] * geometry.localCoordinate(j, m);
        return x;
    };
    ClosestFacePoint at{guess, functionsOf(guess), {}};
    at.residual = sub3(positionOf(at.functions), localTarget);
    for (std::size_t step = 0; step < CLOSEST_POINT_STEPS && norm3(at.residual) > onFace; ++step)
    {
        std::array<SolidPoint, 2> tangent;
        for (std::size_t a = 0; a < 2; ++a)
        {
            std::array<double, 2> forward = at.coordinates;
            std::array<double, 2> backward = at.coordinates;
            forward[a] += FACE_TANGENT_STEP;
            backward[a] -= FACE_TANGENT_STEP;
            tangent[a] = scl3(sub3(positionOf(functionsOf(forward)), positionOf(functionsOf(backward))),
                              0.5 / FACE_TANGENT_STEP);
        }
        const std::optional<std::array<double, 2>> delta = closestPointStep(at.residual, tangent);
        if (!delta)
            return std::nullopt;
        at.coordinates = {at.coordinates[0] + (*delta)[0], at.coordinates[1] + (*delta)[1]};
        if (std::fabs(at.coordinates[0]) > FARTHEST_COORDINATE || std::fabs(at.coordinates[1]) > FARTHEST_COORDINATE)
            return std::nullopt;
        at.functions = functionsOf(at.coordinates);
        at.residual = sub3(positionOf(at.functions), localTarget);
        if (std::fabs((*delta)[0]) + std::fabs((*delta)[1]) < CLOSEST_POINT_CONVERGED)
            break;
    }
    return at;
}

} // namespace oos::elements::mixedHybrid
