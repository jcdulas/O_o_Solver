#include "oos/elements/solids/SolidPressure.hpp"

#include "oos/elements/core/SurfaceShapeFunctions.hpp"

#include <algorithm>

namespace oos::elements
{

std::optional<SolidFaceNodes> findSolidFace(SolidShape shape, std::span<const std::int32_t> elementIds,
                                            std::span<const std::int32_t> faceCorners)
{
    for (const SolidFace& face : solidFaces(shape))
    {
        if (face.cornerCount != faceCorners.size())
            continue;
        SolidFaceNodes found;
        found.cornerCount = face.cornerCount;
        bool isMatch = true;
        for (std::size_t k = 0; k < faceCorners.size() && isMatch; ++k)
        {
            const auto corner = std::find_if(face.corners.begin(), face.corners.begin() + face.cornerCount,
                                             [&](std::uint8_t c) { return elementIds[c] == faceCorners[k]; });
            isMatch = corner != face.corners.begin() + face.cornerCount;
            if (isMatch)
                found.nodes[k] = *corner;
        }
        if (!isMatch)
            continue;
        found.count = found.cornerCount;
        if (isQuadraticSolid(shape))
        {
            for (std::size_t k = 0; k < found.cornerCount; ++k)
            {
                const std::size_t a = found.nodes[k];
                const std::size_t b = found.nodes[(k + 1) % found.cornerCount];
                for (const SolidEdge& edge : solidEdges(shape))
                    if ((edge.first == a && edge.second == b) || (edge.first == b && edge.second == a))
                        found.nodes[found.count++] = edge.middle;
            }
        }
        return found;
    }
    return std::nullopt;
}

bool isSolidFaceOutward(SolidShape shape, std::span<const base::Vec3> positions, const SolidFaceNodes& face)
{
    // Away from the centroid of the element's corners.
    base::Vec3 centroid{};
    const auto& origin = positions[face.nodes[0]];
    const std::size_t corners = solidCornerCount(shape);
    for (std::size_t c = 0; c < corners; ++c)
        centroid = centroid + (positions[c] - origin);
    centroid = centroid / static_cast<double>(corners);
    base::Vec3 faceCentre{};
    for (std::size_t k = 0; k < face.cornerCount; ++k)
        faceCentre = faceCentre + (positions[face.nodes[k]] - origin);
    faceCentre = faceCentre / static_cast<double>(face.cornerCount);

    const bool isQuadratic = face.count > face.cornerCount;
    double orientation = 0.0;
    for (const SurfacePoint& point : surfacePressureRule(face.cornerCount))
    {
        const SurfaceShape f = surfaceShapeAt(face.cornerCount, isQuadratic, point.a, point.b);
        base::Vec3 ta{};
        base::Vec3 tb{};
        for (std::size_t i = 0; i < face.count; ++i)
        {
            const base::Vec3 offset = positions[face.nodes[i]] - origin;
            ta = ta + f.da[i] * offset;
            tb = tb + f.db[i] * offset;
        }
        orientation += point.weight * base::dot(base::cross(ta, tb), faceCentre - centroid);
    }
    return !(orientation < 0.0);
}

SolidFaceLoads solidPressureLoads(SolidShape shape, std::span<const base::Vec3> positions, const SolidFaceNodes& face,
                                  const std::array<double, 4>& cornerPressures)
{
    const bool isQuadratic = face.count > face.cornerCount;
    SolidFaceLoads loads;
    loads.count = face.count;
    for (std::size_t i = 0; i < face.count; ++i)
        loads.nodes[i] = face.nodes[i];

    const base::Vec3 origin = positions[face.nodes[0]];
    std::array<base::Vec3, 8> forces{};
    const auto addPoint = [&](const SurfaceShape& f, double weight)
    {
        base::Vec3 ta{};
        base::Vec3 tb{};
        double pressure = 0.0;
        for (std::size_t i = 0; i < face.count; ++i)
        {
            const auto offset = positions[face.nodes[i]] - origin;
            ta = ta + f.da[i] * offset;
            tb = tb + f.db[i] * offset;
        }
        for (std::size_t k = 0; k < face.cornerCount; ++k)
            pressure += f.corner[k] * cornerPressures[k];
        const base::Vec3 area = base::cross(ta, tb);
        for (std::size_t i = 0; i < face.count; ++i)
            forces[i] = forces[i] - (weight * pressure * f.n[i]) * area;
    };
    for (const SurfacePoint& point : surfacePressureRule(face.cornerCount))
        addPoint(surfaceShapeAt(face.cornerCount, isQuadratic, point.a, point.b), point.weight);
    // −p n with n outward: when the face's parametrisation points inward, its area vector is reversed.
    const double sign = isSolidFaceOutward(shape, positions, face) ? 1.0 : -1.0;
    for (std::size_t i = 0; i < face.count; ++i)
        loads.forces[i] = sign * forces[i];
    return loads;
}

} // namespace oos::elements
