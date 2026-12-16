#include "oos/elements/core/FollowerPressure.hpp"

#include "oos/elements/core/SurfaceShapeFunctions.hpp"

#include <vector>

namespace oos::elements
{

namespace
{

// Gives the functions of a missing mid-side node to the corners of its side, half each.
void giveToCorners(std::array<double, 8>& values, std::size_t corners, std::size_t missing)
{
    const std::size_t first = missing - corners;
    values[first] += 0.5 * values[missing];
    values[(first + 1) % corners] += 0.5 * values[missing];
    values[missing] = 0.0;
}

} // namespace

void appendFollowerStiffness(const ElementBatchView& view, std::int64_t elementRow, const PressureSurface& surface,
                             const std::array<double, 4>& cornerPressures, ElementMatrixBlock& block)
{
    // The nodes the surface has: their places in it, positions and displacement systems.
    std::vector<std::size_t> nodes; // at most 8
    std::vector<base::Vec3> positions;
    std::vector<base::Mat3> frames;
    std::vector<ElementDof> dofs;
    for (std::size_t i = 0; i < surface.nodeCount; ++i)
    {
        if (surface.gridRows[i] == PressureSurface::ABSENT)
            continue;
        nodes.push_back(i);
        positions.push_back(view.positionInBasic(surface.gridRows[i]));
        frames.push_back(view.displacementFrame(surface.gridRows[i]));
        for (int component = 1; component <= 3; ++component)
            dofs.push_back(ElementDof::grid(surface.gridRows[i], component));
    }
    const std::size_t count = nodes.size();
    const std::size_t size = 3 * count;
    const bool isQuadratic = surface.nodeCount > surface.cornerCount;
    std::vector<double> stiffness(size * size, 0.0); // in the basic system
    for (const SurfacePoint& point : surfacePressureRule(surface.cornerCount))
    {
        SurfaceShape shape = surfaceShapeAt(surface.cornerCount, isQuadratic, point.a, point.b);
        for (std::size_t i = surface.cornerCount; i < surface.nodeCount; ++i)
            if (surface.gridRows[i] == PressureSurface::ABSENT)
                for (std::array<double, 8>* values : {&shape.n, &shape.da, &shape.db})
                    giveToCorners(*values, surface.cornerCount, i);
        base::Vec3 alongA{};
        base::Vec3 alongB{};
        for (std::size_t i = 0; i < count; ++i)
        {
            alongA = alongA + shape.da[nodes[i]] * positions[i];
            alongB = alongB + shape.db[nodes[i]] * positions[i];
        }
        double pressure = 0.0;
        for (std::size_t c = 0; c < surface.cornerCount; ++c)
            pressure += shape.corner[c] * cornerPressures[c];
        const double amplitude = -surface.side * point.weight * pressure;
        for (std::size_t j = 0; j < count; ++j)
            for (std::size_t d = 0; d < 3; ++d)
            {
                base::Vec3 unit{};
                unit[d] = 1.0;
                // The change of the area vector when node j moves by the unit vector of component d.
                const base::Vec3 change = shape.da[nodes[j]] * base::cross(unit, alongB) +
                                          shape.db[nodes[j]] * base::cross(alongA, unit);
                for (std::size_t i = 0; i < count; ++i)
                    for (std::size_t c = 0; c < 3; ++c)
                        stiffness[(3 * i + c) * size + 3 * j + d] += amplitude * shape.n[nodes[i]] * change[c];
            }
    }
    // Its symmetric part, in the displacement systems: R_iᵀ·½(K_ij + K_jiᵀ)·R_j.
    std::vector<double> values(size * size, 0.0);
    for (std::size_t i = 0; i < count; ++i)
        for (std::size_t j = 0; j < count; ++j)
        {
            base::Mat3 symmetric{};
            for (std::size_t c = 0; c < 3; ++c)
                for (std::size_t d = 0; d < 3; ++d)
                    symmetric(c, d) = 0.5 * (stiffness[(3 * i + c) * size + 3 * j + d] +
                                             stiffness[(3 * j + d) * size + 3 * i + c]);
            const base::Mat3 turned = frames[i].transposed() * symmetric * frames[j];
            for (std::size_t c = 0; c < 3; ++c)
                for (std::size_t d = 0; d < 3; ++d)
                    values[(3 * i + c) * size + 3 * j + d] = turned(c, d);
        }
    block.append(elementRow, dofs, values);
}

} // namespace oos::elements
