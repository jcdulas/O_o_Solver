// The checks of the differential stiffness of the bars and beams (elements/bars_beams/BeamDifferential): a rigid
// rotation turns the end forces and gives the semitangential end moments, at the ends of the element and at its grid
// points through offsets and displacement systems that are no coordinate axes.

#include "CheckRunner.hpp"
#include "oos/elements/bars_beams/BeamDifferential.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <string>

using oos::base::Mat3;
using oos::base::Vec3;
using oos::base::cross;
using oos::elements::BeamData;

namespace
{

constexpr double LENGTH = 1.7;

// An unsymmetric section whose neutral axis is off the element axis, so that every term is there.
oos::elements::BeamSection section()
{
    oos::elements::BeamSection s;
    s.count = 2;
    for (std::size_t k = 0; k < 2; ++k)
    {
        oos::elements::BeamStation& station = s.stations[k];
        station.position = static_cast<double>(k);
        station.area = 4.0e-3 * (1.0 + 0.3 * static_cast<double>(k));
        station.inertia1 = 8.0e-6;
        station.inertia2 = 2.0e-6;
        station.torsionalConstant = 5.0e-6;
        station.neutralAxis = {0.01, -0.02};
    }
    return s;
}

// End forces in equilibrium on an element without loads between its ends: the six at B, those at A from them.
std::array<double, 12> balancedEndForces()
{
    const std::array<double, 6> atB{1000.0, -300.0, 200.0, 70.0, -90.0, 110.0};
    std::array<double, 12> f{};
    for (std::size_t i = 0; i < 6; ++i)
    {
        f[6 + i] = atB[i];
        f[i] = -atB[i];
    }
    // The moments of the forces at B about A.
    f[4] += LENGTH * atB[2];
    f[5] -= LENGTH * atB[1];
    return f;
}

// The rotation matrix of the angles (a, b) about z then x, for frames that are no coordinate axes.
Mat3 turned(double a, double b)
{
    const Mat3 aboutZ = oos::base::matrixFromRows({std::cos(a), -std::sin(a), 0.0}, {std::sin(a), std::cos(a), 0.0},
                                                  {0.0, 0.0, 1.0});
    const Mat3 aboutX = oos::base::matrixFromRows({1.0, 0.0, 0.0}, {0.0, std::cos(b), -std::sin(b)},
                                                  {0.0, std::sin(b), std::cos(b)});
    return aboutZ * aboutX;
}

} // namespace

CHECK_CASE("beam differential stiffness: a rigid rotation turns the end forces, the moments semitangential")
{
    const std::array<double, 12> f = balancedEndForces();
    const auto k = oos::elements::beamEndDifferentialStiffness(section(), LENGTH, f);
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
        Vec3 omega{};
        omega[axis] = 1.0;
        std::array<double, 12> u{};
        const Vec3 atB = cross(omega, {LENGTH, 0.0, 0.0});
        for (std::size_t i = 0; i < 3; ++i)
        {
            u[6 + i] = atB[i];
            u[3 + i] = u[9 + i] = omega[i];
        }
        const std::array<double, 12> turnedForces = k * u;
        for (std::size_t end = 0; end < 2; ++end)
        {
            const Vec3 force = cross(omega, {f[6 * end], f[6 * end + 1], f[6 * end + 2]});
            const Vec3 moment = cross(omega, {f[6 * end + 3], f[6 * end + 4], f[6 * end + 5]});
            for (std::size_t i = 0; i < 3; ++i)
            {
                const std::string where = "axis " + std::to_string(axis) + ", end " + std::to_string(end);
                runner.expectNear(turnedForces[6 * end + i], force[i], 1.0e-10, where + ", force");
                runner.expectNear(turnedForces[6 * end + 3 + i], 0.5 * moment[i], 1.0e-10, where + ", moment");
            }
        }
    }
}

CHECK_CASE("beam differential stiffness: the same at the grid points, through offsets and displacement systems")
{
    BeamData beam;
    beam.section = section();
    beam.geometry.axes = turned(0.4, -0.7);
    beam.geometry.frameA = turned(1.1, 0.2);
    beam.geometry.frameB = turned(-0.3, 0.9);
    beam.geometry.offsetA = {0.1, -0.2, 0.05};
    beam.geometry.offsetB = {-0.07, 0.03, 0.12};
    beam.geometry.length = LENGTH;
    const std::array<double, 12> ends = balancedEndForces();
    const auto k = oos::elements::beamDifferentialStiffness(beam, ends);
    // The forces of the grid points on the element, in their displacement systems, and the two grid points in basic.
    const auto transform = beam.geometry.endTransform();
    const std::array<double, 12> f = transform.transposed() * ends;
    const Vec3 span = LENGTH * (beam.geometry.axes * Vec3{1.0, 0.0, 0.0});
    const std::array<Vec3, 2> grids{Vec3{} - beam.geometry.offsetA, span - beam.geometry.offsetB};
    const std::array<const Mat3*, 2> frames{&beam.geometry.frameA, &beam.geometry.frameB};
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
        Vec3 omega{};
        omega[axis] = 1.0;
        std::array<double, 12> u{};
        for (std::size_t end = 0; end < 2; ++end)
        {
            const Vec3 moved = frames[end]->transposed() * cross(omega, grids[end]);
            const Vec3 rotated = frames[end]->transposed() * omega;
            for (std::size_t i = 0; i < 3; ++i)
            {
                u[6 * end + i] = moved[i];
                u[6 * end + 3 + i] = rotated[i];
            }
        }
        const std::array<double, 12> turnedForces = k * u;
        for (std::size_t end = 0; end < 2; ++end)
        {
            const Vec3 inFrame = frames[end]->transposed() * omega;
            const Vec3 force = cross(inFrame, {f[6 * end], f[6 * end + 1], f[6 * end + 2]});
            const Vec3 moment = cross(inFrame, {f[6 * end + 3], f[6 * end + 4], f[6 * end + 5]});
            for (std::size_t i = 0; i < 3; ++i)
            {
                const std::string where = "axis " + std::to_string(axis) + ", grid " + std::to_string(end);
                runner.expectNear(turnedForces[6 * end + i], force[i], 1.0e-10, where + ", force");
                runner.expectNear(turnedForces[6 * end + 3 + i], 0.5 * moment[i], 1.0e-10, where + ", moment");
            }
        }
    }
}
