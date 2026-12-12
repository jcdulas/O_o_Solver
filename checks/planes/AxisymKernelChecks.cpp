// The checks of the axisymmetric kernel (elements/planes/AxisymKernel): a translation along the axis carries no
// force and a radial one does (it stretches the circles), a field of uniform strains gives its state at every place
// of a distorted element, a corner on the axis included, the mass is that of the ring (Pappus), and the derived
// values of a state are those of its principal values.

#include "CheckRunner.hpp"
#include "oos/elements/planes/AxisymKernel.hpp"

#include <array>
#include <cmath>
#include <numbers>
#include <string>
#include <vector>

using oos::elements::AxisymElementData;
using oos::elements::AxisymState;
using oos::elements::PlaneMatrix;
using oos::elements::PlaneShape;

namespace
{

constexpr double YOUNG = 70000.0;
constexpr double POISSON = 0.3;
constexpr double DENSITY = 2.7e-9;
constexpr double TOLERANCE = 1.0e-9;

std::string nameOf(PlaneShape shape)
{
    switch (shape)
    {
    case PlaneShape::Tria3:
        return "tria3";
    case PlaneShape::Quad4:
        return "quad4";
    case PlaneShape::Tria6:
        return "tria6";
    case PlaneShape::Quad8:
        return "quad8";
    }
    return "";
}

// A distorted element of each shape, its first corner on the axis (r = 0) for the triangles.
AxisymElementData distorted(PlaneShape shape)
{
    AxisymElementData element;
    element.shape = shape;
    element.youngModulus = YOUNG;
    element.poissonRatio = POISSON;
    element.density = DENSITY;
    const bool isTriangle = shape == PlaneShape::Tria3 || shape == PlaneShape::Tria6;
    std::vector<double> r = isTriangle ? std::vector<double>{0.0, 9.0, 2.0} : std::vector<double>{1.0, 10.0, 12.0, 2.0};
    std::vector<double> z = isTriangle ? std::vector<double>{0.1, 1.5, 7.0} : std::vector<double>{0.0, 1.0, 6.0, 5.0};
    const std::size_t corners = r.size();
    if (shape == PlaneShape::Tria6 || shape == PlaneShape::Quad8)
        for (std::size_t i = 0; i < corners; ++i)
        {
            const std::size_t j = (i + 1) % corners;
            r.push_back(0.5 * (r[i] + r[j]));
            z.push_back(0.5 * (z[i] + z[j]));
        }
    element.r = r;
    element.z = z;
    return element;
}

std::vector<double> times(const PlaneMatrix& k, const std::vector<double>& q)
{
    std::vector<double> result(k.size, 0.0);
    for (std::size_t row = 0; row < k.size; ++row)
        for (std::size_t c = 0; c < k.size; ++c)
            result[row] += k(row, c) * q[c];
    return result;
}

double largest(const std::vector<double>& values)
{
    double result = 0.0;
    for (const double value : values)
        result = std::fmax(result, std::fabs(value));
    return result;
}

template <typename Field>
std::vector<double> nodalField(const AxisymElementData& element, Field field)
{
    std::vector<double> q;
    for (std::size_t i = 0; i < element.r.size(); ++i)
    {
        const std::array<double, 2> u = field(element.r[i], element.z[i]);
        q.push_back(u[0]);
        q.push_back(u[1]);
    }
    return q;
}

const std::array<PlaneShape, 4> SHAPES{PlaneShape::Tria3, PlaneShape::Quad4, PlaneShape::Tria6, PlaneShape::Quad8};

} // namespace

CHECK_CASE("axisymmetric: a translation along the axis carries no force, a radial one stretches the circles")
{
    for (const PlaneShape shape : SHAPES)
    {
        const AxisymElementData element = distorted(shape);
        const PlaneMatrix k = oos::elements::axisymStiffness(element);
        const double scale = largest(k.values);
        const std::vector<double> axial =
            nodalField(element, [](double, double) { return std::array<double, 2>{0.0, 1.0}; });
        runner.expect(largest(times(k, axial)) <= 1.0e-8 * scale, nameOf(shape) + ": an axial translation has forces");
        const std::vector<double> radial =
            nodalField(element, [](double, double) { return std::array<double, 2>{1.0, 0.0}; });
        runner.expect(largest(times(k, radial)) > 1.0e-6 * scale, nameOf(shape) + ": a radial motion has no force");
    }
}

CHECK_CASE("axisymmetric: uniform strains give their state at every place, a corner on the axis included")
{
    // u_r = a r, u_z = c z + g r: ε_r = ε_θ = a, ε_z = c, γ_rz = g.
    const double a = 1.0e-3;
    const double c = -4.0e-4;
    const double g = 6.0e-4;
    const double k = YOUNG / ((1.0 + POISSON) * (1.0 - 2.0 * POISSON));
    const double sr = k * ((1.0 - POISSON) * a + POISSON * c + POISSON * a);
    const double sz = k * ((1.0 - POISSON) * c + 2.0 * POISSON * a);
    const double tau = YOUNG / (2.0 * (1.0 + POISSON)) * g;
    for (const PlaneShape shape : SHAPES)
    {
        const AxisymElementData element = distorted(shape);
        const std::vector<double> q =
            nodalField(element, [&](double r, double z) { return std::array<double, 2>{a * r, c * z + g * r}; });
        const std::vector<AxisymState> states = oos::elements::axisymStates(element, q);
        runner.expect(states.size() == (shape == PlaneShape::Quad4 || shape == PlaneShape::Quad8 ? 5u : 4u),
                      nameOf(shape) + ": the number of places");
        for (const AxisymState& s : states)
        {
            runner.expectNear(s.strainR, a, TOLERANCE, nameOf(shape) + ": radial strain");
            runner.expectNear(s.strainTheta, a, TOLERANCE, nameOf(shape) + ": hoop strain");
            runner.expectNear(s.strainZ, c, TOLERANCE, nameOf(shape) + ": axial strain");
            runner.expectNear(s.shearStrain, g, TOLERANCE, nameOf(shape) + ": shear strain");
            runner.expectNear(s.stressR, sr, TOLERANCE, nameOf(shape) + ": radial stress");
            runner.expectNear(s.stressTheta, sr, TOLERANCE, nameOf(shape) + ": hoop stress");
            runner.expectNear(s.stressZ, sz, TOLERANCE, nameOf(shape) + ": axial stress");
            runner.expectNear(s.shearStress, tau, TOLERANCE, nameOf(shape) + ": shear stress");
        }
    }
}

CHECK_CASE("axisymmetric: the mass is that of the ring, 2 pi rho times the area times the radius of its centroid")
{
    for (const PlaneShape shape : SHAPES)
    {
        const AxisymElementData element = distorted(shape);
        // The area and the first moment about the axis of the straight-sided corners.
        const std::size_t corners = shape == PlaneShape::Tria3 || shape == PlaneShape::Tria6 ? 3 : 4;
        double area = 0.0;
        double moment = 0.0;
        for (std::size_t i = 0; i < corners; ++i)
        {
            const std::size_t j = (i + 1) % corners;
            const double cross = element.r[i] * element.z[j] - element.r[j] * element.z[i];
            area += 0.5 * cross;
            moment += (element.r[i] + element.r[j]) * cross / 6.0;
        }
        const double expected = 2.0 * std::numbers::pi * DENSITY * std::fabs(moment);
        runner.expect(area != 0.0, "the area");
        runner.expectNear(oos::elements::axisymTotalMass(element) / expected, 1.0, 1.0e-12,
                          nameOf(shape) + ": the total mass");
        for (const bool lumped : {false, true})
        {
            const PlaneMatrix m = oos::elements::axisymMass(element, lumped);
            double sum = 0.0;
            for (std::size_t row = 0; row < m.size; row += 2)
                for (std::size_t c = 0; c < m.size; c += 2)
                    sum += m(row, c);
            runner.expectNear(sum / expected, 1.0, 1.0e-12,
                              nameOf(shape) + (lumped ? ": the lumped mass" : ": the consistent mass"));
        }
    }
}

CHECK_CASE("axisymmetric: the derived values of a state")
{
    AxisymState state;
    state.stressR = -1000.0;
    state.stressZ = -1500.0;
    state.shearStress = -120.0;
    state.stressTheta = -1700.0;
    // In the r-z plane: centre −1250, radius √(250² + 120²) = 277.31; with the hoop stress the principal values are
    // −972.69, −1527.31, −1700: the hoop stress has the largest magnitude.
    const oos::elements::AxisymDerived derived = oos::elements::axisymStressValues(state);
    const double centre = 0.5 * (state.stressR + state.stressZ);
    const double radius = std::hypot(0.5 * (state.stressR - state.stressZ), state.shearStress);
    const double p1 = centre + radius;
    const double p2 = centre - radius;
    runner.expectNear(derived.largestPrincipal, state.stressTheta, 1.0e-12, "the principal of largest magnitude");
    runner.expectNear(derived.largestShear, 0.5 * (p1 - state.stressTheta), 1.0e-12, "the largest shear");
    const double vonMises =
        std::sqrt(0.5 * ((p1 - p2) * (p1 - p2) + (p2 - state.stressTheta) * (p2 - state.stressTheta) +
                         (state.stressTheta - p1) * (state.stressTheta - p1)));
    runner.expectNear(derived.vonMises, vonMises, 1.0e-12, "the von Mises stress");
}

CHECK_CASE("axisymmetric: a grid point at a negative radius is found")
{
    AxisymElementData element = distorted(PlaneShape::Quad4);
    runner.expect(oos::elements::checkAxisymGeometry(element) == oos::elements::PlaneGeometryProblem::None,
                  "a sound element refused");
    element.r[0] = -1.0;
    runner.expect(oos::elements::checkAxisymGeometry(element) == oos::elements::PlaneGeometryProblem::NegativeRadius,
                  "a negative radius accepted");
}
