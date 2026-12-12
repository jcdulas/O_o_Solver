// The checks of the plane element kernel (elements/planes/PlaneKernel): the rigid motions carry no energy, a linear
// displacement field gives its constant state at every place of a distorted element (the patch test of one element,
// with the incompatible modes of the four-node quadrilateral), pure bending is exact on a rectangle of four nodes
// (its incompatible modes) and on the quadratic elements, the mass is that of the element, the plane strain and plane
// stress states have their normal components.

#include "CheckRunner.hpp"
#include "oos/elements/planes/PlaneKernel.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

using oos::elements::BasicPlane;
using oos::elements::PlaneElementData;
using oos::elements::PlaneMatrix;
using oos::elements::PlaneShape;
using oos::elements::PlaneState;
using oos::elements::PlaneState3D;

namespace
{

constexpr double YOUNG = 70000.0;
constexpr double POISSON = 0.3;
constexpr double DENSITY = 2.7e-9;
constexpr double THICKNESS = 2.0;
constexpr double TOLERANCE = 1.0e-9;

const std::array<PlaneShape, 4> SHAPES{PlaneShape::Tria3, PlaneShape::Quad4, PlaneShape::Tria6, PlaneShape::Quad8};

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

// A distorted element of each shape: the corners of a general quadrilateral or triangle, the mid-side nodes at the
// middle of the straight sides.
PlaneElementData distorted(PlaneShape shape, PlaneState state)
{
    PlaneElementData element;
    element.shape = shape;
    element.state = state;
    element.plane = BasicPlane::XZ;
    element.youngModulus = YOUNG;
    element.poissonRatio = POISSON;
    element.density = DENSITY;
    const bool isTriangle = shape == PlaneShape::Tria3 || shape == PlaneShape::Tria6;
    std::vector<double> a = isTriangle ? std::vector<double>{0.3, 9.0, 2.0} : std::vector<double>{0.0, 10.0, 12.0, 1.0};
    std::vector<double> b = isTriangle ? std::vector<double>{0.1, 1.5, 7.0} : std::vector<double>{0.0, 1.0, 6.0, 5.0};
    const std::size_t corners = a.size();
    if (shape == PlaneShape::Tria6 || shape == PlaneShape::Quad8)
        for (std::size_t i = 0; i < corners; ++i)
        {
            const std::size_t j = (i + 1) % corners;
            a.push_back(0.5 * (a[i] + a[j]));
            b.push_back(0.5 * (b[i] + b[j]));
        }
    element.a = a;
    element.b = b;
    element.cornerThickness.assign(corners, THICKNESS);
    return element;
}

std::vector<double> times(const PlaneMatrix& k, const std::vector<double>& q)
{
    std::vector<double> result(k.size, 0.0);
    for (std::size_t r = 0; r < k.size; ++r)
        for (std::size_t c = 0; c < k.size; ++c)
            result[r] += k(r, c) * q[c];
    return result;
}

double largest(const std::vector<double>& values)
{
    double result = 0.0;
    for (const double value : values)
        result = std::fmax(result, std::fabs(value));
    return result;
}

// The nodal values of a displacement field (u_a, u_b) = f(a, b).
template <typename Field>
std::vector<double> nodalField(const PlaneElementData& element, Field field)
{
    std::vector<double> q;
    for (std::size_t i = 0; i < element.a.size(); ++i)
    {
        const std::array<double, 2> u = field(element.a[i], element.b[i]);
        q.push_back(u[0]);
        q.push_back(u[1]);
    }
    return q;
}

} // namespace

CHECK_CASE("planes: the rigid motions of every shape carry no force")
{
    for (const PlaneShape shape : SHAPES)
        for (const PlaneState state : {PlaneState::Stress, PlaneState::Strain})
        {
            const PlaneElementData element = distorted(shape, state);
            const PlaneMatrix k = oos::elements::planeStiffness(element);
            const double scale = largest(k.values);
            const std::vector<std::vector<double>> motions{
                nodalField(element, [](double, double) { return std::array<double, 2>{1.0, 0.0}; }),
                nodalField(element, [](double, double) { return std::array<double, 2>{0.0, 1.0}; }),
                nodalField(element, [](double a, double b) { return std::array<double, 2>{-b, a}; })};
            for (const std::vector<double>& motion : motions)
                runner.expect(largest(times(k, motion)) <= TOLERANCE * scale * 10.0,
                              nameOf(shape) + ": a rigid motion has forces");
            // A stretch is not rigid: it has forces.
            const std::vector<double> stretch =
                nodalField(element, [](double a, double) { return std::array<double, 2>{a, 0.0}; });
            runner.expect(largest(times(k, stretch)) > 1.0e-3 * scale, nameOf(shape) + ": a stretch has no force");
        }
}

CHECK_CASE("planes: a linear field gives its constant state at every place of a distorted element")
{
    const double ea = 1.0e-3;
    const double eb = -4.0e-4;
    const double gab = 6.0e-4;
    for (const PlaneShape shape : SHAPES)
        for (const PlaneState state : {PlaneState::Stress, PlaneState::Strain})
        {
            const PlaneElementData element = distorted(shape, state);
            const std::vector<double> q =
                nodalField(element, [&](double a, double b)
                           { return std::array<double, 2>{ea * a + 0.5 * gab * b, eb * b + 0.5 * gab * a}; });
            const double nu = POISSON;
            double sa = 0.0;
            double sb = 0.0;
            double sn = 0.0;
            double en = 0.0;
            if (state == PlaneState::Stress)
            {
                const double c = YOUNG / (1.0 - nu * nu);
                sa = c * (ea + nu * eb);
                sb = c * (eb + nu * ea);
                en = -nu / (1.0 - nu) * (ea + eb);
            }
            else
            {
                const double c = YOUNG / ((1.0 + nu) * (1.0 - 2.0 * nu));
                sa = c * ((1.0 - nu) * ea + nu * eb);
                sb = c * ((1.0 - nu) * eb + nu * ea);
                sn = nu * (sa + sb);
            }
            const double tau = YOUNG / (2.0 * (1.0 + nu)) * gab;
            const std::vector<PlaneState3D> states = oos::elements::planeStates(element, q);
            const std::size_t places = shape == PlaneShape::Tria3 ? 1 : (shape == PlaneShape::Tria6 ? 4 : 5);
            runner.expect(states.size() == places, nameOf(shape) + ": the number of places");
            for (const PlaneState3D& s : states)
            {
                const std::string what = nameOf(shape) + (state == PlaneState::Stress ? " stress" : " strain");
                runner.expectNear(s.strainA, ea, TOLERANCE, what + ": strain a");
                runner.expectNear(s.strainB, eb, TOLERANCE, what + ": strain b");
                runner.expectNear(s.shearStrain, gab, TOLERANCE, what + ": shear strain");
                runner.expectNear(s.strainN, en, TOLERANCE, what + ": normal strain");
                runner.expectNear(s.stressA, sa, TOLERANCE, what + ": stress a");
                runner.expectNear(s.stressB, sb, TOLERANCE, what + ": stress b");
                runner.expectNear(s.shearStress, tau, TOLERANCE, what + ": shear stress");
                runner.expectNear(s.stressN, sn, TOLERANCE, what + ": normal stress");
            }
        }
}

CHECK_CASE("planes: pure bending is exact on a rectangle of four or eight nodes and on a triangle of six")
{
    // The field of pure bending in plane stress, curvature κ about the normal: u_a = κ a b, u_b = −κ (a² + ν b²)/2
    // (σ_a = E κ b, the other components zero). Its energy over the rectangle [0, L] × [−h, h] is
    // ½ E κ² t L (2h)³/12.
    const double kappa = 1.0e-4;
    const double length = 10.0;
    const double h = 1.5;
    for (const PlaneShape shape : {PlaneShape::Quad4, PlaneShape::Quad8})
    {
        PlaneElementData element;
        element.shape = shape;
        element.state = PlaneState::Stress;
        element.youngModulus = YOUNG;
        element.poissonRatio = POISSON;
        element.a = {0.0, length, length, 0.0};
        element.b = {-h, -h, h, h};
        if (shape == PlaneShape::Quad8)
        {
            element.a.insert(element.a.end(), {0.5 * length, length, 0.5 * length, 0.0});
            element.b.insert(element.b.end(), {-h, 0.0, h, 0.0});
        }
        element.cornerThickness.assign(4, THICKNESS);
        const std::vector<double> q =
            nodalField(element, [&](double a, double b)
                       { return std::array<double, 2>{kappa * a * b, -0.5 * kappa * (a * a + POISSON * b * b)}; });
        const PlaneMatrix k = oos::elements::planeStiffness(element);
        const std::vector<double> f = times(k, q);
        double energy = 0.0;
        for (std::size_t i = 0; i < q.size(); ++i)
            energy += 0.5 * q[i] * f[i];
        const double exact = 0.5 * YOUNG * kappa * kappa * THICKNESS * length * std::pow(2.0 * h, 3) / 12.0;
        runner.expectNear(energy / exact, 1.0, 1.0e-9, nameOf(shape) + ": the bending energy");
        const std::vector<PlaneState3D> states = oos::elements::planeStates(element, q);
        // The corners G1, G2 at b = −h, G3, G4 at b = h.
        const std::array<double, 4> cornerB{-h, -h, h, h};
        runner.expectNear(states[0].stressA, 0.0, 1.0e-9, nameOf(shape) + ": the stress at the centre");
        for (std::size_t c = 0; c < 4; ++c)
        {
            runner.expectNear(states[c + 1].stressA / (YOUNG * kappa * h), cornerB[c] / h, 1.0e-9,
                              nameOf(shape) + ": the bending stress at a corner");
            runner.expectNear(states[c + 1].stressB / (YOUNG * kappa * h), 0.0, 1.0e-9,
                              nameOf(shape) + ": no transverse stress at a corner");
        }
    }
    // The six-node triangle represents the quadratic field exactly: its corner stresses are those of the field.
    PlaneElementData triangle = distorted(PlaneShape::Tria6, PlaneState::Stress);
    const std::vector<double> q =
        nodalField(triangle, [&](double a, double b)
                   { return std::array<double, 2>{kappa * a * b, -0.5 * kappa * (a * a + POISSON * b * b)}; });
    const std::vector<PlaneState3D> states = oos::elements::planeStates(triangle, q);
    for (std::size_t c = 0; c < 3; ++c)
        runner.expectNear(states[c + 1].stressA, YOUNG * kappa * triangle.b[c], 1.0e-9,
                          "tria6: the bending stress at a corner");
}

CHECK_CASE("planes: the mass is that of the element, lumped or consistent")
{
    for (const PlaneShape shape : SHAPES)
    {
        PlaneElementData element = distorted(shape, PlaneState::Stress);
        element.nonStructuralMass = 1.0e-9;
        // The area of the straight-sided corners (the shoelace formula).
        const std::size_t corners = element.cornerThickness.size();
        double area = 0.0;
        for (std::size_t i = 0; i < corners; ++i)
        {
            const std::size_t j = (i + 1) % corners;
            area += 0.5 * (element.a[i] * element.b[j] - element.a[j] * element.b[i]);
        }
        const double added = 2.0e-9;
        const double expected = (DENSITY * THICKNESS + element.nonStructuralMass + added) * std::fabs(area);
        runner.expectNear(oos::elements::planeTotalMass(element, added) / expected, 1.0, 1.0e-12,
                          nameOf(shape) + ": the total mass");
        for (const bool lumped : {false, true})
        {
            const PlaneMatrix m = oos::elements::planeMass(element, added, lumped);
            // The mass of a translation along a: the sum of the terms of the a rows and columns.
            double sum = 0.0;
            for (std::size_t r = 0; r < m.size; r += 2)
                for (std::size_t c = 0; c < m.size; c += 2)
                    sum += m(r, c);
            runner.expectNear(sum / expected, 1.0, 1.0e-12,
                              nameOf(shape) + (lumped ? ": the lumped mass" : ": the consistent mass"));
            if (lumped)
                for (std::size_t r = 0; r < m.size; ++r)
                    runner.expect(m(r, r) > 0.0, nameOf(shape) + ": a lumped mass not positive");
        }
    }
}

CHECK_CASE("planes: the von Mises values of a state")
{
    PlaneState3D state;
    state.stressA = 100.0;
    state.stressB = -40.0;
    state.stressN = 18.0;
    state.shearStress = 25.0;
    const double expected = std::sqrt(0.5 * (140.0 * 140.0 + 58.0 * 58.0 + 82.0 * 82.0) + 3.0 * 625.0);
    runner.expectNear(oos::elements::planeVonMisesStress(state), expected, 1.0e-12, "the von Mises stress");
    // A uniaxial strain ε with its lateral contractions −ν ε: (2/3)(1 + ν) ε.
    state.strainA = 1.0e-3;
    state.strainB = -POISSON * 1.0e-3;
    state.strainN = -POISSON * 1.0e-3;
    state.shearStrain = 0.0;
    runner.expectNear(oos::elements::planeVonMisesStrain(state) / ((2.0 / 3.0) * (1.0 + POISSON) * 1.0e-3), 1.0,
                      1.0e-12, "the von Mises strain");
}

CHECK_CASE("planes: a degenerate or turned element is found")
{
    PlaneElementData element = distorted(PlaneShape::Quad4, PlaneState::Stress);
    runner.expect(oos::elements::checkPlaneGeometry(element) == oos::elements::PlaneGeometryProblem::None,
                  "a sound quadrilateral refused");
    element.a = {0.0, 10.0, 2.0, 1.0};
    element.b = {0.0, 0.0, 1.0, 8.0}; // G3 inside the triangle G1 G2 G4: re-entrant
    runner.expect(oos::elements::checkPlaneGeometry(element) != oos::elements::PlaneGeometryProblem::None,
                  "a re-entrant quadrilateral accepted");
    element.a = {0.0, 1.0, 2.0, 3.0};
    element.b = {0.0, 0.0, 0.0, 0.0};
    runner.expect(oos::elements::checkPlaneGeometry(element) == oos::elements::PlaneGeometryProblem::ZeroArea,
                  "a flat quadrilateral accepted");
}
