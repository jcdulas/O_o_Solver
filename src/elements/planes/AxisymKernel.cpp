#include "oos/elements/planes/AxisymKernel.hpp"

#include "oos/elements/core/SolidIntegrationRules.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <optional>

namespace oos::elements
{

namespace
{

constexpr double TWO_PI = 2.0 * std::numbers::pi;
// Below this fraction of the extent of the element a radius is on the axis.
constexpr double AXIS_TOLERANCE = 1.0e-9;

// The stiffness rule: that of PlaneShapes, but three points for the three-node triangle, whose hoop strain u_r / r
// varies over the element.
std::vector<QuadraturePoint> stiffnessRule(PlaneShape shape)
{
    return shape == PlaneShape::Tria3 ? planeMassRule(shape) : planeStiffnessRule(shape);
}

double extentOf(const AxisymElementData& element)
{
    const auto [rMin, rMax] = std::minmax_element(element.r.begin(), element.r.end());
    const auto [zMin, zMax] = std::minmax_element(element.z.begin(), element.z.end());
    return std::max(*rMax - *rMin, *zMax - *zMin);
}

double radiusAt(const AxisymElementData& element, const PlaneShapeValues& values)
{
    double r = 0.0;
    for (std::size_t i = 0; i < values.n.size(); ++i)
        r += values.n[i] * element.r[i];
    return r;
}

// D of (σ_r, σ_z, τ_rz, σ_θ) = D (ε_r, ε_z, γ_rz, ε_θ): the isotropic material in three dimensions,
// E/((1 + ν)(1 − 2ν)) [[1 − ν, ν, 0, ν], [ν, 1 − ν, 0, ν], [0, 0, (1 − 2ν)/2, 0], [ν, ν, 0, 1 − ν]].
std::array<std::array<double, 4>, 4> materialMatrix(const AxisymElementData& element)
{
    const double nu = element.poissonRatio;
    const double c = element.youngModulus / ((1.0 + nu) * (1.0 - 2.0 * nu));
    std::array<std::array<double, 4>, 4> d{};
    d[0] = {c * (1.0 - nu), c * nu, 0.0, c * nu};
    d[1] = {c * nu, c * (1.0 - nu), 0.0, c * nu};
    d[2] = {0.0, 0.0, c * 0.5 * (1.0 - 2.0 * nu), 0.0};
    d[3] = {c * nu, c * nu, 0.0, c * (1.0 - nu)};
    return d;
}

// B (4 × 2N) at a point of radius r: ε_r = ∂u_r/∂r, ε_z = ∂u_z/∂z, γ_rz = ∂u_r/∂z + ∂u_z/∂r, ε_θ = u_r / r; on the
// axis ε_θ takes its limit ∂u_r/∂r.
std::vector<double> strainMatrix(const PlaneShapeValues& values, const PlaneJacobianAt& j, double r, bool onAxis)
{
    const std::size_t n = values.n.size();
    const std::size_t columns = 2 * n;
    std::vector<double> b(4 * columns, 0.0);
    for (std::size_t i = 0; i < n; ++i)
    {
        b[0 * columns + 2 * i] = j.dA[i];
        b[1 * columns + 2 * i + 1] = j.dB[i];
        b[2 * columns + 2 * i] = j.dB[i];
        b[2 * columns + 2 * i + 1] = j.dA[i];
        b[3 * columns + 2 * i] = onAxis ? j.dA[i] : values.n[i] / r;
    }
    return b;
}

// The strains (ε_r, ε_z, γ_rz, ε_θ) at a parent point under q.
std::array<double, 4> strainsAt(const AxisymElementData& element, double xi, double eta, const std::vector<double>& q)
{
    const PlaneShapeValues values = planeShapeAt(element.shape, xi, eta);
    const PlaneJacobianAt j = planeJacobianAt(element.r, element.z, values);
    const double r = radiusAt(element, values);
    const bool onAxis = std::abs(r) <= AXIS_TOLERANCE * extentOf(element);
    const std::vector<double> b = strainMatrix(values, j, r, onAxis);
    std::array<double, 4> strains{};
    for (std::size_t row = 0; row < 4; ++row)
        for (std::size_t c = 0; c < q.size(); ++c)
            strains[row] += b[row * q.size() + c] * q[c];
    return strains;
}

// The free strains of a temperature change, in the order of strainsAt: α ΔT on the normal ones.
std::array<double, 4> freeStrains(const AxisymElementData& element, double change)
{
    const double free = element.expansion * change;
    return {free, free, 0.0, free};
}

// The temperature change at a parent point, Σ N_i ΔT_i (0 without changes).
double changeAt(const AxisymElementData& element, const std::vector<double>& changes, double xi, double eta)
{
    if (changes.empty())
        return 0.0;
    const PlaneShapeValues values = planeShapeAt(element.shape, xi, eta);
    double change = 0.0;
    for (std::size_t i = 0; i < changes.size(); ++i)
        change += values.n[i] * changes[i];
    return change;
}

AxisymState stateOf(const AxisymElementData& element, const std::array<double, 4>& strains, double change = 0.0)
{
    const auto d = materialMatrix(element);
    const std::array<double, 4> free = freeStrains(element, change);
    std::array<double, 4> stresses{};
    for (std::size_t row = 0; row < 4; ++row)
        for (std::size_t c = 0; c < 4; ++c)
            stresses[row] += d[row][c] * (strains[c] - free[c]);
    AxisymState state;
    state.strainR = strains[0];
    state.strainZ = strains[1];
    state.shearStrain = strains[2];
    state.strainTheta = strains[3];
    state.stressR = stresses[0];
    state.stressZ = stresses[1];
    state.shearStress = stresses[2];
    state.stressTheta = stresses[3];
    return state;
}

AxisymState weightedSum(const std::array<AxisymState, 4>& states, const std::array<double, 4>& weights)
{
    AxisymState sum;
    for (std::size_t g = 0; g < 4; ++g)
    {
        const double w = weights[g];
        sum.strainR += w * states[g].strainR;
        sum.strainTheta += w * states[g].strainTheta;
        sum.strainZ += w * states[g].strainZ;
        sum.shearStrain += w * states[g].shearStrain;
        sum.stressR += w * states[g].stressR;
        sum.stressTheta += w * states[g].stressTheta;
        sum.stressZ += w * states[g].stressZ;
        sum.shearStress += w * states[g].shearStress;
    }
    return sum;
}

// The three principal values of a state of the r-z plane (σ_r, σ_z, τ_rz, with the tensor shear) and the hoop value.
std::array<double, 3> principalValues(double r, double z, double tensorShear, double hoop)
{
    const double centre = 0.5 * (r + z);
    const double radius = std::hypot(0.5 * (r - z), tensorShear);
    return {centre + radius, centre - radius, hoop};
}

AxisymDerived derivedOf(const std::array<double, 3>& principal, bool isStrain)
{
    const auto [smallest, largest] = std::minmax_element(principal.begin(), principal.end());
    AxisymDerived derived;
    derived.largestPrincipal = std::abs(*largest) >= std::abs(*smallest) ? *largest : *smallest;
    derived.largestShear = isStrain ? *largest - *smallest : 0.5 * (*largest - *smallest);
    return derived;
}

} // namespace

PlaneGeometryProblem checkAxisymGeometry(const AxisymElementData& element)
{
    const double extent = extentOf(element);
    for (const double r : element.r)
        if (r < -AXIS_TOLERANCE * extent)
            return PlaneGeometryProblem::NegativeRadius;
    const double tolerance = 1.0e-10 * extent * extent;
    std::vector<PlanePoint> points;
    for (const QuadraturePoint& point : stiffnessRule(element.shape))
        points.push_back({point.xi, point.eta});
    for (const PlanePoint& corner : planeParentCorners(element.shape))
        points.push_back(corner);
    points.push_back(planeParentCentre(element.shape));
    int sign = 0;
    for (const PlanePoint& point : points)
    {
        const double det = planeJacobianAt(element.r, element.z, planeShapeAt(element.shape, point.xi, point.eta)).det;
        if (!(std::abs(det) > tolerance))
            return PlaneGeometryProblem::ZeroArea;
        const int here = det > 0.0 ? 1 : -1;
        if (sign != 0 && here != sign)
            return PlaneGeometryProblem::Distorted;
        sign = here;
    }
    return PlaneGeometryProblem::None;
}

PlaneMatrix axisymStiffness(const AxisymElementData& element)
{
    const std::size_t columns = 2 * planeNodeCount(element.shape);
    PlaneMatrix k(columns);
    const auto d = materialMatrix(element);
    for (const QuadraturePoint& point : stiffnessRule(element.shape))
    {
        const PlaneShapeValues values = planeShapeAt(element.shape, point.xi, point.eta);
        const PlaneJacobianAt j = planeJacobianAt(element.r, element.z, values);
        const double r = radiusAt(element, values);
        const double factor = TWO_PI * r * std::abs(j.det) * point.weight;
        const std::vector<double> b = strainMatrix(values, j, r, false);
        std::vector<double> db(4 * columns, 0.0);
        for (std::size_t row = 0; row < 4; ++row)
            for (std::size_t m = 0; m < 4; ++m)
                for (std::size_t c = 0; c < columns; ++c)
                    db[row * columns + c] += d[row][m] * b[m * columns + c];
        for (std::size_t row = 0; row < columns; ++row)
            for (std::size_t c = 0; c < columns; ++c)
            {
                double sum = 0.0;
                for (std::size_t m = 0; m < 4; ++m)
                    sum += b[m * columns + row] * db[m * columns + c];
                k(row, c) += factor * sum;
            }
    }
    return k;
}

double axisymTotalMass(const AxisymElementData& element)
{
    double total = 0.0;
    for (const QuadraturePoint& point : planeMassRule(element.shape))
    {
        const PlaneShapeValues values = planeShapeAt(element.shape, point.xi, point.eta);
        const double det = planeJacobianAt(element.r, element.z, values).det;
        total += TWO_PI * element.density * radiusAt(element, values) * std::abs(det) * point.weight;
    }
    return total;
}

PlaneMatrix axisymMass(const AxisymElementData& element, bool lumped)
{
    const std::size_t n = planeNodeCount(element.shape);
    std::vector<double> nodal(n * n, 0.0);
    for (const QuadraturePoint& point : planeMassRule(element.shape))
    {
        const PlaneShapeValues values = planeShapeAt(element.shape, point.xi, point.eta);
        const double det = planeJacobianAt(element.r, element.z, values).det;
        const double factor = TWO_PI * element.density * radiusAt(element, values) * std::abs(det) * point.weight;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                nodal[i * n + j] += factor * values.n[i] * values.n[j];
    }
    if (lumped)
    {
        // HRZ: the diagonal scaled to the total mass.
        double diagonal = 0.0;
        double total = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            diagonal += nodal[i * n + i];
            for (std::size_t j = 0; j < n; ++j)
                total += nodal[i * n + j];
        }
        const double scale = diagonal > 0.0 ? total / diagonal : 0.0;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                nodal[i * n + j] = i == j ? scale * nodal[i * n + j] : 0.0;
    }
    PlaneMatrix mass(2 * n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t k = 0; k < 2; ++k)
                mass(2 * i + k, 2 * j + k) = nodal[i * n + j];
    return mass;
}

std::vector<double> axisymThermalLoads(const AxisymElementData& element, const std::vector<double>& changes)
{
    const std::size_t columns = 2 * planeNodeCount(element.shape);
    std::vector<double> loads(columns, 0.0);
    const auto d = materialMatrix(element);
    for (const QuadraturePoint& point : stiffnessRule(element.shape))
    {
        const PlaneShapeValues values = planeShapeAt(element.shape, point.xi, point.eta);
        const PlaneJacobianAt j = planeJacobianAt(element.r, element.z, values);
        const double r = radiusAt(element, values);
        const double factor = TWO_PI * r * std::abs(j.det) * point.weight;
        const std::vector<double> b = strainMatrix(values, j, r, false);
        const std::array<double, 4> free = freeStrains(element, changeAt(element, changes, point.xi, point.eta));
        for (std::size_t row = 0; row < 4; ++row)
        {
            double stress = 0.0;
            for (std::size_t m = 0; m < 4; ++m)
                stress += d[row][m] * free[m];
            for (std::size_t c = 0; c < columns; ++c)
                loads[c] += factor * b[row * columns + c] * stress;
        }
    }
    return loads;
}

std::vector<double> axisymTractionLoads(const AxisymElementData& element, std::size_t first, std::size_t second,
                                        double tractionA, double tractionB, double angle)
{
    const std::size_t n = planeNodeCount(element.shape);
    const std::size_t corners = planeCornerCount(element.shape);
    // The grid point in the middle of the side: the mid-side nodes follow the corners, that of the side k, k + 1 at
    // corners + k.
    const std::size_t side = second == (first + 1) % corners ? first : second;
    const std::optional<std::size_t> middle = n > corners ? std::optional<std::size_t>(corners + side) : std::nullopt;
    // The side the element lies on: that of the middle of its corners.
    double centreR = 0.0;
    double centreZ = 0.0;
    for (std::size_t c = 0; c < corners; ++c)
    {
        centreR += element.r[c] / static_cast<double>(corners);
        centreZ += element.z[c] / static_cast<double>(corners);
    }
    std::vector<double> loads(2 * n, 0.0);
    const GaussLegendreRule rule = gaussLegendreRule(4); // exact: N_i, t, r and the tangent of degrees 2, 1, 2 and 1
    for (std::size_t g = 0; g < rule.count; ++g)
    {
        const double s = rule.abscissae[g]; // −1 at `first`, 1 at `second`
        std::array<double, 3> values{0.5 * (1.0 - s), 0.5 * (1.0 + s), 0.0};
        std::array<double, 3> slopes{-0.5, 0.5, 0.0};
        const std::array<std::size_t, 3> nodes{first, second, middle.value_or(first)};
        const std::size_t count = middle ? 3 : 2;
        const double traction = values[0] * tractionA + values[1] * tractionB;
        if (middle)
        {
            values = {0.5 * s * (s - 1.0), 0.5 * s * (s + 1.0), 1.0 - s * s};
            slopes = {s - 0.5, s + 0.5, -2.0 * s};
        }
        double r = 0.0;
        double z = 0.0;
        double tangentR = 0.0;
        double tangentZ = 0.0;
        for (std::size_t i = 0; i < count; ++i)
        {
            r += values[i] * element.r[nodes[i]];
            z += values[i] * element.z[nodes[i]];
            tangentR += slopes[i] * element.r[nodes[i]];
            tangentZ += slopes[i] * element.z[nodes[i]];
        }
        // The normal times ds, into the element.
        double normalR = -tangentZ;
        double normalZ = tangentR;
        if (normalR * (centreR - r) + normalZ * (centreZ - z) < 0.0)
        {
            normalR = -normalR;
            normalZ = -normalZ;
        }
        const double forceR = std::cos(angle) * normalR - std::sin(angle) * normalZ;
        const double forceZ = std::sin(angle) * normalR + std::cos(angle) * normalZ;
        const double factor = TWO_PI * r * traction * rule.weights[g];
        for (std::size_t i = 0; i < count; ++i)
        {
            loads[2 * nodes[i]] += factor * values[i] * forceR;
            loads[2 * nodes[i] + 1] += factor * values[i] * forceZ;
        }
    }
    return loads;
}

std::vector<AxisymState> axisymStates(const AxisymElementData& element, const std::vector<double>& q,
                                      const std::vector<double>& changes)
{
    const auto stateAt = [&](const PlanePoint& point)
    {
        return stateOf(element, strainsAt(element, point.xi, point.eta, q),
                       changeAt(element, changes, point.xi, point.eta));
    };
    std::vector<AxisymState> states;
    const PlanePoint centre = planeParentCentre(element.shape);
    states.push_back(stateAt(centre));
    const std::vector<PlanePoint> corners = planeParentCorners(element.shape);
    if (isTriangleShape(element.shape))
    {
        for (const PlanePoint& corner : corners)
            states.push_back(stateAt(corner));
        return states;
    }
    std::array<AxisymState, 4> atPoints{};
    const std::array<PlanePoint, 4> points = gaussPointsByCorner();
    for (std::size_t g = 0; g < 4; ++g)
        atPoints[g] = stateAt(points[g]);
    for (const PlanePoint& corner : corners)
        states.push_back(weightedSum(atPoints, gaussExtrapolationWeights(corner)));
    return states;
}

AxisymDerived axisymStressValues(const AxisymState& state) noexcept
{
    AxisymDerived derived =
        derivedOf(principalValues(state.stressR, state.stressZ, state.shearStress, state.stressTheta), false);
    PlaneState3D asPlane;
    asPlane.stressA = state.stressR;
    asPlane.stressB = state.stressZ;
    asPlane.stressN = state.stressTheta;
    asPlane.shearStress = state.shearStress;
    derived.vonMises = planeVonMisesStress(asPlane);
    return derived;
}

AxisymDerived axisymStrainValues(const AxisymState& state) noexcept
{
    AxisymDerived derived =
        derivedOf(principalValues(state.strainR, state.strainZ, 0.5 * state.shearStrain, state.strainTheta), true);
    PlaneState3D asPlane;
    asPlane.strainA = state.strainR;
    asPlane.strainB = state.strainZ;
    asPlane.strainN = state.strainTheta;
    asPlane.shearStrain = state.shearStrain;
    derived.vonMises = planeVonMisesStrain(asPlane);
    return derived;
}

} // namespace oos::elements
