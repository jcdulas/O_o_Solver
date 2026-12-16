#include "oos/elements/planes/PlaneKernel.hpp"

#include "oos/base/math/MatN.hpp"
#include "oos/elements/core/IntegrationRules.hpp"
#include "oos/elements/core/MatrixKernels.hpp"

#include <algorithm>
#include <cmath>

namespace oos::elements
{

namespace
{

// The shapes, rules and Jacobian of PlaneShapes.hpp, read on the grid points of an element.
PlaneShapeValues shapeAt(PlaneShape shape, double xi, double eta)
{
    return planeShapeAt(shape, xi, eta);
}

std::vector<QuadraturePoint> stiffnessRule(PlaneShape shape)
{
    return planeStiffnessRule(shape);
}

std::vector<QuadraturePoint> massRule(PlaneShape shape)
{
    return planeMassRule(shape);
}

std::vector<PlanePoint> parentCorners(PlaneShape shape)
{
    return planeParentCorners(shape);
}

PlanePoint parentCentre(PlaneShape shape)
{
    return planeParentCentre(shape);
}

PlaneJacobianAt jacobianAt(const PlaneElementData& element, const PlaneShapeValues& values)
{
    return planeJacobianAt(element.a, element.b, values);
}

double thicknessAt(const PlaneElementData& element, double xi, double eta)
{
    const PlaneShapeValues corners = planeCornerShapeAt(element.shape, xi, eta);
    double t = 0.0;
    for (std::size_t i = 0; i < corners.n.size(); ++i)
        t += corners.n[i] * element.cornerThickness[i];
    return t;
}

// The in-plane material matrix D of (σ_a, σ_b, τ_ab) = D (ε_a, ε_b, γ_ab): plane stress E/(1 − ν²) [[1, ν, 0],
// [ν, 1, 0], [0, 0, (1 − ν)/2]], plane strain E/((1 + ν)(1 − 2ν)) [[1 − ν, ν, 0], [ν, 1 − ν, 0], [0, 0, (1 − 2ν)/2]].
base::Mat3 materialMatrix(const PlaneElementData& element)
{
    const double e = element.youngModulus;
    const double nu = element.poissonRatio;
    base::Mat3 d;
    if (element.state == PlaneState::Stress)
    {
        const double c = e / (1.0 - nu * nu);
        d(0, 0) = c;
        d(0, 1) = c * nu;
        d(1, 0) = c * nu;
        d(1, 1) = c;
        d(2, 2) = c * 0.5 * (1.0 - nu);
    }
    else
    {
        const double c = e / ((1.0 + nu) * (1.0 - 2.0 * nu));
        d(0, 0) = c * (1.0 - nu);
        d(0, 1) = c * nu;
        d(1, 0) = c * nu;
        d(1, 1) = c * (1.0 - nu);
        d(2, 2) = c * 0.5 * (1.0 - 2.0 * nu);
    }
    return d;
}

// The strain-displacement rows of the grid points: B (3 × 2N), row-major.
std::vector<double> compatibleB(const PlaneJacobianAt& j)
{
    const std::size_t n = j.dA.size();
    std::vector<double> b(3 * 2 * n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
    {
        b[0 * 2 * n + 2 * i] = j.dA[i];
        b[1 * 2 * n + 2 * i + 1] = j.dB[i];
        b[2 * 2 * n + 2 * i] = j.dB[i];
        b[2 * 2 * n + 2 * i + 1] = j.dA[i];
    }
    return b;
}

// The incompatible modes of the PlaneQuad4: P1 = 1 − ξ², P2 = 1 − η² on both directions, parameters (α1a, α1b, α2a,
// α2b); their physical derivatives through the Jacobian of the centre J0, scaled by det J0 / det J (QM6).
base::MatN<3, 4> incompatibleB(const PlaneJacobianAt& centre, double detAtPoint, double xi, double eta)
{
    const double scale = centre.det / detAtPoint;
    // Parent derivatives: ∂P1/∂ξ = −2ξ, ∂P1/∂η = 0; ∂P2/∂ξ = 0, ∂P2/∂η = −2η.
    const std::array<double, 2> dXi{-2.0 * xi, 0.0};
    const std::array<double, 2> dEta{0.0, -2.0 * eta};
    base::MatN<3, 4> b;
    for (std::size_t m = 0; m < 2; ++m)
    {
        const double dA = scale * (centre.j11 * dXi[m] - centre.j01 * dEta[m]) / centre.det;
        const double dB = scale * (-centre.j10 * dXi[m] + centre.j00 * dEta[m]) / centre.det;
        b(0, 2 * m) = dA;
        b(1, 2 * m + 1) = dB;
        b(2, 2 * m) = dB;
        b(2, 2 * m + 1) = dA;
    }
    return b;
}

// The condensation of the incompatible modes of a PlaneQuad4: K_uα (8 × 4) and K_αα⁻¹ (4 × 4).
struct IncompatibleModes
{
    base::MatN<8, 4> kua;
    base::MatN<4, 4> kaaInverse;
};

PlaneJacobianAt centreJacobian(const PlaneElementData& element)
{
    const PlanePoint centre = parentCentre(element.shape);
    return jacobianAt(element, shapeAt(element.shape, centre.xi, centre.eta));
}

// The temperature change at a parent point, Σ N_i ΔT_i (0 without changes).
double changeAt(const PlaneElementData& element, const std::vector<double>& changes, double xi, double eta)
{
    if (changes.empty())
        return 0.0;
    const PlaneShapeValues values = shapeAt(element.shape, xi, eta);
    double change = 0.0;
    for (std::size_t i = 0; i < changes.size(); ++i)
        change += values.n[i] * changes[i];
    return change;
}

// The free strain ε₀ of a temperature change along both in-plane axes: α ΔT, or (1 + ν) α ΔT with the normal strain
// held (plane strain).
double freeStrain(const PlaneElementData& element, double change)
{
    return (element.state == PlaneState::Strain ? 1.0 + element.poissonRatio : 1.0) * element.expansion * change;
}

// K_uu, and for the PlaneQuad4 K_uα and K_αα, integrated on the stiffness rule; with temperature changes the loads
// f_u = ∫ Bᵀ D ε₀ t dA and f_α of the modes.
struct StiffnessParts
{
    PlaneMatrix kuu;
    IncompatibleModes modes;
    bool hasModes = false;
    std::vector<double> thermal;
    std::array<double, 4> thermalOfModes{};
};

StiffnessParts stiffnessParts(const PlaneElementData& element, const std::vector<double>& changes = {})
{
    const std::size_t n = planeNodeCount(element.shape);
    StiffnessParts parts{
        PlaneMatrix(2 * n), {}, element.shape == PlaneShape::Quad4, std::vector<double>(2 * n, 0.0), {}};
    const base::Mat3 d = materialMatrix(element);
    const PlaneJacobianAt centre = centreJacobian(element);
    base::MatN<4, 4> kaa;
    for (const QuadraturePoint& point : stiffnessRule(element.shape))
    {
        const PlaneJacobianAt j = jacobianAt(element, shapeAt(element.shape, point.xi, point.eta));
        const double factor = thicknessAt(element, point.xi, point.eta) * std::abs(j.det) * point.weight;
        const std::vector<double> b = compatibleB(j);
        // DB (3 × 2N).
        std::vector<double> db(3 * 2 * n, 0.0);
        for (std::size_t r = 0; r < 3; ++r)
            for (std::size_t k = 0; k < 3; ++k)
                for (std::size_t c = 0; c < 2 * n; ++c)
                    db[r * 2 * n + c] += d(r, k) * b[k * 2 * n + c];
        for (std::size_t r = 0; r < 2 * n; ++r)
            for (std::size_t c = 0; c < 2 * n; ++c)
            {
                double sum = 0.0;
                for (std::size_t k = 0; k < 3; ++k)
                    sum += b[k * 2 * n + r] * db[k * 2 * n + c];
                parts.kuu(r, c) += factor * sum;
            }
        // D ε₀: the same stress along both axes.
        const double free = freeStrain(element, changeAt(element, changes, point.xi, point.eta));
        const std::array<double, 2> thermalStress{(d(0, 0) + d(0, 1)) * free, (d(1, 0) + d(1, 1)) * free};
        for (std::size_t c = 0; c < 2 * n; ++c)
            parts.thermal[c] += factor * (b[c] * thermalStress[0] + b[2 * n + c] * thermalStress[1]);
        if (!parts.hasModes)
            continue;
        const base::MatN<3, 4> ba = incompatibleB(centre, j.det, point.xi, point.eta);
        for (std::size_t c = 0; c < 4; ++c)
            parts.thermalOfModes[c] += factor * (ba(0, c) * thermalStress[0] + ba(1, c) * thermalStress[1]);
        for (std::size_t r = 0; r < 2 * n; ++r)
            for (std::size_t c = 0; c < 4; ++c)
            {
                double sum = 0.0;
                for (std::size_t k = 0; k < 3; ++k)
                    for (std::size_t m = 0; m < 3; ++m)
                        sum += b[k * 2 * n + r] * d(k, m) * ba(m, c);
                parts.modes.kua(r, c) += factor * sum;
            }
        for (std::size_t r = 0; r < 4; ++r)
            for (std::size_t c = 0; c < 4; ++c)
            {
                double sum = 0.0;
                for (std::size_t k = 0; k < 3; ++k)
                    for (std::size_t m = 0; m < 3; ++m)
                        sum += ba(k, r) * d(k, m) * ba(m, c);
                kaa(r, c) += factor * sum;
            }
    }
    if (parts.hasModes)
        parts.modes.kaaInverse = inverted(kaa);
    return parts;
}

// The strains (ε_a, ε_b, γ_ab) at a point under the displacements q, with the incompatible modes α of a PlaneQuad4.
std::array<double, 3> strainsAt(const PlaneElementData& element, const PlaneJacobianAt& centre, double xi, double eta,
                                const std::vector<double>& q, const std::array<double, 4>& alpha, bool hasModes)
{
    const PlaneJacobianAt j = jacobianAt(element, shapeAt(element.shape, xi, eta));
    const std::vector<double> b = compatibleB(j);
    const std::size_t columns = q.size();
    std::array<double, 3> strains{};
    for (std::size_t r = 0; r < 3; ++r)
        for (std::size_t c = 0; c < columns; ++c)
            strains[r] += b[r * columns + c] * q[c];
    if (hasModes)
    {
        const base::MatN<3, 4> ba = incompatibleB(centre, j.det, xi, eta);
        for (std::size_t r = 0; r < 3; ++r)
            for (std::size_t c = 0; c < 4; ++c)
                strains[r] += ba(r, c) * alpha[c];
    }
    return strains;
}

// The whole state from the in-plane strains: σ = D ε, and the normal component of the state (σ_n = ν (σ_a + σ_b) in
// plane strain; ε_n = −ν/(1 − ν) (ε_a + ε_b) in plane stress), under a temperature change: σ = D (ε − ε₀), with
// σ_n = ν (σ_a + σ_b) − E α ΔT and ε_n = α ΔT − ν/E (σ_a + σ_b).
PlaneState3D stateOf(const PlaneElementData& element, const base::Mat3& d, const std::array<double, 3>& strains,
                     double change = 0.0)
{
    const double free = freeStrain(element, change);
    const std::array<double, 2> elastic{strains[0] - free, strains[1] - free};
    PlaneState3D state;
    state.strainA = strains[0];
    state.strainB = strains[1];
    state.shearStrain = strains[2];
    state.stressA = d(0, 0) * elastic[0] + d(0, 1) * elastic[1];
    state.stressB = d(1, 0) * elastic[0] + d(1, 1) * elastic[1];
    state.shearStress = d(2, 2) * strains[2];
    const double nu = element.poissonRatio;
    if (element.state == PlaneState::Strain)
        state.stressN = nu * (state.stressA + state.stressB) - element.youngModulus * element.expansion * change;
    else
        state.strainN = element.expansion * change - nu / (1.0 - nu) * (elastic[0] + elastic[1]);
    return state;
}

// The state at a corner of a quadrilateral, extrapolated bilinearly from the states of the four Gauss points (the
// bilinear function through them, evaluated at the corner: Hinton & Campbell 1974).
PlaneState3D extrapolated(const std::array<PlaneState3D, 4>& atPoints, const PlanePoint& corner)
{
    const std::array<double, 4> weights = gaussExtrapolationWeights(corner);
    PlaneState3D state;
    for (std::size_t g = 0; g < 4; ++g)
    {
        const double w = weights[g];
        state.strainA += w * atPoints[g].strainA;
        state.strainB += w * atPoints[g].strainB;
        state.shearStrain += w * atPoints[g].shearStrain;
        state.strainN += w * atPoints[g].strainN;
        state.stressA += w * atPoints[g].stressA;
        state.stressB += w * atPoints[g].stressB;
        state.shearStress += w * atPoints[g].shearStress;
        state.stressN += w * atPoints[g].stressN;
    }
    return state;
}

} // namespace

PlaneGeometryProblem checkPlaneGeometry(const PlaneElementData& element)
{
    // The scale of an area: the square of the largest extent of the grid points.
    const auto [aMin, aMax] = std::minmax_element(element.a.begin(), element.a.end());
    const auto [bMin, bMax] = std::minmax_element(element.b.begin(), element.b.end());
    const double extent = std::max(*aMax - *aMin, *bMax - *bMin);
    const double tolerance = 1.0e-10 * extent * extent;
    std::vector<PlanePoint> points;
    for (const QuadraturePoint& point : stiffnessRule(element.shape))
        points.push_back({point.xi, point.eta});
    for (const PlanePoint& corner : parentCorners(element.shape))
        points.push_back(corner);
    points.push_back(parentCentre(element.shape));
    int sign = 0;
    for (const PlanePoint& point : points)
    {
        const double det = jacobianAt(element, shapeAt(element.shape, point.xi, point.eta)).det;
        if (!(std::abs(det) > tolerance))
            return PlaneGeometryProblem::ZeroArea;
        const int here = det > 0.0 ? 1 : -1;
        if (sign != 0 && here != sign)
            return PlaneGeometryProblem::Distorted;
        sign = here;
    }
    return PlaneGeometryProblem::None;
}

PlaneMatrix planeStiffness(const PlaneElementData& element)
{
    StiffnessParts parts = stiffnessParts(element);
    if (!parts.hasModes)
        return parts.kuu;
    // K = K_uu − K_uα K_αα⁻¹ K_αu.
    const std::size_t size = parts.kuu.size;
    for (std::size_t r = 0; r < size; ++r)
        for (std::size_t c = 0; c < size; ++c)
        {
            double sum = 0.0;
            for (std::size_t k = 0; k < 4; ++k)
                for (std::size_t m = 0; m < 4; ++m)
                    sum += parts.modes.kua(r, k) * parts.modes.kaaInverse(k, m) * parts.modes.kua(c, m);
            parts.kuu(r, c) -= sum;
        }
    return parts.kuu;
}

double planeTotalMass(const PlaneElementData& element, double addedNonStructuralMass)
{
    double total = 0.0;
    for (const QuadraturePoint& point : massRule(element.shape))
    {
        const double det = jacobianAt(element, shapeAt(element.shape, point.xi, point.eta)).det;
        const double perArea = element.density * thicknessAt(element, point.xi, point.eta) + element.nonStructuralMass +
                               addedNonStructuralMass;
        total += perArea * std::abs(det) * point.weight;
    }
    return total;
}

PlaneMatrix planeMass(const PlaneElementData& element, double addedNonStructuralMass, bool lumped)
{
    const std::size_t n = planeNodeCount(element.shape);
    std::vector<double> nodal(n * n, 0.0); // ∫ m N_i N_j dA, m the mass per unit area
    for (const QuadraturePoint& point : massRule(element.shape))
    {
        const PlaneShapeValues values = shapeAt(element.shape, point.xi, point.eta);
        const double det = jacobianAt(element, values).det;
        const double perArea = element.density * thicknessAt(element, point.xi, point.eta) + element.nonStructuralMass +
                               addedNonStructuralMass;
        const double factor = perArea * std::abs(det) * point.weight;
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
        std::vector<double> lumpedNodal(n * n, 0.0);
        for (std::size_t i = 0; i < n; ++i)
            lumpedNodal[i * n + i] = scale * nodal[i * n + i];
        nodal = lumpedNodal;
    }
    PlaneMatrix mass(2 * n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t k = 0; k < 2; ++k)
                mass(2 * i + k, 2 * j + k) = nodal[i * n + j];
    return mass;
}

std::vector<double> planeThermalLoads(const PlaneElementData& element, const std::vector<double>& changes)
{
    StiffnessParts parts = stiffnessParts(element, changes);
    if (parts.hasModes)
        for (std::size_t r = 0; r < parts.thermal.size(); ++r)
            for (std::size_t k = 0; k < 4; ++k)
                for (std::size_t m = 0; m < 4; ++m)
                    parts.thermal[r] -= parts.modes.kua(r, k) * parts.modes.kaaInverse(k, m) * parts.thermalOfModes[m];
    return parts.thermal;
}

std::vector<PlaneState3D> planeStates(const PlaneElementData& element, const std::vector<double>& q,
                                      const std::vector<double>& changes)
{
    const base::Mat3 d = materialMatrix(element);
    const PlaneJacobianAt centre = centreJacobian(element);
    std::array<double, 4> alpha{};
    const bool hasModes = element.shape == PlaneShape::Quad4;
    if (hasModes)
    {
        // α = −K_αα⁻¹ (K_αu q − f_α).
        const StiffnessParts parts = stiffnessParts(element, changes);
        std::array<double, 4> kaq{};
        for (std::size_t k = 0; k < 4; ++k)
            kaq[k] = -parts.thermalOfModes[k];
        for (std::size_t k = 0; k < 4; ++k)
            for (std::size_t c = 0; c < q.size(); ++c)
                kaq[k] += parts.modes.kua(c, k) * q[c];
        for (std::size_t r = 0; r < 4; ++r)
            for (std::size_t k = 0; k < 4; ++k)
                alpha[r] -= parts.modes.kaaInverse(r, k) * kaq[k];
    }
    std::vector<PlaneState3D> states;
    const PlanePoint centrePoint = parentCentre(element.shape);
    states.push_back(stateOf(element, d,
                             strainsAt(element, centre, centrePoint.xi, centrePoint.eta, q, alpha, hasModes),
                             changeAt(element, changes, centrePoint.xi, centrePoint.eta)));
    if (element.shape == PlaneShape::Tria3)
        return states;
    const std::vector<PlanePoint> corners = parentCorners(element.shape);
    if (element.shape == PlaneShape::Tria6)
    {
        for (const PlanePoint& corner : corners)
            states.push_back(stateOf(element, d, strainsAt(element, centre, corner.xi, corner.eta, q, alpha, false),
                                     changeAt(element, changes, corner.xi, corner.eta)));
        return states;
    }
    std::array<PlaneState3D, 4> atPoints{};
    const std::array<PlanePoint, 4> points = gaussPointsByCorner();
    for (std::size_t g = 0; g < 4; ++g)
        atPoints[g] = stateOf(element, d, strainsAt(element, centre, points[g].xi, points[g].eta, q, alpha, hasModes),
                              changeAt(element, changes, points[g].xi, points[g].eta));
    for (const PlanePoint& corner : corners)
        states.push_back(extrapolated(atPoints, corner));
    return states;
}

double planeVonMisesStress(const PlaneState3D& state) noexcept
{
    const double ab = state.stressA - state.stressB;
    const double bn = state.stressB - state.stressN;
    const double na = state.stressN - state.stressA;
    return std::sqrt(0.5 * (ab * ab + bn * bn + na * na) + 3.0 * state.shearStress * state.shearStress);
}

double planeVonMisesStrain(const PlaneState3D& state) noexcept
{
    const double ab = state.strainA - state.strainB;
    const double bn = state.strainB - state.strainN;
    const double na = state.strainN - state.strainA;
    return std::sqrt(2.0) / 3.0 * std::sqrt(ab * ab + bn * bn + na * na + 1.5 * state.shearStrain * state.shearStrain);
}

} // namespace oos::elements
