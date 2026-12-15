#include "oos/elements/mixedHybrid/line/LineAnalysis.hpp"

#include "oos/elements/mixedHybrid/core/Quadrature.hpp"

#include <utility>

namespace oos::elements::mixedHybrid
{

std::variant<AloneEdge, std::string> aloneEdgeOfLine(const LineElement& line, const LineSection& section,
                                                     const std::array<std::size_t, 2>& edgeGrids,
                                                     const Vec3Of<double>& lowerPoint, const Vec3Of<double>& upperPoint,
                                                     std::size_t degree, std::size_t firstEdgeUnknown)
{
    if (norm3(sub3(upperPoint, lowerPoint)) == 0.0)
        return std::string("its two grids are at the same point");
    // The axes of the functions of the edge: the section axes of its first line, the tangent from the lower grid.
    auto frame = sectionAxes(line, section, unit3(sub3(upperPoint, lowerPoint)), std::nullopt);
    if (const std::string* problem = std::get_if<std::string>(&frame))
        return *problem;
    return AloneEdge::make(edgeGrids, lowerPoint, upperPoint, std::get<SectionAxes>(frame), degree, firstEdgeUnknown);
}

std::variant<LineData, std::string> aloneLineData(const AloneEdge& edge, std::size_t edgeNumber,
                                                  const LineElement& line, const LineSection& section,
                                                  const std::array<std::size_t, 2>& rotationDofs,
                                                  std::size_t pointCount, bool withMass)
{
    const bool forward = edge.grids[0] == line.grids[0];
    std::vector<WeightedLineKinematics> points;
    points.reserve(pointCount);
    for (const LineRulePoint& rulePoint : unitIntervalRule(pointCount))
    {
        LineKinematics kin = edge.kinematics(rulePoint.point, forward);
        // ds = w dλ / (dλ/ds)
        const double ds = rulePoint.weight / kin.fractionRate;
        points.push_back({std::move(kin), ds});
    }
    const std::vector<double> signs(edge.unknownCount(), 1.0);
    // Moments of the degree k of the edge, with the shear flexibility.
    return lineCore(LineSource::alone(edgeNumber, forward), points, edge.unknownCount(), edge.degree, true, line,
                    section, edge.dofs, signs, rotationDofs, withMass);
}

LineKinematics aloneLineKinematics(const AloneEdge& edge, bool forward, double fraction)
{
    return edge.kinematics(forward ? fraction : 1.0 - fraction, forward);
}

std::vector<double> lineFreeStrains(const LineData& data, const LineSection& section,
                                    const LineTemperatureField& temperature)
{
    std::vector<double> out;
    if (!temperature || section.thermalExpansion == 0.0)
        return out;
    out.reserve(data.axisPoints.size());
    for (const Vec3Of<double>& x : data.axisPoints)
        out.push_back(section.thermalExpansion * temperature(x));
    return out;
}

std::variant<LineState, std::string> lineStateOfCase(const LineData& data, const LineKinematics& kinematics,
                                                     const LineElement& line, const LineSection& section,
                                                     std::span<const double> x, const LineTemperatureField& temperature)
{
    const std::vector<double> freeStrains = lineFreeStrains(data, section, temperature);
    Vector freeMoments;
    if (!freeStrains.empty())
        freeMoments = data.thermalMoments(freeStrains);
    const double rise = temperature ? temperature(kinematics.point) : 0.0;
    return lineState(data, kinematics, line, section, x, rise, section.thermalExpansion * rise, freeMoments);
}

double lineStress(const LineSection& section, const LineState& state, double y, double z)
{
    if (state.freeCurvature.isZero())
        return section.youngModulus *
               (state.strains[0] + z * state.strains[4] - y * state.strains[5] - state.freeStrain);
    // With free curvatures the free strain of the point is e0 + z K0_y − y K0_z.
    const double elasticKy = state.strains[4] - state.freeCurvature.y;
    const double elasticKz = state.strains[5] - state.freeCurvature.z;
    return section.youngModulus * (state.strains[0] + z * elasticKy - y * elasticKz - state.freeStrain);
}

Vector lineInertiaLoad(const LineData& data, const Vec3Of<double>& acceleration)
{
    return data.inertia * std::span<const double>(acceleration);
}

Vector lineThermalLoad(const LineData& data, const LineSection& section, const LineTemperatureField& temperature)
{
    const std::vector<double> freeStrains = lineFreeStrains(data, section, temperature);
    if (freeStrains.empty())
        return Vector(data.dofs.size(), 0.0);
    return data.thermalLoad(freeStrains);
}

Vector aloneEdgeTraction(const AloneEdge& edge, bool fromLowerGrid, const EdgeTractionField& traction,
                         std::size_t pointCount)
{
    const std::size_t n = edge.unknownCount();
    const double len = edge.length();
    Vector load(n, 0.0);
    for (const LineRulePoint& rulePoint : unitIntervalRule(pointCount))
    {
        const double s = rulePoint.point;
        // u and θ do not depend on the direction of the line.
        const LineKinematics kin = edge.kinematics(s, true);
        const std::array<double, 6> v = traction(fromLowerGrid ? s : 1.0 - s);
        for (std::size_t col = 0; col < n; ++col)
        {
            double work = 0.0;
            for (std::size_t r = 0; r < 3; ++r)
                work += kin.displacement(r, col) * v[r] + kin.rotation(r, col) * v[3 + r];
            load[col] += rulePoint.weight * len * work;
        }
    }
    return load;
}

namespace
{

// The moment coefficients of a solution (LineData::moments), less their free part.
Vector momentCoefficients(const LineData& data, std::span<const double> x, std::span<const double> freeStrains,
                          std::span<const LineFreeCurvature> freeCurvatures)
{
    Vector coefficients = data.moments * x;
    if (freeStrains.empty() && freeCurvatures.empty())
        return coefficients;
    const Vector thermal =
        data.complianceInverse * std::span<const double>(freeCurvatures.empty()
                                                             ? data.thermalMoments(freeStrains)
                                                             : data.thermalMoments(freeStrains, freeCurvatures));
    for (std::size_t i = 0; i < coefficients.size(); ++i)
        coefficients[i] -= thermal[i];
    return coefficients;
}

// The moment Σ_l Σ_c m_(3 l + c) P_l(2 λ − 1) basis_c, or its derivative along the line with `rate` = dλ/ds.
Vec3Of<double> momentAt(const LineData& data, const Vector& coefficients, double fraction, bool isDerivative,
                        double rate)
{
    Vec3Of<double> moment{};
    for (std::size_t l = 0; l <= data.momentDegree; ++l)
    {
        const auto [value, derivative] = legendreWithDerivative(l, 2.0 * fraction - 1.0);
        const double factor = isDerivative ? 2.0 * rate * derivative : value;
        for (std::size_t c = 0; c < 3; ++c)
            moment = add3(moment, scl3(data.basis[c], coefficients[3 * l + c] * factor));
    }
    return moment;
}

// The weights of the values at `nodes` in the polynomial through them, or in its derivative, at `at`.
std::vector<double> interpolationWeights(const std::vector<double>& nodes, double at, bool isDerivative)
{
    const std::size_t n = nodes.size();
    std::vector<double> weights(n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
    {
        double scale = 1.0;
        for (std::size_t j = 0; j < n; ++j)
            if (j != i)
                scale /= nodes[i] - nodes[j];
        if (!isDerivative)
        {
            for (std::size_t j = 0; j < n; ++j)
                if (j != i)
                    scale *= at - nodes[j];
            weights[i] = scale;
            continue;
        }
        double sum = 0.0;
        for (std::size_t skipped = 0; skipped < n; ++skipped)
        {
            if (skipped == i)
                continue;
            double product = 1.0;
            for (std::size_t j = 0; j < n; ++j)
                if (j != i && j != skipped)
                    product *= at - nodes[j];
            sum += product;
        }
        weights[i] = scale * sum;
    }
    return weights;
}

// Σ_q weights_q · rotation of the edge at point q.
Matrix combinedRotation(const LineData& data, const std::vector<double>& weights)
{
    Matrix result(3, data.dofs.size());
    for (std::size_t q = 0; q < data.axial.size(); ++q)
        result += data.axial[q].rotation * weights[q];
    return result;
}

// The matrix of v → a × v.
Matrix crossMatrix(const Vec3Of<double>& a)
{
    Matrix m(3, 3);
    m(0, 1) = -a[2];
    m(0, 2) = a[1];
    m(1, 0) = a[2];
    m(1, 2) = -a[0];
    m(2, 0) = -a[1];
    m(2, 1) = a[0];
    return m;
}

// Adds the second variation of factor · aᵀ · form · b to k: factor · (Aᵀ form B + Bᵀ formᵀ A).
void addForm(Matrix& k, double factor, const Matrix& a, const Matrix& form, const Matrix& b)
{
    const Matrix half = transposeTimes(a, form * b) * factor;
    k += half;
    k += half.transposed();
}

} // namespace

Matrix lineMomentStiffness(const LineData& data, std::span<const double> x, std::span<const double> freeStrains,
                           std::span<const LineFreeCurvature> freeCurvatures)
{
    const std::size_t n = data.dofs.size();
    Matrix kg(n, n);
    if (data.axial.empty() || data.moments.rows() == 0)
        return kg;
    const Vector coefficients = momentCoefficients(data, x, freeStrains, freeCurvatures);
    const Vector forces = lineAxialForces(data, x, freeStrains, freeCurvatures);
    std::vector<double> fractions; // bounded by the points of the rule
    for (const LineAxialPoint& p : data.axial)
        fractions.push_back(p.fraction);
    for (std::size_t q = 0; q < data.axial.size(); ++q)
    {
        const LineAxialPoint& p = data.axial[q];
        const Vec3Of<double> moment = momentAt(data, coefficients, p.fraction, false, p.fractionRate);
        const Vec3Of<double> shear =
            cross3(p.tangent, momentAt(data, coefficients, p.fraction, true, p.fractionRate));
        const Matrix rotationRate =
            combinedRotation(data, interpolationWeights(fractions, p.fraction, true)) * p.fractionRate;
        // −½ M · (ω × ω') = ½ ω · (M × ω').
        addForm(kg, 0.5 * p.weight, p.rotation, crossMatrix(moment), rotationRate);
        // −½ (ω · F)(ω · t), −(t · u')(F · u').
        Matrix alongShear(1, n);
        Matrix twist(1, n);
        Matrix twistRate(1, n);
        Matrix slope(1, n);
        Matrix stretch(1, n);
        for (std::size_t j = 0; j < n; ++j)
        {
            for (std::size_t r = 0; r < 3; ++r)
            {
                alongShear(0, j) += shear[r] * p.rotation(r, j);
                twist(0, j) += p.tangent[r] * p.rotation(r, j);
                twistRate(0, j) += p.tangent[r] * rotationRate(r, j);
                slope(0, j) += shear[r] * p.transverseRate(r, j);
            }
            stretch(0, j) = p.strainRow[j];
        }
        Matrix one(1, 1);
        one(0, 0) = 1.0;
        addForm(kg, -0.5 * p.weight, alongShear, one, twist);
        addForm(kg, -p.weight, stretch, one, slope);
        const double wagner = forces[q] * (p.polarRatio - dot3(p.centroid, p.centroid)) -
                              2.0 * dot3(p.centroid, cross3(moment, p.tangent));
        addForm(kg, 0.5 * p.weight * wagner, twistRate, one, twistRate);
    }
    // The jumps between the rotation of the edge and that of the grids: ½ ω(B) · (M(B) × Λ_B), ½ Λ_A · (M(A) × ω(A)).
    for (std::size_t end = 0; end < 2; ++end)
    {
        const double fraction = static_cast<double>(end);
        const Matrix edge = combinedRotation(data, interpolationWeights(fractions, fraction, false));
        Matrix grid(3, n);
        for (std::size_t r = 0; r < 3; ++r)
            grid(r, n - 6 + 3 * end + r) = 1.0;
        const Matrix moment = crossMatrix(momentAt(data, coefficients, fraction, false, 0.0));
        addForm(kg, 0.5, end == 0 ? grid : edge, moment, end == 0 ? edge : grid);
    }
    return kg;
}

Vector lineAxialForces(const LineData& data, std::span<const double> x, std::span<const double> freeStrains,
                       std::span<const LineFreeCurvature> freeCurvatures)
{
    if (!freeCurvatures.empty())
    {
        // N = Ā (Γ_x − Γ0) + (D⁻¹ Bᵀ)ᵀ M_s with the free axial strain Γ0 of the edge and the moments less the
        // term of the free strains and curvatures.
        const std::vector<double> edge = data.edgeFreeStrains(freeStrains, freeCurvatures);
        const Vector thermal =
            data.complianceInverse * std::span<const double>(data.thermalMoments(freeStrains, freeCurvatures));
        Vector coefficients = data.moments * x;
        for (std::size_t i = 0; i < coefficients.size(); ++i)
            coefficients[i] -= thermal[i];
        Vector forces(data.axial.size(), 0.0);
        for (std::size_t q = 0; q < data.axial.size(); ++q)
        {
            const LineAxialPoint& p = data.axial[q];
            forces[q] = p.axialStiffness * (dot(p.strainRow, x) - edge[q]) + dot(p.momentRow, coefficients);
        }
        return forces;
    }
    // The moment coefficients less their free part.
    Vector coefficients = data.moments * x;
    if (!freeStrains.empty())
    {
        const Vector thermal = data.complianceInverse * std::span<const double>(data.thermalMoments(freeStrains));
        for (std::size_t i = 0; i < coefficients.size(); ++i)
            coefficients[i] -= thermal[i];
    }
    Vector forces(data.axial.size(), 0.0);
    for (std::size_t q = 0; q < data.axial.size(); ++q)
    {
        const LineAxialPoint& p = data.axial[q];
        const double freeStrain = freeStrains.empty() ? 0.0 : freeStrains[q];
        forces[q] = p.axialStiffness * (dot(p.strainRow, x) - p.freeAxialScale * freeStrain) + dot(p.momentRow, coefficients);
    }
    return forces;
}

Matrix lineGeometricStiffness(const LineData& data, std::span<const double> x, std::span<const double> freeStrains,
                              std::span<const LineFreeCurvature> freeCurvatures)
{
    const Vector forces = lineAxialForces(data, x, freeStrains, freeCurvatures);
    const std::size_t n = data.dofs.size();
    Matrix kg(n, n);
    for (std::size_t q = 0; q < data.axial.size(); ++q)
    {
        const LineAxialPoint& p = data.axial[q];
        kg += transposeTimes(p.transverseRate, p.transverseRate) * (forces[q] * p.weight);
    }
    return kg;
}

Vector aloneLineRigidMotion(const AloneEdge& edge, const Vec3Of<double>& translation, const Vec3Of<double>& rotation)
{
    const std::size_t nx = edge.unknownCount();
    Vector x(nx + 6, 0.0);
    const std::array<Vec3Of<double>, 2> points{edge.lowerPoint, edge.upperPoint};
    for (std::size_t g = 0; g < 2; ++g)
    {
        const Vec3Of<double> u = add3(translation, cross3(rotation, points[g]));
        for (std::size_t c = 0; c < 3; ++c)
            x[3 * g + c] = u[c];
    }
    // θ · t = a_0 P_0 / L: the twist of a rotation ω is ω · t, so a_0 = ω · (X_upper − X_lower).
    x[6 + 3 * (edge.degree - 1)] = dot3(rotation, sub3(edge.upperPoint, edge.lowerPoint));
    for (std::size_t end = 0; end < 2; ++end)
        for (std::size_t c = 0; c < 3; ++c)
            x[nx + 3 * end + c] = rotation[c];
    return x;
}

} // namespace oos::elements::mixedHybrid
