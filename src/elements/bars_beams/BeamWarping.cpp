#include "oos/elements/bars_beams/BeamWarping.hpp"

#include "oos/elements/bars_beams/BeamFlexibility.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace oos::elements
{

namespace
{

// The four stability functions of the class comment.
struct StabilityFunctions
{
    double a = 1.0;
    double b = 1.0;
    double c = 1.0;
    double d = 1.0;
};

// Above this α the functions are written with e^(−α), below it as quotients of their power series in α². The terms of
// the series are all positive, so nothing cancels (φ itself loses every digit for a small α written with cosh and
// sinh).
constexpr double LARGEST_SERIES_ARGUMENT = 20.0;

StabilityFunctions stabilityFunctionsOf(double alpha)
{
    if (alpha > LARGEST_SERIES_ARGUMENT)
    {
        // Numerators and φ multiplied by 2·e^(−α): 2·e^(−α)·cosh α = 1 + t², 2·e^(−α)·sinh α = 1 − t², t = e^(−α).
        const double t = std::exp(-alpha);
        const double cosh = 1.0 + t * t;
        const double sinh = 1.0 - t * t;
        const double phi = 4.0 * t - 2.0 * cosh + alpha * sinh;
        return {alpha * alpha * alpha * sinh / (12.0 * phi), alpha * alpha * (cosh - 2.0 * t) / (6.0 * phi),
                alpha * (alpha * cosh - sinh) / (4.0 * phi), alpha * (sinh - 2.0 * t * alpha) / (2.0 * phi)};
    }
    // Over α⁴: φ = Σ (2m + 2)/(2m + 4)!·α^(2m), α³·sinh α = Σ α^(2m)/(2m + 1)!, α²(cosh α − 1) = Σ α^(2m)/(2m + 2)!,
    // α(α·cosh α − sinh α) = Σ (2m + 2)/(2m + 3)!·α^(2m), α(sinh α − α) = Σ α^(2m)/(2m + 3)!.
    const double square = alpha * alpha;
    double term = 1.0; // α^(2m)/(2m + 1)!
    double phi = 0.0;
    double a = 0.0;
    double b = 0.0;
    double c = 0.0;
    double d = 0.0;
    for (int m = 0;; ++m)
    {
        const double two = 2.0 * m + 2.0;
        a += term;
        b += term / two;
        d += term / (two * (two + 1.0));
        c += term / (two + 1.0);
        phi += term / ((two + 1.0) * (two + 2.0));
        if (term < std::numeric_limits<double>::epsilon() * 0.01 * a)
            break;
        term *= square / (two * (two + 1.0));
    }
    return {a / (12.0 * phi), b / (6.0 * phi), c / (4.0 * phi), d / (2.0 * phi)};
}

// The 2 × 2 block (row, column) of a 4 × 4 matrix, 0 the first point and 1 the second.
base::MatN<2> blockOf(const base::MatN<4>& matrix, std::size_t row, std::size_t column)
{
    base::MatN<2> block;
    for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 2; ++j)
            block(i, j) = matrix(2 * row + i, 2 * column + j);
    return block;
}

void setBlock(base::MatN<4>& matrix, std::size_t row, std::size_t column, const base::MatN<2>& block)
{
    for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 2; ++j)
            matrix(2 * row + i, 2 * column + j) = block(i, j);
}

base::MatN<2> inverseOf(const base::MatN<2>& m)
{
    const double determinant = m(0, 0) * m(1, 1) - m(0, 1) * m(1, 0);
    base::MatN<2> inverse;
    inverse(0, 0) = m(1, 1) / determinant;
    inverse(1, 1) = m(0, 0) / determinant;
    inverse(0, 1) = -m(0, 1) / determinant;
    inverse(1, 0) = -m(1, 0) / determinant;
    return inverse;
}

base::MatN<2> sumOf(const base::MatN<2>& x, const base::MatN<2>& y)
{
    base::MatN<2> sum = x;
    for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 2; ++j)
            sum(i, j) += y(i, j);
    return sum;
}

base::MatN<2> negated(base::MatN<2> x)
{
    for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 2; ++j)
            x(i, j) = -x(i, j);
    return x;
}

} // namespace

base::MatN<4> uniformWarpingStiffness(double saintVenantStiffness, double warpingStiffness, double length)
{
    const double l = length;
    const double alpha = l * std::sqrt(saintVenantStiffness / warpingStiffness);
    const StabilityFunctions f = stabilityFunctionsOf(alpha);
    const double scale = warpingStiffness / (l * l * l);
    const double deflection = 12.0 * f.a;
    const double coupling = 6.0 * l * f.b;
    const double nearTerm = 4.0 * l * l * f.c;
    const double farTerm = 2.0 * l * l * f.d;
    const std::array<std::array<double, 4>, 4> shape{{{deflection, coupling, -deflection, coupling},
                                                      {coupling, nearTerm, -coupling, farTerm},
                                                      {-deflection, -coupling, deflection, -coupling},
                                                      {coupling, farTerm, -coupling, nearTerm}}};
    base::MatN<4> stiffness;
    for (std::size_t i = 0; i < 4; ++i)
        for (std::size_t j = 0; j < 4; ++j)
            stiffness(i, j) = scale * shape[i][j];
    return stiffness;
}

BeamWarpingTorsion::BeamWarpingTorsion(const BeamSection& section, const IsotropicMaterial& material, double length,
                                       const std::array<double, 2>& coefficients)
{
    // The points between the parts: the stations, and those that cut a taper.
    const bool isWarpingUniform = coefficients[0] == coefficients[1];
    std::vector<double> positions{0.0};
    for (std::size_t s = 1; s < section.count; ++s)
    {
        const BeamStation& from = section.stations[s - 1];
        const BeamStation& to = section.stations[s];
        const bool isUniform = isWarpingUniform && from.torsionalConstant == to.torsionalConstant;
        const int parts = isUniform ? 1 : BEAM_TAPER_SUBINTERVALS;
        for (int p = 1; p < parts; ++p)
            positions.push_back(from.position + (to.position - from.position) * p / parts);
        positions.push_back(to.position);
    }
    const auto saintVenantAt = [&](double position)
    { return material.shearModulus * section.at(position).torsionalConstant; };
    const auto warpingAt = [&](double position)
    { return material.youngModulus * ((1.0 - position) * coefficients[0] + position * coefficients[1]); };
    const auto partOf = [&](std::size_t p)
    {
        const double middle = 0.5 * (positions[p] + positions[p + 1]);
        return uniformWarpingStiffness(saintVenantAt(middle), warpingAt(middle),
                                       (positions[p + 1] - positions[p]) * length);
    };

    // The parts one after the other: the stiffness of [0, p + 1] over the values at its two ends from that of [0, p],
    // the values at p eliminated, x_p = −(K_22 + S_11)⁻¹·(K_21·x_0 + S_12·x_{p+1}).
    struct Elimination
    {
        base::MatN<2> fromFirst;
        base::MatN<2> fromNext;
    };
    std::vector<Elimination> eliminations; // of the points 1 ... positions.size() − 2
    m_stiffness = partOf(0);
    for (std::size_t p = 1; p + 1 < positions.size(); ++p)
    {
        const base::MatN<4> part = partOf(p);
        const base::MatN<2> inverse = inverseOf(sumOf(blockOf(m_stiffness, 1, 1), blockOf(part, 0, 0)));
        const base::MatN<2> fromFirst = negated(inverse * blockOf(m_stiffness, 1, 0));
        const base::MatN<2> fromNext = negated(inverse * blockOf(part, 0, 1));
        base::MatN<4> joined;
        setBlock(joined, 0, 0, sumOf(blockOf(m_stiffness, 0, 0), blockOf(m_stiffness, 0, 1) * fromFirst));
        setBlock(joined, 0, 1, blockOf(m_stiffness, 0, 1) * fromNext);
        setBlock(joined, 1, 0, blockOf(part, 1, 0) * fromFirst);
        setBlock(joined, 1, 1, sumOf(blockOf(part, 1, 1), blockOf(part, 1, 0) * fromNext));
        // Made exactly symmetric: the products round (i, j) and (j, i) differently.
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = i + 1; j < 4; ++j)
                joined(i, j) = joined(j, i) = 0.5 * (joined(i, j) + joined(j, i));
        m_stiffness = joined;
        eliminations.push_back({fromFirst, fromNext});
    }

    // The values at each point from those of the ends, from end B back.
    m_nodes.resize(positions.size());
    for (std::size_t p = positions.size(); p-- > 0;)
    {
        Node& node = m_nodes[p];
        node.position = positions[p];
        node.saintVenantStiffness = saintVenantAt(positions[p]);
        for (std::size_t i = 0; i < 2; ++i)
        {
            if (p == 0 || p + 1 == positions.size())
            {
                node.fromEnds(i, (p == 0 ? 0 : 2) + i) = 1.0;
                continue;
            }
            const Elimination& elimination = eliminations[p - 1];
            const base::MatN<2, 4>& next = m_nodes[p + 1].fromEnds;
            for (std::size_t j = 0; j < 4; ++j)
            {
                double value = j < 2 ? elimination.fromFirst(i, j) : 0.0;
                for (std::size_t k = 0; k < 2; ++k)
                    value += elimination.fromNext(i, k) * next(k, j);
                node.fromEnds(i, j) = value;
            }
        }
    }
    // The bimoment: the force on θ' at the first end of each part, and less that at the second end of the last one.
    for (std::size_t p = 0; p + 1 < positions.size(); ++p)
    {
        const base::MatN<4> part = partOf(p);
        for (std::size_t j = 0; j < 4; ++j)
            for (std::size_t k = 0; k < 4; ++k)
            {
                const double value = m_nodes[p + k / 2].fromEnds(k % 2, j);
                m_nodes[p].bimomentFromEnds[j] += part(1, k) * value;
                if (p + 2 == positions.size())
                    m_nodes[p + 1].bimomentFromEnds[j] -= part(3, k) * value;
            }
    }
}

std::array<double, 4> BeamWarpingTorsion::endForces(const std::array<double, 4>& ends) const
{
    return m_stiffness * ends;
}

const BeamWarpingTorsion::Node& BeamWarpingTorsion::nodeAt(double position) const
{
    return *std::min_element(m_nodes.begin(), m_nodes.end(), [&](const Node& x, const Node& y)
                             { return std::abs(x.position - position) < std::abs(y.position - position); });
}

double BeamWarpingTorsion::saintVenantTorque(double position, const std::array<double, 4>& ends) const
{
    const Node& node = nodeAt(position);
    double twistRate = 0.0;
    for (std::size_t j = 0; j < 4; ++j)
        twistRate += node.fromEnds(1, j) * ends[j];
    return node.saintVenantStiffness * twistRate;
}

double BeamWarpingTorsion::bimoment(double position, const std::array<double, 4>& ends) const
{
    const Node& node = nodeAt(position);
    double value = 0.0;
    for (std::size_t j = 0; j < 4; ++j)
        value += node.bimomentFromEnds[j] * ends[j];
    return value;
}

} // namespace oos::elements
