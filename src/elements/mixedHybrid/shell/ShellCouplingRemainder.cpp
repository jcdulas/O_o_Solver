#include "oos/elements/mixedHybrid/shell/ShellCouplingRemainder.hpp"

#include "ShellElementDetail.hpp"
#include "oos/elements/mixedHybrid/shell/ShellSection.hpp"

namespace oos::elements::mixedHybrid
{

Vector remainderMomentTerm(const ShellReferenceElement& re, const ShellElementDefinition& def,
                           const TemperaturesAt& temperatures)
{
    const std::size_t ns = re.momentCount;
    Vector out(ns, 0.0);
    if (!temperatures)
        return out;
    for (std::size_t q = 0; q < re.points.size(); ++q)
    {
        const PointGeometry g = volumeGeometry(def, re.h1Count, q);
        const std::array<double, 2> t = temperatures(g);
        if (t[0] == 0.0 && t[1] == 0.0)
            continue;
        const SectionPoint sp = sectionAtGeometry(*def.section, def.offset, re.points[q][0], re.points[q][1], g);
        const SectionLaws laws = sectionLaws(sp);
        if (!laws.coupled)
            continue;
        const Voigt3 f = times33(laws.dinvBt, freeStrains(sp, t).first);
        const Matrix sv =
            momentsLocal(re, [&](std::size_t j) { return re.moments[q * ns + j]; }, g, def.mapReferenceConstants);
        const double s = re.weights[q] * g.j;
        for (std::size_t j = 0; j < ns; ++j)
            out[j] += s * (sv(0, j) * f[0] + sv(1, j) * f[1] + sv(2, j) * f[2]);
    }
    return out;
}

Vector remainderCoefficients(const ShellElementMatrices& matrices, std::span<const double> x,
                             const Vector& remainderTerm)
{
    if (matrices.remainderPairing.rows() == 0)
        return {};
    Vector rhs = matrices.remainderPairing * x;
    for (std::size_t j = 0; j < rhs.size() && j < remainderTerm.size(); ++j)
        rhs[j] -= remainderTerm[j];
    return matrices.complianceInverse * rhs;
}

Voigt3 remainderMoment(const SectionLaws& laws, const Voigt3& strain, const Matrix& moments, const Vector& coefficients)
{
    // Bᵀ (e − e0) less its projection
    const Voigt3 full = transposeTimes33(laws.b, strain);
    const Voigt3 projected = shelldetail::times3(moments, coefficients);
    return {full[0] - projected[0], full[1] - projected[1], full[2] - projected[2]};
}

std::vector<Voigt3> remainderMoments(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                     const ShellElementMatrices& matrices, std::span<const double> x,
                                     const TemperaturesAt& temperatures)
{
    if (matrices.remainderPairing.rows() == 0)
        return {};
    const Vector coefficients = remainderCoefficients(matrices, x, remainderMomentTerm(re, def, temperatures));
    const Vector membraneCoefficients = matrices.reggeInterpolation * x;
    std::vector<Voigt3> out;
    out.reserve(re.points.size());
    for (std::size_t q = 0; q < re.points.size(); ++q)
    {
        const PointGeometry g = volumeGeometry(def, re.h1Count, q);
        const SectionPoint sp = sectionAtGeometry(*def.section, def.offset, re.points[q][0], re.points[q][1], g);
        const SectionLaws laws = sectionLaws(sp);
        if (!laws.coupled)
        {
            out.push_back({0.0, 0.0, 0.0});
            continue;
        }
        const Matrix rv = reggeLocal(
            re, [&](std::size_t m) { return re.regge[q * re.reggeCount + m]; }, g, def.mapReferenceConstants);
        const Matrix sv = momentsLocal(
            re, [&](std::size_t j) { return re.moments[q * re.momentCount + j]; }, g, def.mapReferenceConstants);
        Voigt3 e = shelldetail::times3(rv, membraneCoefficients);
        const std::array<double, 2> t = temperatures ? temperatures(g) : std::array<double, 2>{0.0, 0.0};
        if (t[0] != 0.0 || t[1] != 0.0)
        {
            const Voigt3 e0 = freeStrains(sp, t).first;
            for (std::size_t i = 0; i < 3; ++i)
                e[i] -= e0[i];
        }
        out.push_back(remainderMoment(laws, e, sv, coefficients));
    }
    return out;
}

} // namespace oos::elements::mixedHybrid
