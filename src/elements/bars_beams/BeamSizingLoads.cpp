#include "BeamSizing.hpp"

namespace oos::elements::beam_sizing
{

// q0 = integral(S^T c s0 dx), f_end = B^T k q0 + [F_total; M_total; 0; 0].
// Load values and geometry stay fixed; only the section compliance and natural stiffness carry derivatives.
std::array<MixedScalar, 12> Kernel::lineEndLoads(std::span<const BeamLineLoad> loads) const
{
    std::array<MixedScalar, 12> result{};
    if (loads.empty())
        return result;
    std::vector<double> breaks;
    breaks.reserve(loads.size() * 2);
    for (const auto& load : loads)
        breaks.insert(breaks.end(), {load.start, load.end});
    const double length = m_beam.geometry.length;
    std::array<MixedScalar, 6> deformation{};
    m_flexibility.visitIntegrationPoints([&](double x, double weight)
    {
        const auto right = loadResultant(loads, x, length, x, true);
        const std::array<double, 6> resultant{right.force[0], right.force[1], right.force[2],
                                             right.moment[0], right.moment[1], right.moment[2]};
        const auto section = complianceAt(x / length);
        std::array<MixedScalar, 6> part{};
        for (std::size_t i = 0; i < part.size(); ++i)
            for (std::size_t j = 0; j < part.size(); ++j)
                part[i] += section(i, j) * resultant[j];
        // S^T maps section strains to the cantilever's end deformation (BeamFlexibility).
        part[2] -= (length - x) * part[4];
        part[1] += (length - x) * part[5];
        for (std::size_t i = 0; i < part.size(); ++i)
            deformation[i] += weight * part[i];
    }, breaks);
    std::array<MixedScalar, 6> force{};
    for (std::size_t i = 0; i < force.size(); ++i)
        for (std::size_t j = 0; j < force.size(); ++j)
            force[i] += m_natural(i, j) * deformation[j];
    const auto b = cantileverDeformation(length);
    for (std::size_t i = 0; i < result.size(); ++i)
        for (std::size_t j = 0; j < force.size(); ++j)
            result[i] += b(j, i) * force[j];
    const auto total = loadResultant(loads, 0.0, length, 0.0, true);
    for (std::size_t i = 0; i < 3; ++i)
    {
        result[i] += total.force[i];
        result[i + 3] += total.moment[i];
    }
    return result;
}

std::array<MixedScalar, 12> Kernel::loads(const FreeStrains& freeStrains,
                                        std::span<const BeamLineLoad> lineLoads, bool lineLoadsOnOffsets) const
{
    const auto raw = lineEndLoads(lineLoads);
    const auto bending = curvatureDisplacements(freeStrains);
    std::array<MixedScalar, 12> applied{};
    std::array<MixedScalar, 12> thermal{};
    for (std::size_t i = 0; i < applied.size(); ++i)
    {
        // C^T condenses applied loads with the same differentiated release map as elastic stiffness.
        for (std::size_t j = 0; j < applied.size(); ++j)
            applied[i] += m_completion(j, i) * raw[j];
        thermal[i] += m_end(i, 6) * freeStrains.axial * m_beam.geometry.length;
        // K_condensed d of the end displacements d of the free curvatures (BeamThermal).
        if (freeStrains.hasCurvatures)
            for (std::size_t j = 0; j < thermal.size(); ++j)
                thermal[i] += m_end(i, j) * bending[j];
    }
    // The line loads where ModelParams OffsetDefinition places them; the thermal loads through the offsets under
    // every definition, as the stiffness (input::THERMAL_LOADS_ON_OFFSETS).
    const auto withOffsets = m_beam.geometry.endTransform();
    const auto ofLineLoads = lineLoadsOnOffsets ? withOffsets : m_beam.geometry.rotationTransform();
    std::array<MixedScalar, 12> result{};
    for (std::size_t i = 0; i < result.size(); ++i)
        for (std::size_t j = 0; j < result.size(); ++j)
            result[i] += ofLineLoads(j, i) * applied[j] + withOffsets(j, i) * thermal[j];
    return result;
}

} // namespace oos::elements::beam_sizing
