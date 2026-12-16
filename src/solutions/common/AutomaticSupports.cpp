#include "oos/solutions/common/AutomaticSupports.hpp"

#include "oos/base/errors/ErrorMessage.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace oos::solutions
{

void AutomaticSupports::observe(std::int32_t subcase, std::span<const double> applied,
                                std::span<const double> supportForces, std::span<const std::uint8_t> isConstrained,
                                const assembly::SpcSet* spc, std::span<const base::DofIndex> supports)
{
    const auto gSetSize = static_cast<std::size_t>(m_dofMap->gSetSize());
    if (spc == nullptr || applied.size() != gSetSize || supportForces.size() != gSetSize ||
        isConstrained.size() != gSetSize)
        return;
    // The components of the grid points come first in the g set, six by six; scalar points and the unknowns of an
    // element formulation follow.
    const auto isMoment = [&](std::size_t dof)
    { return dof < 6 * static_cast<std::size_t>(m_dofMap->gridCount()) && dof % 6 >= 3; };
    std::vector<base::DofIndex> loaded; // the held components with a force, bounded by the supports
    std::array<double, 2> largest{};    // of the forces, of the moments
    for (std::size_t dof = 0; dof < gSetSize; ++dof)
    {
        double& kind = largest[isMoment(dof) ? 1 : 0];
        kind = std::max({kind, std::abs(applied[dof]), std::abs(supportForces[dof])});
        if (isConstrained[dof] != 0 && supportForces[dof] != 0.0)
            loaded.push_back(static_cast<base::DofIndex>(dof));
    }
    const double leastMoment = ROUNDING_SHARE * largest[0] * m_size;
    std::erase_if(loaded,
                  [&](base::DofIndex dof)
                  {
                      const auto d = static_cast<std::size_t>(dof);
                      const double force = std::abs(supportForces[d]);
                      return force <= NOTICE_SHARE * largest[isMoment(d) ? 1 : 0] ||
                             (isMoment(d) && force <= leastMoment);
                  });
    if (loaded.empty())
        return;
    // Without the supports the model gives: what is left is held by the automatic constraint alone.
    const auto dropGiven = [&](std::span<const base::DofIndex> given)
    {
        std::vector<base::DofIndex> sorted(given.begin(), given.end());
        std::sort(sorted.begin(), sorted.end());
        std::erase_if(loaded,
                      [&](base::DofIndex dof) { return std::binary_search(sorted.begin(), sorted.end(), dof); });
    };
    dropGiven(spc->sbDofs());
    dropGiven(spc->sgDofs());
    dropGiven(supports);
    for (const assembly::DerivedSupportDof& derived : spc->derivedSupports())
        std::erase(loaded, derived.dof);
    if (loaded.empty())
        return;
    ++m_caseCount;
    m_mostComponents = std::max(m_mostComponents, loaded.size());
    for (const base::DofIndex dof : loaded)
    {
        const auto d = static_cast<std::size_t>(dof);
        const double share = std::abs(supportForces[d]) / largest[isMoment(d) ? 1 : 0];
        if (share > m_worst.share)
            m_worst = {share, supportForces[d], dof, subcase};
    }
}

void AutomaticSupports::report(base::DiagnosticSink& sink) const
{
    if (m_caseCount == 0)
        return;
    const assembly::DofLabel label = m_dofMap->labelOf(m_worst.dof);
    const std::string point = std::to_string(m_dofMap->pointIdOf(m_worst.dof));
    const bool isScalar = label.kind == input::PointKind::Scalar;
    base::Diagnostic diagnostic;
    diagnostic.severity = base::Severity::Warning;
    diagnostic.code = "automatic-support-loaded";
    diagnostic.card = isScalar ? "ScalarPoint" : "Node";
    diagnostic.id = m_dofMap->pointIdOf(m_worst.dof);
    diagnostic.field = std::to_string(label.component);
    diagnostic.message = base::concatenate(
        {"the automatic constraint of components without stiffness (Parameter AutoSingularityConstr) takes a force at ",
         std::to_string(m_mostComponents), " components in ", std::to_string(m_caseCount),
         " cases (the largest share: ", base::formatReal(m_worst.force), " at ",
         isScalar ? "scalar point " : "grid point ", point,
         isScalar ? std::string() : ", component " + std::to_string(label.component), ", subcase ",
         std::to_string(m_worst.subcase),
         "): they are held at zero while the model pushes on them, so that the displacements there, and of what "
         "they carry, are not those of the structure. Constrain or connect a component that has no stiffness, or move "
         "its load; for one whose stiffness is small but real (a very slender bar), give a smaller "
         "Parameter;PivotZeroThreshold (1.E-8 by default)"});
    sink.report(std::move(diagnostic));
}

} // namespace oos::solutions
