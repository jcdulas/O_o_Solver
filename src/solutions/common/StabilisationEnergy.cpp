#include "oos/solutions/common/StabilisationEnergy.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/threading/ParallelFor.hpp"
#include "oos/elements/core/ElementFamily.hpp"

#include <algorithm>
#include <cstdio>

namespace oos::solutions
{

namespace
{

// The elements of a batch are taken by ranges of this many rows: one task of the pool, about 25 ms of work for
// ShellQuad4 (6 µs an element), fixed by the work and not by the threads.
constexpr std::int64_t RANGE_ELEMENTS = 4096;

// `share` as a percentage: one decimal below 10 %, none above.
[[nodiscard]] std::string percentOf(double share)
{
    char text[32];
    std::snprintf(text, sizeof text, share < 0.1 ? "%.1f" : "%.0f", 100.0 * share);
    return text;
}

} // namespace

StabilisationEnergy stabilisationEnergyOf(const assembly::ElementSet& set, const assembly::DofMap& dofMap,
                                          std::span<const double> displacements, base::ThreadPool* pool)
{
    StabilisationEnergy result;
    const elements::NodalDisplacements nodal =
        elements::NodalDisplacements::ofGSet(displacements, static_cast<std::size_t>(dofMap.gridCount()),
                                             static_cast<std::size_t>(dofMap.scalarCount()), nullptr);
    std::vector<double> energies; // one value per element of a batch: bounded by the elements of the model
    for (const assembly::AssemblyBatch& batch : set.batches())
    {
        const std::int64_t rows = batch.view.rowCount();
        if (rows == 0)
            continue;
        energies.assign(static_cast<std::size_t>(rows), 0.0);
        const auto computeRange = [&](std::size_t begin, std::size_t end)
        {
            return batch.family->computeStabilisationEnergies(
                batch.view, {static_cast<std::int64_t>(begin), static_cast<std::int64_t>(end)}, nodal,
                std::span<double>(energies.data() + begin, end - begin));
        };
        // The first range tells whether the family has a stabilisation term at all.
        const auto firstEnd = static_cast<std::size_t>(std::min(rows, RANGE_ELEMENTS));
        if (!computeRange(0, firstEnd))
            continue;
        // PERFORMANCE: the ranges of elements computed on the pool, each into its own part of `energies`, then read
        // in element order (the sum and the largest are those of a serial loop: the same bits). On one thread this
        // check was most of a run with many load cases, whatever its outputs.
        // Measured on an assembly of 36 panels of ShellQuad4 (969 624 DOFs, 36 load cases, 12 threads): the recovery
        // stage of the full path from 34.8 s to 8.4 s.
        const auto remaining = static_cast<std::size_t>(rows) - firstEnd;
        base::parallelFor(pool, remaining, static_cast<std::size_t>(RANGE_ELEMENTS),
                          [&](std::size_t begin, std::size_t end)
                          { (void)computeRange(firstEnd + begin, firstEnd + end); });
        for (std::int64_t row = 0; row < rows; ++row)
        {
            const double energy = energies[static_cast<std::size_t>(row)];
            result.total += energy;
            // Kept among the largest: inserted in order, the smallest dropped.
            if (result.largest.size() == STABILISATION_NAMED_ELEMENTS && energy <= result.largest.back().energy)
                continue;
            StabilisationEnergy::Element element{std::string(batch.view.card()), batch.view.elementId(row), energy};
            const auto place =
                std::find_if(result.largest.begin(), result.largest.end(),
                             [&](const StabilisationEnergy::Element& other) { return other.energy < energy; });
            result.largest.insert(place, std::move(element));
            if (result.largest.size() > STABILISATION_NAMED_ELEMENTS)
                result.largest.pop_back();
        }
    }
    return result;
}

void reportStabilisationEnergy(const StabilisationEnergy& energy, double strainEnergy, std::string_view where,
                               base::DiagnosticSink& sink)
{
    if (!(strainEnergy > 0.0) || !(energy.total > STABILISATION_ENERGY_SHARE * strainEnergy))
        return;
    std::string named;
    for (const StabilisationEnergy::Element& element : energy.largest)
    {
        if (!(element.energy > 0.0))
            break;
        named += (named.empty() ? "" : ", ") + element.card + " " + std::to_string(element.id);
    }
    base::Diagnostic diagnostic;
    diagnostic.severity = base::Severity::Warning;
    diagnostic.code = "stabilisation-carries-load";
    diagnostic.card = "Parameter ShellDrillingStiffness";
    diagnostic.field = "ShellDrillingStiffness";
    diagnostic.message = base::concatenate(
        {std::string(where), ": the drilling stabilisation of the shells holds ",
         percentOf(energy.total / strainEnergy), " % of the strain energy (the most in ", named,
         "): a moment about the normal of a shell reaches a single grid point there (a bar or a beam attached to the "
         "shell at one grid point, a rigid element with its rotations on one grid point, a moment load, a support of "
         "that rotation, or shells with an offset that meet at an angle above ShellNormalAngle), where the shells have "
         "only that stabilisation to hold it; the result depends there on "
         "ShellDrillingStiffness and on the size of the elements. Spread the moment over the neighbouring grid points "
         "(a rigid or an interpolation element on several grid points, a line element continued along an edge of "
         "the shell); refine a curved surface whose facets turn by more than ShellNormalAngle"});
    sink.report(std::move(diagnostic));
}

} // namespace oos::solutions
