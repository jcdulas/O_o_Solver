#include "oos/elements/bars_beams/BeamThermal.hpp"
#include "oos/elements/bars_beams/beam2/Beam2Element.hpp"

#include <variant>

namespace oos::elements
{

void Beam2Element::checkLineLoads(const ElementBatchView& view, std::span<const ElementLineLoad> loads,
                                     base::DiagnosticSink& sink) const
{
    const Columns columns(view);
    checkBeamLineLoads(view, loads, sink, [&](std::int64_t row) { return resolve(view, columns, row); });
    for (const ElementLineLoad& load : loads)
    {
        const Resolution<BeamData> beam = resolve(view, columns, load.elementRow);
        if (!beam || !beam.value->warping)
            continue;
        const auto resolved = resolveLineLoad(load, beam.value->geometry, view.card(), view.elementId(load.elementRow));
        const auto* line = std::get_if<BeamLineLoad>(&resolved);
        if (line != nullptr && line->isMoment && line->direction[0] != 0.0)
            sink.report(elementProblem(view, load.elementRow, problem_code::UNSUPPORTED_FIELD, "warpingPointA",
                                       "a distributed torque on a Beam2 with warping points is not supported: divide "
                                       "the beam and give the torque as moments at its grid points"));
    }
}

// BeamDistributedLoad: the exact fixed-end forces of the beam under the load with their sign changed (BeamFlexibility),
// the pin flags condensed, carried to the displacement systems of GA and GB.
void Beam2Element::computeLineLoads(const ElementBatchView& view, std::span<const ElementLineLoad> loads,
                                       ElementVectorBlock& block) const
{
    const Columns columns(view);
    appendBeamLineLoads(view, loads, block, [&](std::int64_t row) { return resolve(view, columns, row).required(); });
}

void Beam2Element::checkThermalLoads(const ElementBatchView& view, const ElementTemperatures& temperatures,
                                        base::DiagnosticSink& sink) const
{
    const Columns columns(view);
    checkBeamThermalLoads(view, temperatures, sink, [&](std::int64_t row) { return resolve(view, columns, row); });
}

// The load of the free thermal expansion, K·d_T, the pin flags condensed, carried to the displacement systems of GA
// and GB (BeamThermal).
void Beam2Element::computeThermalLoads(const ElementBatchView& view, ElementRange range,
                                          const ElementTemperatures& temperatures, ElementVectorBlock& block) const
{
    const Columns columns(view);
    appendBeamThermalLoads(view, range, temperatures, block,
                           [&](std::int64_t row) { return resolve(view, columns, row).required(); });
}

} // namespace oos::elements
