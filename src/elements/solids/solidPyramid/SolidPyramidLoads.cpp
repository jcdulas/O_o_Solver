#include "oos/elements/solids/solidPyramid/SolidPyramidElement.hpp"

namespace oos::elements
{

// FacePressureLoad on a face of the element: the face from face_nodes, uniform or corner pressures, consistent nodal
// loads along the inward normal (SolidPressure).
void SolidPyramidElement::checkPressureLoads(const ElementBatchView& view, std::span<const ElementPressure> pressures,
                                            base::DiagnosticSink& sink) const
{
    KERNEL.checkPressureLoads(view, pressures, sink);
}

void SolidPyramidElement::computePressureLoads(const ElementBatchView& view, std::span<const ElementPressure> pressures,
                                              ElementVectorBlock& block) const
{
    KERNEL.computePressureLoads(view, pressures, block);
}

// Thermal loads of the grid point temperatures (SolidElementKernel: f = ∫ Bᵀ·D·ε_T dV).
std::optional<PressureSurface> SolidPyramidElement::pressureSurfaceOf(const ElementBatchView& view,
                                                                      const ElementPressure& pressure) const
{
    return KERNEL.pressureSurfaceOf(view, pressure);
}

void SolidPyramidElement::checkThermalLoads(const ElementBatchView& view, const ElementTemperatures& temperatures,
                                           base::DiagnosticSink& sink) const
{
    KERNEL.checkThermalLoads(view, temperatures, sink);
}

void SolidPyramidElement::computeThermalLoads(const ElementBatchView& view, ElementRange range,
                                             const ElementTemperatures& temperatures, ElementVectorBlock& block) const
{
    KERNEL.computeThermalLoads(view, range, temperatures, block);
}

} // namespace oos::elements
