#include "oos/aero/outputs/HingeMoments.hpp"

namespace oos::aero
{

HingeMoments::HingeMoments(const AeroBoxes& boxes, const TrimVariables& variables, const ForceWeighting* weighting)
    : m_boxes(&boxes), m_weighting(weighting != nullptr && !weighting->isIdentity() ? weighting : nullptr)
{
    for (const TrimVariables::ControlSurface& source : variables.controlSurfaces())
    {
        Surface surface;
        surface.label = source.label;
        surface.referenceProduct = source.referenceChord * source.referenceArea;
        surface.boxes = source.boxes;
        // Each box about the hinge line of its component.
        for (std::size_t position = 0; position < source.boxes.size(); ++position)
        {
            const std::size_t j = source.boxes[position];
            surface.factors.push_back(boxes[j].area *
                                      base::dot(base::cross(boxes[j].forcePoint - source.hingeOriginAt(position),
                                                            boxes[j].normal),
                                                source.hingeAt(position)));
            surface.centerFactors.push_back(
                base::dot(base::cross(boxes[j].center - source.hingeOriginAt(position), boxes[j].normal),
                          source.hingeAt(position)));
            surface.momentFactors.push_back(
                base::dot(ForceWeighting::momentVectorOf(boxes[j]), source.hingeAt(position)));
        }
        m_surfaces.push_back(std::move(surface));
    }
}

std::vector<double> HingeMoments::momentsOf(std::span<const double> pressures, double dynamicPressure) const
{
    std::vector<double> moments;
    moments.reserve(m_surfaces.size());
    if (m_weighting != nullptr)
    {
        // The weighted loads at the centers of the boxes, for the forces q·Δcp·A of all of them (a weighting may give
        // a box a part of the force of another).
        std::vector<double> forces(m_boxes->size(), 0.0); // bounded by the boxes
        for (std::size_t j = 0; j < forces.size(); ++j)
            forces[j] = dynamicPressure * pressures[j] * (*m_boxes)[j].area;
        return momentsOf(m_weighting->centerLoadsOf(forces));
    }
    for (const Surface& surface : m_surfaces)
    {
        double moment = 0.0;
        for (std::size_t k = 0; k < surface.boxes.size(); ++k)
            moment += surface.factors[k] * pressures[surface.boxes[k]];
        moments.push_back(dynamicPressure * moment);
    }
    return moments;
}

std::vector<double> HingeMoments::momentsOf(const CenterLoads& loads) const
{
    std::vector<double> moments;
    moments.reserve(m_surfaces.size());
    for (const Surface& surface : m_surfaces)
    {
        double moment = 0.0;
        for (std::size_t k = 0; k < surface.boxes.size(); ++k)
            moment += surface.centerFactors[k] * loads.forces[surface.boxes[k]] +
                      surface.momentFactors[k] * loads.moments[surface.boxes[k]];
        moments.push_back(moment);
    }
    return moments;
}

std::vector<double> HingeMoments::coefficientsOf(std::span<const double> pressures) const
{
    std::vector<double> coefficients = momentsOf(pressures, 1.0);
    for (std::size_t s = 0; s < m_surfaces.size(); ++s)
        coefficients[s] /= m_surfaces[s].referenceProduct;
    return coefficients;
}

std::vector<double> HingeMoments::coefficientsOf(const CenterLoads& loads) const
{
    std::vector<double> coefficients = momentsOf(loads);
    for (std::size_t s = 0; s < m_surfaces.size(); ++s)
        coefficients[s] /= m_surfaces[s].referenceProduct;
    return coefficients;
}

} // namespace oos::aero
