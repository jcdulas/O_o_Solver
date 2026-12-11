#include "oos/aero/trim/ForceWeighting.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace oos::aero
{

namespace
{

const base::Vec3 FLOW{1.0, 0.0, 0.0};

// The flow in the plane of a box, of length 1.
base::Vec3 flowInPlaneOf(const AeroBox& box)
{
    return base::normalized(FLOW - base::dot(FLOW, box.normal) * box.normal);
}

} // namespace

std::vector<WeightTerm> weightedMap(std::span<const WeightTerm> weighting, std::span<const WeightTerm> map)
{
    // The terms of W by column.
    std::size_t columns = 0;
    for (const WeightTerm& term : weighting)
        columns = std::max(columns, term.column + 1);
    std::vector<std::vector<WeightTerm>> byColumn(columns); // bounded by the k set
    for (const WeightTerm& term : weighting)
        byColumn[term.column].push_back(term);
    std::vector<WeightTerm> product;
    for (const WeightTerm& term : map)
    {
        if (term.row >= columns)
            continue;
        for (const WeightTerm& weight : byColumn[term.row])
            product.push_back({weight.row, term.column, weight.value * term.value});
    }
    if (product.empty())
        product.push_back({0, 0, 0.0}); // no load at all: a ForceWeighting without terms would be the identity
    return product;
}

ForceWeighting::ForceWeighting(const AeroBoxes& boxes, std::vector<WeightTerm> terms)
    : m_boxes(&boxes), m_terms(std::move(terms))
{
    const std::size_t size = 2 * boxes.size();
    for (const WeightTerm& term : m_terms)
        if (term.row >= size || term.column >= size)
            throw std::invalid_argument("ForceWeighting: a term of the weighting matrix is beyond the k set of the "
                                        "boxes (two rows a box)");
}

double ForceWeighting::armOf(const AeroBox& box)
{
    return base::dot(box.forcePoint - box.center, flowInPlaneOf(box));
}

base::Vec3 ForceWeighting::momentVectorOf(const AeroBox& box)
{
    return -1.0 * base::cross(box.normal, flowInPlaneOf(box));
}

CenterLoads ForceWeighting::centerLoadsOf(std::span<const double> boxForces) const
{
    const AeroBoxes& boxes = *m_boxes;
    const std::size_t n = boxes.size();
    if (boxForces.size() != n)
        throw std::invalid_argument("ForceWeighting::centerLoadsOf: expected one force per box");
    CenterLoads loads{std::vector<double>(n, 0.0), std::vector<double>(n, 0.0)};
    if (isIdentity())
    {
        for (std::size_t j = 0; j < n; ++j)
        {
            loads.forces[j] = boxForces[j];
            loads.moments[j] = boxForces[j] * armOf(boxes[j]);
        }
        return loads;
    }
    // P_k' = W·P_k, term by term: row and column 2·b the force of box b, 2·b + 1 its moment.
    for (const WeightTerm& term : m_terms)
    {
        const std::size_t source = term.column / 2;
        const double load = term.column % 2 == 0 ? boxForces[source] : boxForces[source] * armOf(boxes[source]);
        std::vector<double>& target = term.row % 2 == 0 ? loads.forces : loads.moments;
        target[term.row / 2] += term.value * load;
    }
    return loads;
}

AeroResultant ForceWeighting::resultantOf(const CenterLoads& loads, const base::Vec3& origin) const
{
    const AeroBoxes& boxes = *m_boxes;
    AeroResultant resultant;
    for (std::size_t j = 0; j < boxes.size(); ++j)
    {
        const base::Vec3 force = loads.forces[j] * boxes[j].normal;
        resultant.force = resultant.force + force;
        resultant.moment = resultant.moment + base::cross(boxes[j].center - origin, force) +
                           loads.moments[j] * momentVectorOf(boxes[j]);
    }
    return resultant;
}

} // namespace oos::aero
