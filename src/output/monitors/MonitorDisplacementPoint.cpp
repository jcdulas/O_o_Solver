#include "oos/output/monitors/MonitorDisplacementPoint.hpp"

#include "oos/aero/trim/ForceWeighting.hpp"
#include "oos/assembly/constraints/RigidElementEquations.hpp"
#include "oos/assembly/singularities/SmallSymmetricEigen.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/base/math/MatN.hpp"

#include <cmath>
#include <limits>
#include <optional>
#include <string>

namespace oos::output
{

namespace
{

using Row6 = std::array<double, 6>;

// The rank and null-vector tolerances of the RigidInterpolation, whose fit the point repeats.
using Rigid = assembly::RigidElementEquations;
constexpr double RANK_TOLERANCE = Rigid::RIGID_INTERPOLATION_RANK_TOLERANCE;
constexpr double NULL_COMPONENT_TOLERANCE = Rigid::RIGID_INTERPOLATION_NULL_COMPONENT_TOLERANCE;

// One sampled component before the fit: a translation along `direction` at `arm` from the point, or a rotation about
// it (basic system).
struct Observation
{
    base::Vec3 direction;
    base::Vec3 arm;
    bool isRotation = false;
};

// The frame of CP or CD: a rectangular coordinate system of the snapshot (the basic system for 0).
input::CoordinateFrame rectangularFrame(const input::ModelSnapshot& snapshot, std::int32_t frameId,
                                        const std::string& name, const char* field)
{
    const input::CoordinateFrame frame = aero::frameOf(snapshot, frameId, "MonitorDisplacement");
    if (frame.kind != input::CoordinateFrame::Kind::Rectangular)
        throw base::SolverError(
            base::concatenate({"MonitorDisplacement ", name, ": expected a rectangular ", field,
                               " (a RectFrameByNodes or RectFrameByPoints), found the cylindrical or spherical system ",
                               std::to_string(frameId), "; give the point and the axes in a rectangular system"}));
    return frame;
}

// Whether the digit d (1 to 6) is in the component code `digits` (AXES, INDDOF).
bool hasDigit(std::int32_t digits, std::int32_t d)
{
    for (; digits > 0; digits /= 10)
        if (digits % 10 == d)
            return true;
    return false;
}

} // namespace

MonitorDisplacementPoint::MonitorDisplacementPoint(const MonitorDisplacementDefinition& definition,
                                                   const input::ModelSnapshot& snapshot,
                                                   const assembly::DofMap& dofMap,
                                                   const aero::AeroReference& reference, const aero::AeroBoxes& boxes)
    : m_definition(definition)
{
    const input::CoordinateFrame positionFrame =
        rectangularFrame(snapshot, definition.positionFrameId, definition.name, "MonitorDisplacement.positionFrameId");
    const base::Vec3 point = positionFrame.origin + positionFrame.axes * definition.pointInPositionFrame;
    const base::Mat3 cdAxes = rectangularFrame(snapshot, definition.displacementFrameId, definition.name,
                                               "MonitorDisplacement.displacementFrameId")
                                  .axes;
    for (std::int32_t component = 1; component <= 6; ++component)
        m_isReported[static_cast<std::size_t>(component - 1)] = hasDigit(definition.axes, component);

    // The sampled components and the distance of each point (once) to the virtual point. A point within the model's
    // coincidence distance of it has no lever arm, as in the RigidInterpolation.
    std::vector<Observation> observations; // bounded by the samples
    double distanceSum = 0.0;
    std::size_t pointCount = 0;
    const auto armOf = [&](const base::Vec3& position)
    {
        const base::Vec3 arm = position - point;
        return base::norm(arm) <= dofMap.coincidenceDistance() ? base::Vec3{} : arm;
    };
    for (const std::int32_t id : definition.ids)
    {
        if (definition.isAerodynamic)
        {
            const std::optional<std::size_t> found = boxes.find(id);
            if (!found)
                throw base::SolverError(base::concatenate(
                    {"MonitorDisplacement ", definition.name, ": its component ", definition.component,
                     " names the box ", std::to_string(id),
                     ", which no AeroLiftingPanel of the model has; correct the AeroBoxList or CAERO list of the "
                     "AeroComponent"}));
            const aero::AeroBox& box = boxes[*found];
            if (base::norm(box.normal) == 0.0)
                continue; // an interference element: nothing moves it
            const base::Vec3 arm = armOf(reference.aeroFrame.origin + reference.aeroFrame.axes * box.center);
            distanceSum += base::norm(arm);
            ++pointCount;
            // The plunge along the normal; the rotation about the spanwise axis s = n × f, minus the slope
            // (aero::ForceWeighting: the moment vector of a box is −s).
            if (hasDigit(definition.sampledComponents, 3))
            {
                observations.push_back({reference.aeroFrame.axes * box.normal, arm, false});
                m_samples.push_back({SampleSource::BoxPlunge, *found, {}});
            }
            if (hasDigit(definition.sampledComponents, 5))
            {
                observations.push_back(
                    {reference.aeroFrame.axes * (-1.0 * aero::ForceWeighting::momentVectorOf(box)), arm, true});
                m_samples.push_back({SampleSource::BoxRotation, *found, {}});
            }
            continue;
        }
        const std::optional<std::int32_t> row = dofMap.points().findGrid(id);
        if (!row)
            throw base::SolverError(
                base::concatenate({"MonitorDisplacement ", definition.name, ": its component ", definition.component,
                                   " names the grid point ", std::to_string(id),
                                   ", which the model does not have; correct the IdList of the AeroComponent"}));
        const base::Vec3 arm = armOf(dofMap.positionInBasic(*row));
        distanceSum += base::norm(arm);
        ++pointCount;
        const base::Mat3 cdToBasic = dofMap.cdToBasic(*row);
        for (std::int32_t component = 1; component <= 6; ++component)
        {
            if (!hasDigit(definition.sampledComponents, component))
                continue;
            const auto k = static_cast<std::size_t>((component - 1) % 3);
            observations.push_back({{cdToBasic(0, k), cdToBasic(1, k), cdToBasic(2, k)}, arm, component > 3});
            m_samples.push_back(
                {SampleSource::GridDof, static_cast<std::size_t>(dofMap.gridDof(*row, component)), {}});
        }
    }
    const double lc = distanceSum > 0.0 ? distanceSum / static_cast<double>(pointCount) : 1.0;

    // The normal equations in the scaled motion u' = D·u, D = diag(1, 1, 1, Lc, Lc, Lc): a translation row becomes
    // (a, (r × a)/Lc) of weight 1, a rotation row (0, a) of weight 1 with the value Lc·v (its weight Lc² taken in), so
    // that every term of M' = Σ s'ᵀ·s' is of the order of 1.
    std::vector<Row6> scaledRows(observations.size(), Row6{}); // bounded by the samples
    base::MatN<6> normal;
    for (std::size_t i = 0; i < observations.size(); ++i)
    {
        const Observation& observation = observations[i];
        Row6& row = scaledRows[i];
        const base::Vec3 rotationPart = observation.isRotation
                                            ? observation.direction
                                            : (1.0 / lc) * base::cross(observation.arm, observation.direction);
        for (std::size_t j = 0; j < 3; ++j)
        {
            row[j] = observation.isRotation ? 0.0 : observation.direction[j];
            row[3 + j] = rotationPart[j];
        }
        for (std::size_t p = 0; p < 6; ++p)
            for (std::size_t q = 0; q < 6; ++q)
                normal(p, q) += row[p] * row[q];
    }
    const assembly::SmallEigenDecomposition<6> eigen = assembly::SmallSymmetricEigen<6>::decompose(normal);
    const double largest = eigen.values[5];
    std::array<bool, 6> isNull{};
    for (std::size_t j = 0; j < 6; ++j)
        isNull[j] = !(largest > 0.0) || eigen.values[j] <= RANK_TOLERANCE * largest;

    // The outputs over u': y = T·D⁻¹·u', T the turn of the translations and of the rotations to the axes of CD.
    base::MatN<6> output;
    for (std::size_t k = 0; k < 3; ++k)
        for (std::size_t j = 0; j < 3; ++j)
        {
            output(k, j) = cdAxes(j, k);
            output(3 + k, 3 + j) = cdAxes(j, k) / lc;
        }
    // An output is fixed when no null vector z' of M' reaches it (|T·D⁻¹·z'| against the length of z = D⁻¹·z').
    m_isDetermined.fill(true);
    for (std::size_t j = 0; j < 6; ++j)
    {
        if (!isNull[j])
            continue;
        double length = 0.0;
        for (std::size_t i = 0; i < 6; ++i)
        {
            const double zi = eigen.vectors(i, j) / (i < 3 ? 1.0 : lc);
            length += zi * zi;
        }
        for (std::size_t k = 0; k < 6; ++k)
        {
            double part = 0.0;
            for (std::size_t i = 0; i < 6; ++i)
                part += output(k, i) * eigen.vectors(i, j);
            if (std::abs(part) > NULL_COMPONENT_TOLERANCE * std::sqrt(length))
                m_isDetermined[k] = false;
        }
    }
    // The pseudo-inverse of M' on the directions the samples fix, and the part of each sample in the outputs:
    // T·D⁻¹·M'⁺·s'_i, times Lc for a rotation (its scaled value).
    base::MatN<6> pseudoInverse;
    for (std::size_t j = 0; j < 6; ++j)
    {
        if (isNull[j])
            continue;
        for (std::size_t p = 0; p < 6; ++p)
            for (std::size_t q = 0; q < 6; ++q)
                pseudoInverse(p, q) += eigen.vectors(p, j) * eigen.vectors(q, j) / eigen.values[j];
    }
    const base::MatN<6> fit = output * pseudoInverse;
    for (std::size_t i = 0; i < m_samples.size(); ++i)
    {
        const double valueScale = observations[i].isRotation ? lc : 1.0;
        const Row6 part = fit * scaledRows[i];
        for (std::size_t k = 0; k < 6; ++k)
            m_samples[i].coefficients[k] = valueScale * part[k];
    }
}

template <typename ValueOf>
std::array<double, 6> MonitorDisplacementPoint::combine(ValueOf valueOf) const
{
    std::array<double, 6> displacements{};
    for (const Sample& sample : m_samples)
    {
        const double value = valueOf(sample);
        for (std::size_t k = 0; k < 6; ++k)
            displacements[k] += sample.coefficients[k] * value;
    }
    for (std::size_t k = 0; k < 6; ++k)
        if (!m_isDetermined[k])
            displacements[k] = std::numeric_limits<double>::quiet_NaN();
    return displacements;
}

std::array<double, 6> MonitorDisplacementPoint::displacementsOf(std::span<const double> displacementsG) const
{
    return combine([&](const Sample& sample)
                   { return sample.source == SampleSource::GridDof ? displacementsG[sample.index] : 0.0; });
}

std::array<double, 6> MonitorDisplacementPoint::displacementsOf(const aero::BoxMotion& motion) const
{
    return combine(
        [&](const Sample& sample)
        {
            switch (sample.source)
            {
            case SampleSource::BoxPlunge:
                return motion.plunge[sample.index];
            case SampleSource::BoxRotation:
                return -motion.slope[sample.index];
            case SampleSource::GridDof:
                break;
            }
            return 0.0;
        });
}

} // namespace oos::output
