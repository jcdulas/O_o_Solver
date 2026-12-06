#include "oos/aero/dlm/SlenderBodyTheory.hpp"

#include <cmath>
#include <numbers>

namespace oos::aero
{

namespace
{

constexpr double PI = std::numbers::pi;
// A point nearer to the axis than this share of the element's length is on the axis: an element adds nothing there
// (the flow about its own section is the doublet strength itself). A body nearer to the plane of symmetry than this
// share of its length is on it.
constexpr double ON_AXIS_RATIO = 1.0e-9;
// A half model carries half of the loads of a body on its plane of symmetry.
constexpr double HALF_MODEL_SHARE = 0.5;

// The velocity over U at the offsets (x − x1, x − x2, y0, z0) from a segment of unit doublet strength: the gradient
// in y and z of z0·F / (4π·r²) for doublets along z, of y0·F / (4π·r²) along y.
base::Vec3 segmentVelocity(double x01, double x02, double y0, double z0, double beta, bool isAlongY)
{
    const double r2 = y0 * y0 + z0 * z0;
    const double r1 = std::sqrt(x01 * x01 + beta * beta * r2);
    const double r2Length = std::sqrt(x02 * x02 + beta * beta * r2);
    const double f = x01 / r1 - x02 / r2Length;
    // (∂F/∂r) / r.
    const double fOverR = -beta * beta * (x01 / (r1 * r1 * r1) - x02 / (r2Length * r2Length * r2Length));
    const double along = isAlongY ? y0 : z0;
    const double g = along / r2;
    const double cross = -2.0 * y0 * z0 / (r2 * r2);
    const double own = (isAlongY ? z0 * z0 - y0 * y0 : y0 * y0 - z0 * z0) / (r2 * r2);
    const double gy = isAlongY ? own : cross;
    const double gz = isAlongY ? cross : own;
    return {0.0, (gy * f + g * fOverR * y0) / (4.0 * PI), (gz * f + g * fOverR * z0) / (4.0 * PI)};
}

} // namespace

double SlenderBodyTheory::doubletStrength(const AeroBodies& bodies, const SlenderDof& dof)
{
    const AeroBody& body = bodies.bodyOf(dof);
    const double halfWidth = 0.5 * (body.halfWidths[dof.element] + body.halfWidths[dof.element + 1]);
    const double ratio = body.aspectRatio;
    return PI * (dof.isAlongY ? ratio : 1.0) * (1.0 + ratio) * halfWidth * halfWidth;
}

base::Vec3 SlenderBodyTheory::inducedVelocity(const AeroBodies& bodies, const SlenderDof& dof, base::Vec3 point,
                                              double beta, int mirrorSign)
{
    const AeroBody& body = bodies.bodyOf(dof);
    return lineVelocity(body, body.stations[dof.element], body.stations[dof.element + 1], dof.isAlongY, point, beta,
                        mirrorSign);
}

base::Vec3 SlenderBodyTheory::lineVelocity(const AeroBody& body, double x1, double x2, bool isAlongY,
                                           base::Vec3 point, double beta, int mirrorSign, bool withBodyItself)
{
    const double onAxis = ON_AXIS_RATIO * (x2 - x1);
    const auto from = [&](double axisY, double strength) -> base::Vec3
    {
        const double y0 = point.y() - axisY;
        const double z0 = point.z() - body.nose.z();
        if (y0 * y0 + z0 * z0 <= onAxis * onAxis)
            return {};
        return strength * segmentVelocity(point.x() - x1, point.x() - x2, y0, z0, beta, isAlongY);
    };
    base::Vec3 velocity = withBodyItself ? from(body.nose.y(), 1.0) : base::Vec3{};
    // The mirror of the body in the xz plane: its doublets along z keep their sense in a symmetric flow, those along
    // y turn over.
    if (mirrorSign != 0 && !isOnSymmetryPlane(body, mirrorSign))
        velocity = velocity + from(-body.nose.y(), isAlongY ? -static_cast<double>(mirrorSign)
                                                            : static_cast<double>(mirrorSign));
    return velocity;
}

bool SlenderBodyTheory::isOnSymmetryPlane(const AeroBody& body, int symmetryXz)
{
    const double length = body.stations.back() - body.stations.front();
    return symmetryXz != 0 && std::abs(body.nose.y()) <= ON_AXIS_RATIO * length;
}

double SlenderBodyTheory::loadShareOf(const AeroBody& body, int symmetryXz)
{
    return isOnSymmetryPlane(body, symmetryXz) ? HALF_MODEL_SHARE : 1.0;
}

std::vector<WeightTerm> SlenderBodyTheory::forceTerms(const AeroBoxes& boxes, int symmetryXz)
{
    std::vector<WeightTerm> terms;
    // The lifting boxes: their force and their moment as they are.
    for (std::size_t box = 0; box < boxes.liftingCount(); ++box)
    {
        terms.push_back({2 * box, 2 * box, 1.0});
        terms.push_back({2 * box + 1, 2 * box + 1, 1.0});
    }
    const AeroBodies& bodies = boxes.bodies();
    const std::vector<SlenderDof>& dofs = bodies.dofs();
    for (std::size_t d = 0; d < dofs.size(); ++d)
    {
        const AeroBody& body = bodies.bodyOf(dofs[d]);
        const std::size_t element = dofs[d].element;
        const std::size_t last = body.elementCount() - 1;
        const double ratio = dofs[d].isAlongY ? body.aspectRatio * body.aspectRatio : 1.0;
        const std::size_t row = 2 * (boxes.liftingCount() + d);
        // The force 2π·[(a²·ε)_aft − (a²·ε)_fore] with ε = −w: −2π·a²·w at the aft end, +2π·a²·w at the fore end, w at
        // an end the mean of the two elements it joins.
        const auto addEnd = [&](std::size_t station, double sign, std::size_t before, std::size_t after)
        {
            const double a = body.halfWidths[station];
            const double coefficient = sign * 2.0 * PI * ratio * a * a * loadShareOf(body, symmetryXz);
            for (const std::size_t source : {before, after})
                terms.push_back({row, 2 * (boxes.liftingCount() + bodies.indexOf(dofs[d], source)),
                                 0.5 * coefficient});
        };
        addEnd(element + 1, -1.0, element, element == last ? element : element + 1);
        addEnd(element, 1.0, element == 0 ? element : element - 1, element);
    }
    return terms;
}

} // namespace oos::aero
