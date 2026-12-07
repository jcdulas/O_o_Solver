#include "oos/aero/dlm/EllipseImage.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>

namespace oos::aero
{

namespace
{

using Complex = EllipseImage::Complex;

constexpr double TWO_PI = 2.0 * std::numbers::pi;
constexpr Complex UNIT_IMAGINARY{0.0, 1.0};
// An ellipse whose half-width and half-height differ by less than this share of their sum is a circle.
constexpr double CIRCLE_RATIO = 1.0e-12;
constexpr std::size_t FEWEST_NODES = 4;
// The strengths of the legs of a horseshoe of unit circulation: it comes in at its start and leaves at its end.
constexpr std::array<double, 2> LEG_STRENGTHS{-1.0, 1.0};

// The point ζ outside the circle |ζ| = |λ| whose map ζ + λ²/ζ is Z: the root of ζ² − Z·ζ + λ² = 0 of largest modulus.
Complex circlePointOf(Complex z, double lambda2)
{
    const Complex root = std::sqrt(z * z - 4.0 * lambda2);
    const Complex one = 0.5 * (z + root);
    const Complex other = 0.5 * (z - root);
    return std::abs(one) >= std::abs(other) ? one : other;
}

// A contour |ζ| = radius for the doublets of the two legs, and the count of its nodes.
struct Contour
{
    double radius = 0.0;
    std::size_t nodeCount = 0;
};

// The rate of convergence of the doublets on the contour |ζ| = radius: the largest ratio of two neighbouring radii
// among the circle of the ellipse, the contour and the singularities of the rest of each image (the header).
double rateOf(double radius, double circleRadius, double lambda, const std::array<Complex, 2>& legPoints)
{
    double rate = radius / circleRadius;
    for (const Complex legPoint : legPoints)
    {
        const double image = circleRadius * circleRadius / std::abs(legPoint);
        const double inner = image > radius ? lambda * lambda / image : image;
        rate = std::max({rate, inner / radius, lambda * lambda / std::abs(legPoint) / radius});
    }
    return rate;
}

Contour contourOf(double circleRadius, double lambda, const std::array<Complex, 2>& legPoints)
{
    double radius = lambda;
    double rate = rateOf(lambda, circleRadius, lambda, legPoints);
    for (std::size_t c = 1; c < EllipseImage::CANDIDATE_RADII; ++c)
    {
        const double share = static_cast<double>(c) / static_cast<double>(EllipseImage::CANDIDATE_RADII);
        const double candidate = lambda * std::pow(circleRadius / lambda, share);
        const double candidateRate = rateOf(candidate, circleRadius, lambda, legPoints);
        if (candidateRate < rate)
        {
            radius = candidate;
            rate = candidateRate;
        }
    }
    if (rate >= 1.0)
        return {radius, EllipseImage::MOST_NODES};
    // An even count: the nodes of the segment between the foci go by two.
    const double half = std::ceil(0.5 * std::log(EllipseImage::TOLERANCE) / std::log(rate));
    const double count = std::clamp(2.0 * half, static_cast<double>(FEWEST_NODES),
                                    static_cast<double>(EllipseImage::MOST_NODES));
    return {radius, static_cast<std::size_t>(count)};
}

} // namespace

double EllipseImage::levelOf(double halfWidth, double halfHeight, Complex point)
{
    return std::hypot(point.real() / halfWidth, point.imag() / halfHeight);
}

EllipseImage::EllipseImage(double halfWidth, double halfHeight, Complex start, Complex end)
{
    const double circleRadius = 0.5 * (halfWidth + halfHeight);
    const double lambda2 = 0.25 * (halfWidth * halfWidth - halfHeight * halfHeight);
    const std::array<Complex, 2> ends{start, end};
    if (std::abs(halfWidth - halfHeight) <= CIRCLE_RATIO * (halfWidth + halfHeight))
    {
        // A circle: the image of a vortex is a vortex, at a²/ρ on the same radius.
        for (std::size_t leg = 0; leg < ends.size(); ++leg)
        {
            m_legs[leg].point = circleRadius * circleRadius / std::conj(ends[leg]);
            m_legs[leg].forcePoint = *m_legs[leg].point;
        }
        return;
    }
    const double lambda = std::sqrt(std::abs(lambda2));
    // The direction of the foci: along y for a flat ellipse, along z for a tall one.
    const Complex direction = lambda2 > 0.0 ? Complex{1.0, 0.0} : UNIT_IMAGINARY;
    const std::array<Complex, 2> legPoints{circlePointOf(start, lambda2), circlePointOf(end, lambda2)};
    const Contour contour = contourOf(circleRadius, lambda, legPoints);
    const std::size_t count = contour.nodeCount;
    std::vector<Complex> circleNodes(count); // bounded by MOST_NODES
    for (std::size_t k = 0; k < count; ++k)
    {
        const double angle = TWO_PI * (static_cast<double>(k) + 0.5) / static_cast<double>(count);
        circleNodes[k] = contour.radius * direction * std::polar(1.0, angle);
    }
    for (std::size_t leg = 0; leg < ends.size(); ++leg)
    {
        const Complex legPoint = legPoints[leg];
        const Complex image = circleRadius * circleRadius / std::conj(legPoint);
        const Complex ownSheet = lambda2 / legPoint; // q0
        m_legs[leg].forcePoint = image + ownSheet;
        // The singularities p of the rest h = (−i·s / 2π)·Σ c·ln(1 − p/ζ), with their coefficients c.
        std::array<std::pair<Complex, double>, 2> singularities;
        if (std::abs(image) > contour.radius)
        {
            m_legs[leg].point = image + lambda2 / image;
            singularities = {{{lambda2 / image, 1.0}, {ownSheet, -1.0}}};
        }
        else
            singularities = {{{ownSheet, -1.0}, {image, -1.0}}};
        m_legs[leg].doublets.assign(count, Complex{});
        for (std::size_t k = 0; k < count; ++k)
        {
            Complex rest{};
            for (const auto& [place, coefficient] : singularities)
                rest += coefficient * std::log(1.0 - place / circleNodes[k]);
            rest *= -UNIT_IMAGINARY * LEG_STRENGTHS[leg] / TWO_PI;
            m_legs[leg].doublets[k] = rest * (circleNodes[k] - lambda2 / circleNodes[k]) / static_cast<double>(count);
        }
    }
    // On the circle |ζ| = |λ| the nodes at the angles θ and −θ are the same point of the segment between the foci.
    const bool isFocalSegment = contour.radius == lambda;
    const std::size_t kept = isFocalSegment ? count / 2 : count;
    m_nodes.resize(kept);
    for (std::size_t k = 0; k < kept; ++k)
        m_nodes[k] = circleNodes[k] + lambda2 / circleNodes[k];
    if (isFocalSegment)
        for (Leg& leg : m_legs)
        {
            for (std::size_t k = 0; k < kept; ++k)
                leg.doublets[k] += leg.doublets[count - 1 - k];
            leg.doublets.resize(kept);
        }
}

} // namespace oos::aero
