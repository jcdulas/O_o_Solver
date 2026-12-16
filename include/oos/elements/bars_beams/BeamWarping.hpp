#pragma once

#include "oos/base/math/MatN.hpp"
#include "oos/elements/bars_beams/BeamSection.hpp"
#include "oos/elements/core/IsotropicMaterial.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace oos::elements
{

// The warping of the ends of a Beam2 whose card gives its two warping points: scalar points whose displacement is the
// rate of twist θ' = dθ/dx of the end (θ the twist about the element axis).
struct BeamWarpingEnds
{
    std::array<std::int32_t, 2> pointRows{}; // the rows of the scalar points of ends A and B
    std::array<double, 2> coefficients{};    // CW at ends A and B (BeamProp warpingCoefficient), linear between them
};

// The torsion of a thin-walled beam whose warping is restrained (V. Z. Vlasov, "Thin-Walled Elastic Beams", 2nd
// edition, Israel Program for Scientific Translations, 1961; S. P. Timoshenko and J. M. Gere, "Theory of Elastic
// Stability", 2nd edition, McGraw-Hill, 1961, article 5.3). The strain energy of the twist
//
//   U = ½ ∫ (G·J·θ'² + E·CW·θ''²) dx
//
// adds to the torque of Saint-Venant, G·J·θ', the warping torque −(E·CW·θ'')', the torque of the shears in the
// flanges that bend in opposite directions; their sum T is constant along an element without a distributed torque.
//
// The end values are q = [θ_A, θ'_A, θ_B, θ'_B]; their forces are the torques and the bimoments of the ends. Along a
// part of uniform section of length l the twist solves E·CW·θ'''' = G·J·θ'', so with α = l·√(G·J/(E·CW)) the stiffness
// is exact, that of a beam under a tension G·J (the stability functions of a tie):
//
//   E·CW/l³·[12a 6lb −12a 6lb; 6lb 4l²c −6lb 2l²d; −12a −6lb 12a −6lb; 6lb 2l²d −6lb 4l²c],
//   φ = 2 − 2 cosh α + α sinh α,  a = α³ sinh α/(12 φ),  b = α² (cosh α − 1)/(6 φ),
//   c = α (α cosh α − sinh α)/(4 φ),  d = α (sinh α − α)/(2 φ),
//
// the cubic beam when J is zero (a = b = c = d = 1) and G·J/l when CW is small. A taper (J or CW) between two stations
// is cut in BEAM_TAPER_SUBINTERVALS parts, each of the section of its middle, and the values between the parts are
// eliminated; one element is then exact for a uniform beam, and within the square of the parts' length for a taper.
//
// Thread-safety: immutable. Preconditions: length > 0, the coefficients not negative and not both zero, E > 0.
class BeamWarpingTorsion
{
public:
    BeamWarpingTorsion(const BeamSection& section, const IsotropicMaterial& material, double length,
                       const std::array<double, 2>& coefficients);

    // The stiffness over q.
    [[nodiscard]] const base::MatN<4>& stiffness() const noexcept { return m_stiffness; }
    // The torques and bimoments of the ends, K·q.
    [[nodiscard]] std::array<double, 4> endForces(const std::array<double, 4>& ends) const;
    // The torque of Saint-Venant G·J·θ' at a station of the section (its position from 0 to 1), from the end values.
    // The warping torque is the torque of the beam less this one.
    [[nodiscard]] double saintVenantTorque(double position, const std::array<double, 4>& ends) const;
    // The bimoment B = −E·CW·θ'' there: the normal stress of the warping at a point of sectorial coordinate ω is
    // B·ω/CW (Vlasov 1961, chapter I). It is the force conjugate to θ' at the first end of the part that follows.
    [[nodiscard]] double bimoment(double position, const std::array<double, 4>& ends) const;

private:
    // A point between two parts: its position, G·J there, and its θ and θ' from q (eliminated: 2 × 4).
    struct Node
    {
        double position = 0.0;
        double saintVenantStiffness = 0.0;
        base::MatN<2, 4> fromEnds{};
        std::array<double, 4> bimomentFromEnds{};
    };
    [[nodiscard]] const Node& nodeAt(double position) const; // the nearest one: the stations are points
    std::vector<Node> m_nodes; // bounded by the stations and the parts of a taper
    base::MatN<4> m_stiffness;
};

// The stiffness of a part of uniform section over [θ_1, θ'_1, θ_2, θ'_2] (the formula above).
[[nodiscard]] base::MatN<4> uniformWarpingStiffness(double saintVenantStiffness, double warpingStiffness,
                                                    double length);

} // namespace oos::elements
