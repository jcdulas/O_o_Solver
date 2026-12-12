#include "oos/elements/bars_beams/curvedBeam2/CurvedBeam2Arc.hpp"

#include "oos/elements/core/MatrixKernels.hpp"

#include <cmath>
#include <numbers>

namespace oos::elements
{

namespace
{

constexpr double PI = std::numbers::pi;
// Below this fraction of the chord a length is zero.
constexpr double LENGTH_TOLERANCE = 1.0e-9;

// The five points of the Gauss-Legendre rule on [−1, 1], exact for polynomials of degree 9.
constexpr std::array<double, 5> GAUSS_ABSCISSAS{-0.9061798459386640, -0.5384693101056831, 0.0, 0.5384693101056831,
                                                0.9061798459386640};
constexpr std::array<double, 5> GAUSS_WEIGHTS{0.2369268850561891, 0.4786286704993665, 0.5688888888888889,
                                              0.4786286704993665, 0.2369268850561891};
// The arc is integrated on pieces of at most an eighth of a turn: the forces of a section are sines and cosines of the
// angle, which the rule integrates to round-off on such a piece.
constexpr double PIECE_ANGLE = PI / 4.0;

// The component of `a` normal to the unit vector `n`.
base::Vec3 normalPart(base::Vec3 a, base::Vec3 n)
{
    return a - base::dot(a, n) * n;
}

// The arc through A and B of centre C, starting at A along the unit tangent w (normal to C → A).
CurvedBeamArc arcOf(base::Vec3 a, base::Vec3 b, base::Vec3 centre, base::Vec3 w)
{
    CurvedBeamArc arc;
    arc.positionA = a;
    arc.positionB = b;
    arc.centre = centre;
    arc.radius = base::norm(a - centre);
    arc.u = (a - centre) / arc.radius;
    arc.w = w;
    arc.normal = base::cross(w, arc.u);
    const base::Vec3 toB = b - centre;
    double angle = std::atan2(base::dot(toB, w), base::dot(toB, arc.u));
    if (angle <= 0.0)
        angle += 2.0 * PI;
    arc.angle = angle;
    return arc;
}

// The arc of the shorter way from A to B about the centre C.
CurvedBeamArc minorArcOf(base::Vec3 a, base::Vec3 b, base::Vec3 centre)
{
    const base::Vec3 u = base::normalized(a - centre);
    return arcOf(a, b, centre, base::normalized(normalPart(b - centre, u)));
}

// The skew matrix [r×]: [r×] x = r × x.
base::Mat3 skew(base::Vec3 r)
{
    base::Mat3 m;
    m(0, 1) = -r[2];
    m(0, 2) = r[1];
    m(1, 0) = r[2];
    m(1, 2) = -r[0];
    m(2, 0) = -r[1];
    m(2, 1) = r[0];
    return m;
}

// G: the motion of B under a rigid motion (u_A, θ_A) of A: u_B = u_A − [r_AB×] θ_A, θ_B = θ_A.
base::MatN<6> rigidMotion(const CurvedBeamArc& arc)
{
    base::MatN<6> g = base::MatN<6>::identity();
    const base::Mat3 r = skew(arc.positionB - arc.positionA);
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            g(i, 3 + j) = -r(i, j);
    return g;
}

// The section forces (N, V1, V2, T, M1, M2) at φ of each unit load at B, as the columns of a 6 × 6 matrix.
base::MatN<6> unitSectionForces(const CurvedBeamArc& arc, double phi)
{
    base::MatN<6> s;
    for (std::size_t j = 0; j < 6; ++j)
    {
        std::array<double, 6> load{};
        load[j] = 1.0;
        const ArcSectionForces f = arcSectionForces(arc, load, phi);
        const std::array<double, 6> values{f.axial, f.shear1, f.shear2, f.torque, f.moment1, f.moment2};
        for (std::size_t i = 0; i < 6; ++i)
            s(i, j) = values[i];
    }
    return s;
}

} // namespace

base::Vec3 CurvedBeamArc::pointAt(double phi) const
{
    return centre + radius * (std::cos(phi) * u + std::sin(phi) * w);
}

base::Vec3 CurvedBeamArc::tangentAt(double phi) const
{
    return -std::sin(phi) * u + std::cos(phi) * w;
}

base::Vec3 CurvedBeamArc::radialAt(double phi) const
{
    return std::cos(phi) * u + std::sin(phi) * w;
}

ArcResolution curvedBeamArc(base::Vec3 positionA, base::Vec3 positionB, base::Vec3 orientation, int geometryOption,
                            std::optional<double> bendRadius, std::optional<double> arcAngle)
{
    ArcResolution result;
    const base::Vec3 chord = positionB - positionA;
    const double chordLength = base::norm(chord);
    const double tolerance = LENGTH_TOLERANCE * std::max(1.0, chordLength);
    if (geometryOption < 1 || geometryOption > 4)
    {
        result.problem = ArcProblem::UnknownOption;
        return result;
    }
    if (!(chordLength > tolerance) ||
        !(base::norm(base::cross(chord, orientation)) > tolerance * base::norm(orientation)))
    {
        result.problem = ArcProblem::NoPlane;
        return result;
    }
    const base::Vec3 v = base::normalized(orientation);
    const base::Vec3 middle = 0.5 * (positionA + positionB);
    const double half = 0.5 * chordLength;
    // p: the unit vector of the plane of the arc normal to the chord, on the side of v.
    const base::Vec3 p = base::normalized(normalPart(v, chord / chordLength));
    switch (geometryOption)
    {
    case 1:
    {
        // The centre on the line from A along v, as far from A as from B.
        const double along = base::dot(v, chord);
        if (!(std::abs(along) > tolerance))
        {
            result.problem = ArcProblem::NoCentre;
            return result;
        }
        result.arc = minorArcOf(positionA, positionB, positionA + (chordLength * chordLength / (2.0 * along)) * v);
        return result;
    }
    case 2:
    {
        // The tangent at A along v, turned towards B; the centre on the normal to it, as far from A as from B.
        const base::Vec3 tangent = base::dot(v, chord) >= 0.0 ? v : -v;
        const base::Vec3 towardsCentre = base::normalized(normalPart(chord, tangent));
        const double across = base::dot(towardsCentre, chord);
        if (!(across > tolerance))
        {
            result.problem = ArcProblem::NoCentre;
            return result;
        }
        const base::Vec3 centre = positionA + (chordLength * chordLength / (2.0 * across)) * towardsCentre;
        result.arc = arcOf(positionA, positionB, centre, tangent);
        return result;
    }
    case 3:
    {
        if (!bendRadius || !(*bendRadius > 0.0))
        {
            result.problem = ArcProblem::MissingRadius;
            return result;
        }
        if (*bendRadius < half - tolerance)
        {
            result.problem = ArcProblem::RadiusTooSmall;
            return result;
        }
        const double h = std::sqrt(std::max(0.0, *bendRadius * *bendRadius - half * half));
        result.arc = minorArcOf(positionA, positionB, middle - h * p);
        return result;
    }
    default:
    {
        if (!arcAngle)
        {
            result.problem = ArcProblem::MissingAngle;
            return result;
        }
        const double theta = *arcAngle * PI / 180.0;
        if (!(theta > 0.0 && theta < 2.0 * PI))
        {
            result.problem = ArcProblem::InvalidAngle;
            return result;
        }
        const double radius = half / std::sin(0.5 * theta);
        const base::Vec3 centre = middle - radius * std::cos(0.5 * theta) * p;
        CurvedBeamArc arc = minorArcOf(positionA, positionB, centre);
        if (theta > PI)
            arc = arcOf(positionA, positionB, centre, -arc.w); // the longer way round
        result.arc = arc;
        return result;
    }
    }
}

ArcSectionForces arcSectionForces(const CurvedBeamArc& arc, const std::array<double, 6>& loadAtB, double phi)
{
    const base::Vec3 force{loadAtB[0], loadAtB[1], loadAtB[2]};
    const base::Vec3 momentAtB{loadAtB[3], loadAtB[4], loadAtB[5]};
    // The resultant at the section of the load beyond it, towards B.
    const base::Vec3 moment = base::cross(arc.positionB - arc.pointAt(phi), force) + momentAtB;
    const base::Vec3 x = arc.tangentAt(phi);
    const base::Vec3 y = arc.radialAt(phi);
    const base::Vec3 z = arc.normal;
    ArcSectionForces f;
    f.axial = base::dot(force, x);
    f.shear1 = base::dot(force, y);
    f.shear2 = -base::dot(force, z); // the sign the files of the format give the shear of the plane 2
    f.torque = base::dot(moment, x);
    f.moment1 = base::dot(moment, z);
    f.moment2 = base::dot(moment, y);
    return f;
}

base::MatN<6> arcFlexibility(const CurvedBeamArc& arc, const CurvedBeamSection& section)
{
    const double e = section.youngModulus;
    const double g = section.shearModulus;
    // The compliances of (N, V1, V2, T, M1, M2) per unit length; a shear factor of 0 is no shear flexibility. The
    // bending in the plane of the arc is that of a curved bar (Timoshenko, Strength of Materials, part I, chapter
    // 12, the strain energy of a bar with a circular axis):
    //     dU/ds = M1² / (2 E A e R) + N² / (2 E A) − M1 N / (E A R) + ...,
    // e the offset of the neutral axis towards the centre: with e = I1 / (A R) the first term is M1² / (2 E I1), and
    // the last one couples the axial force and the moment, M1 counted positive when it opens the arc and N in
    // tension (the signs of arcSectionForces, those of the stresses of arcStresses).
    const std::array<double, 6> compliance{
        1.0 / (e * section.area),
        section.shearFactor1 > 0.0 ? 1.0 / (section.shearFactor1 * g * section.area) : 0.0,
        section.shearFactor2 > 0.0 ? 1.0 / (section.shearFactor2 * g * section.area) : 0.0,
        1.0 / (g * section.torsion),
        1.0 / (e * section.area * section.neutralAxisOffset * arc.radius),
        1.0 / (e * section.inertia2)};
    constexpr std::size_t AXIAL = 0;
    constexpr std::size_t MOMENT_1 = 4;
    const double coupling = -1.0 / (e * section.area * arc.radius);
    base::MatN<6> flexibility;
    const int pieces = std::max(1, static_cast<int>(std::ceil(arc.angle / PIECE_ANGLE)));
    const double pieceAngle = arc.angle / pieces;
    for (int piece = 0; piece < pieces; ++piece)
        for (std::size_t k = 0; k < GAUSS_ABSCISSAS.size(); ++k)
        {
            const double phi = pieceAngle * (piece + 0.5 * (1.0 + GAUSS_ABSCISSAS[k]));
            const double ds = 0.5 * pieceAngle * GAUSS_WEIGHTS[k] * arc.radius;
            const base::MatN<6> s = unitSectionForces(arc, phi);
            for (std::size_t i = 0; i < 6; ++i)
                for (std::size_t j = 0; j < 6; ++j)
                {
                    double sum = coupling * (s(AXIAL, i) * s(MOMENT_1, j) + s(MOMENT_1, i) * s(AXIAL, j));
                    for (std::size_t m = 0; m < 6; ++m)
                        sum += s(m, i) * compliance[m] * s(m, j);
                    flexibility(i, j) += ds * sum;
                }
        }
    return flexibility;
}

base::MatN<12> arcStiffness(const CurvedBeamArc& arc, const CurvedBeamSection& section)
{
    // K = [[Gᵀ D G, −Gᵀ D], [−D G, D]] on (d_A, d_B), D the stiffness of B relative to A.
    const base::MatN<6> d = inverted(arcFlexibility(arc, section));
    const base::MatN<6> g = rigidMotion(arc);
    const base::MatN<6> dg = d * g;
    const base::MatN<6> gtdg = g.transposed() * dg;
    base::MatN<12> k;
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 6; ++j)
        {
            k(i, j) = gtdg(i, j);
            k(i, 6 + j) = -dg(j, i);
            k(6 + i, j) = -dg(i, j);
            k(6 + i, 6 + j) = d(i, j);
        }
    return k;
}

std::array<double, 6> arcLoadAtB(const CurvedBeamArc& arc, const CurvedBeamSection& section,
                                 const std::array<double, 12>& displacements)
{
    const base::MatN<6> d = inverted(arcFlexibility(arc, section));
    const base::MatN<6> g = rigidMotion(arc);
    std::array<double, 6> atA{};
    std::array<double, 6> relative{};
    for (std::size_t i = 0; i < 6; ++i)
        atA[i] = displacements[i];
    const std::array<double, 6> moved = g * atA;
    for (std::size_t i = 0; i < 6; ++i)
        relative[i] = displacements[6 + i] - moved[i];
    return d * relative;
}

std::array<double, 4> arcPointStresses(const CurvedBeamArc& arc, const CurvedBeamSection& section,
                                       const ArcSectionForces& forces)
{
    const double r = arc.radius;
    const double a = section.area;
    const double e = section.neutralAxisOffset;
    std::array<double, 4> stresses{};
    for (std::size_t p = 0; p < 4; ++p)
    {
        const double y = section.stressPoints[2 * p];
        const double z = section.stressPoints[2 * p + 1];
        // The bending in the plane of the arc (Winkler and Bach): −M1 (y + e) / (A e (R + y)), y + e the distance of
        // the point from the neutral axis, R + y its radius; a point on the centroidal line of the section (y = 0)
        // takes none, as the files of the format give it. Out of the plane, the straight beam: −M2 z / I2.
        const double inPlane = y == 0.0 ? 0.0 : -forces.moment1 * (y + e) / (a * e * (r + y));
        stresses[p] = forces.axial / a + inPlane - forces.moment2 * z / section.inertia2;
    }
    return stresses;
}

} // namespace oos::elements
