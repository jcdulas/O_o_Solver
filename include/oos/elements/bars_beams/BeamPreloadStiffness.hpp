#pragma once

#include <array>
#include <cstddef>

namespace oos::elements
{

// The stress resultants of the preload of a bar or beam that its differential stiffness is made of, about the element
// axis (the axis of its end DOFs) and in the element system: the axial force N (positive in tension) and the torque T,
// constant along an element without loads between its ends; the moments My = ∫ σ z dA and Mz = −∫ σ y dA at its ends,
// linear between them, whose slopes are the shear forces, Vz = My' and Vy = −Mz'. `wagner` is ∫ σ (y² + z²) dA at the
// two stations of WAGNER_POSITIONS.
//
// `Scalar` is double, or the scalar that carries the derivatives of a designed section (beam_sizing).
template <typename Scalar>
struct BeamPreloadForces
{
    Scalar axial{};
    Scalar torque{};
    std::array<Scalar, 2> momentY{};
    std::array<Scalar, 2> momentZ{};
    std::array<Scalar, 2> wagner{};
};

// The stations of the two-point Gauss rule on [0, 1], exact for the cubic integrands of beamPreloadStiffness.
inline constexpr std::array<double, 2> BEAM_PRELOAD_STATIONS{0.21132486540518711775, 0.78867513459481288225};

// The forces of BeamPreloadForces from the end forces of the element without loads between its ends (the forces the
// grid points exert on it, over the end DOFs): those of the face of normal +x at B are the end forces at B, those at A
// the opposite of the end forces at A.
template <typename Scalar>
[[nodiscard]] BeamPreloadForces<Scalar> beamPreloadForcesOf(const std::array<Scalar, 12>& endForces)
{
    BeamPreloadForces<Scalar> forces;
    forces.axial = endForces[6];
    forces.torque = endForces[9];
    forces.momentY = {-1.0 * endForces[4], endForces[10]};
    forces.momentZ = {-1.0 * endForces[5], endForces[11]};
    return forces;
}

// ∫ σ (y² + z²) dA at a station whose centroid is at `neutral` = (yn, zn) from the element axis, for the stress of an
// axial force and of bending moments, linear over the section. With y = yn + η and z = zn + ζ, the moments about the
// centroid are ∫ σ ζ = My − zn N and ∫ σ η = −Mz − yn N, and
//   ∫ σ (y² + z²) = N (I1 + I2)/A − N (yn² + zn²) + 2 zn My − 2 yn Mz,
// the third moments of the section (zero with two axes of symmetry) left out.
template <typename Scalar>
[[nodiscard]] Scalar wagnerResultant(const BeamPreloadForces<Scalar>& forces, double position, const Scalar& area,
                                     const Scalar& inertia1, const Scalar& inertia2,
                                     const std::array<Scalar, 2>& neutral)
{
    const Scalar momentY = (1.0 - position) * forces.momentY[0] + position * forces.momentY[1];
    const Scalar momentZ = (1.0 - position) * forces.momentZ[0] + position * forces.momentZ[1];
    return forces.axial * ((inertia1 + inertia2) / area - neutral[0] * neutral[0] - neutral[1] * neutral[1]) +
           2.0 * (neutral[1] * momentY - neutral[0] * momentZ);
}

// The part of the differential stiffness of a bar or beam that the moments, the shear forces, the torque and the
// Wagner effect of its preload give (beamEndDifferentialStiffness gives that of the axial force), over its end DOFs.
//
// Derivation. The section at x turns by the rotation vector ω = (θ, −w', v') (plane sections across the deflected
// axis), so a point (y, z) of it moves by u0 + (ω̂ + ½ ω̂²)(0, y, z) to the second order. The Green-Lagrange strains of
// that motion, of the second order in u0 and ω, do on the stresses of the preload the work
//   ∫ [ ½ W θ'² + ½ My (θ v'' − θ' v') + ½ Mz (θ w'' − θ' w') + ½ Vy θ w' − ½ Vz θ v' + ½ T (w' v'' − v' w'')
//     − Vy u' v' − Vz u' w' ] dx,
// W = ∫ σ (y² + z²) dA, beside that of the axial force; its second variation is the matrix (the products of u' with the
// curvatures, a strain beside 1, are left out). The terms are those of the
// bar of NASTRAN-95 (mis/dbar.f) and of Barsoum & Gallagher (Finite element analysis of torsional and
// torsional-flexural stability problems, IJNME 2, 1970, 335-352), but for the second-order term ½ ω̂² of the
// rotations. With it the nodal rotations are the components of a rotation vector and the end moments are
// semitangential (Argyris, An excursion into large rotations, CMAME 32, 1982, 85-155): the moments of the bars that
// meet at a grid point then stay in equilibrium as the joint turns, whatever the angles between the bars. A rigid
// rotation ω turns the end forces, K·u = ω × f, and gives the end moments ½ ω × m.
//
// v and w are the Hermite cubics of the Euler-Bernoulli bar, θ and u are linear, as in beamEndDifferentialStiffness.
template <typename Matrix, typename Scalar>
void addBeamPreloadStiffness(Matrix& k, const BeamPreloadForces<Scalar>& forces, double length)
{
    // The rows of v', v'', w', w'', θ and θ' on the end DOFs, four terms each (zeros at the end of those of θ).
    struct Row
    {
        std::array<std::size_t, 4> dofs;
        std::array<double, 4> values;
    };
    const auto add = [&k](const Scalar& factor, const Row& a, const Row& b)
    {
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 4; ++j)
            {
                const Scalar term = factor * (a.values[i] * b.values[j]);
                k(a.dofs[i], b.dofs[j]) += term;
                k(b.dofs[j], a.dofs[i]) += term;
            }
    };
    constexpr std::array<std::size_t, 4> V_DOFS{1, 5, 7, 11};
    constexpr std::array<std::size_t, 4> W_DOFS{2, 4, 8, 10};
    constexpr std::array<std::size_t, 4> TWIST_DOFS{3, 9, 3, 9};
    constexpr std::array<std::size_t, 4> STRETCH_DOFS{0, 6, 0, 6};
    const double l = length;
    const Scalar shearZ = (forces.momentY[1] - forces.momentY[0]) / l;
    const Scalar shearY = (forces.momentZ[0] - forces.momentZ[1]) / l;
    for (std::size_t station = 0; station < BEAM_PRELOAD_STATIONS.size(); ++station)
    {
        const double s = BEAM_PRELOAD_STATIONS[station];
        const double half =
            0.5 * (0.5 * l); // ½ of the second variation's pair of terms, times the weight of the station
        const std::array<double, 4> slope{(-6.0 * s + 6.0 * s * s) / l, 1.0 - 4.0 * s + 3.0 * s * s,
                                          (6.0 * s - 6.0 * s * s) / l, -2.0 * s + 3.0 * s * s};
        const std::array<double, 4> curvature{(-6.0 + 12.0 * s) / (l * l), (-4.0 + 6.0 * s) / l,
                                              (6.0 - 12.0 * s) / (l * l), (-2.0 + 6.0 * s) / l};
        const Row slopeV{V_DOFS, slope};
        const Row curvatureV{V_DOFS, curvature};
        // θy = −w': the rotation terms of plane 2 change their sign.
        const Row slopeW{W_DOFS, {slope[0], -slope[1], slope[2], -slope[3]}};
        const Row curvatureW{W_DOFS, {curvature[0], -curvature[1], curvature[2], -curvature[3]}};
        const Row twist{TWIST_DOFS, {1.0 - s, s, 0.0, 0.0}};
        const Row twistRate{TWIST_DOFS, {-1.0 / l, 1.0 / l, 0.0, 0.0}};
        const Row stretch{STRETCH_DOFS, {-1.0 / l, 1.0 / l, 0.0, 0.0}};
        const Scalar momentY = (1.0 - s) * forces.momentY[0] + s * forces.momentY[1];
        const Scalar momentZ = (1.0 - s) * forces.momentZ[0] + s * forces.momentZ[1];
        add(half * forces.wagner[station], twistRate, twistRate);
        add(half * momentY, twist, curvatureV);
        add(-half * momentY, twistRate, slopeV);
        add(half * momentZ, twist, curvatureW);
        add(-half * momentZ, twistRate, slopeW);
        add(half * shearY, twist, slopeW);
        add(-half * shearZ, twist, slopeV);
        add(half * forces.torque, slopeW, curvatureV);
        add(-half * forces.torque, slopeV, curvatureW);
        add(-0.5 * l * shearY, stretch, slopeV);
        add(-0.5 * l * shearZ, stretch, slopeW);
    }
}

} // namespace oos::elements
