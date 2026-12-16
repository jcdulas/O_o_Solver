#pragma once

#include "oos/base/math/MatN.hpp"
#include "oos/elements/bars_beams/BeamFormulation.hpp"
#include "oos/elements/bars_beams/BeamPreloadStiffness.hpp"
#include "oos/elements/bars_beams/BeamResponse.hpp"
#include "oos/elements/core/ElementFamily.hpp"

#include <array>
#include <cstdint>

namespace oos::elements
{

// The differential stiffness of a bar or beam (Bar2, Beam2; SOL 105) under the stress resultants of the preload, over
// the end DOFs d = [u θ]_A [u θ]_B in the element system. That of the axial force N (positive in tension) comes from
// the second variation of ½ ∫ N (v'² + w'²) dx with the cubic (Hermite) deflections of the Euler-Bernoulli bar
// (Przemieniecki, Theory of Matrix Structural Analysis, §15.3; Cook, Malkus, Plesha & Witt, 4th ed., §18.2): in
// plane 1 on (v_A, θz_A, v_B, θz_B)
//
//   K_d1 = N/(30 L)·[36 3L −36 3L; 3L 4L² −3L −L²; −36 −3L 36 −3L; 3L −L² −3L 4L²],
//
// and the same in plane 2 on (w_A, θy_A, w_B, θy_B) with the signs of the rotation terms reversed (θy = −w'). The
// Euler loads of a discretised column converge as h² from above for the clamped and pinned cases. The bending moments,
// the shear forces, the torque and the Wagner effect give the terms of BeamPreloadStiffness.hpp, which couple the
// deflections with the twist: lateral-torsional and torsional buckling. The whole matrix turns the end forces with a
// rigid rotation.
//
// Pin flags: the released end DOFs follow the kept ones as the elastic condensation makes them (PinRelease,
// d = P·d_kept with d_r = −K_rr⁻¹·K_ra·d_a), and K_d is condensed with the same map, Pᵀ·K_d·P: the deflected shape of
// the released element is that of its stiffness. Then the displacement systems and the offsets: Tᵀ·K_d·T
// (BeamGeometry), and for an offset r the second-order displacement ½ ω̂² r of its end, which the end force F moves
// through (addOffsetRotationStiffness).
//
// Modelling choices of this formulation: the resultants are those of the element's ends without the line loads between
// them (the moments linear, the other resultants constant along the element), so they converge with the mesh under a
// distributed load; the shear flexibility gives no differential stiffness; the torsional stiffness it acts against is
// G·J alone, without the warping of an open section, whose torsional buckling load is then a lower bound, unless the
// Beam2 has warping points (BeamWarping.hpp): the twist is taken linear between the ends here in both cases, so the
// torsional buckling loads of a beam with warping points converge with the mesh.
[[nodiscard]] base::MatN<12> beamEndDifferentialStiffness(double axialForce, double length);
// That of every resultant of the preload, from the end forces of the element (BeamResponse, without line loads).
[[nodiscard]] base::MatN<12> beamEndDifferentialStiffness(const BeamSection& section, double length,
                                                          const std::array<double, 12>& endForces);
// The same over the grid DOFs [GA 1-6, GB 1-6] (pin flags, offsets, CD systems).
[[nodiscard]] base::MatN<12> beamDifferentialStiffness(const BeamData& beam, const std::array<double, 12>& endForces);

// Adds to `k`, over the grid DOFs, the differential stiffness of the offsets: a grid point that turns by ω moves the
// end at the offset r by (ω̂ + ½ ω̂²) r, and the end force F does on the second-order part the work
//   ½ F·ω̂²·r = ½ [(F·ω)(r·ω) − (F·r)(ω·ω)],
// the matrix ½ (F rᵀ + r Fᵀ) − (F·r) I on the rotations of the grid point. Nothing without offsets. `Force(end, i)`
// gives the component i of the end force of end 0 or 1 in the element system.
template <typename Matrix, typename Force>
void addOffsetRotationStiffness(Matrix& k, const BeamGeometry& geometry, const Force& force)
{
    const std::array<const base::Vec3*, 2> offsets{&geometry.offsetA, &geometry.offsetB};
    const std::array<const base::Mat3*, 2> frames{&geometry.frameA, &geometry.frameB};
    for (std::size_t end = 0; end < 2; ++end)
    {
        const base::Vec3& offset = *offsets[end];
        if (offset[0] == 0.0 && offset[1] == 0.0 && offset[2] == 0.0)
            continue;
        // In the displacement system of the grid point: r, and the directions of the element axes.
        const base::Vec3 arm = frames[end]->transposed() * offset;
        const base::Mat3 axes = frames[end]->transposed() * geometry.axes; // column i: the element axis i
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t a = 0; a < 3; ++a)
                for (std::size_t b = 0; b < 3; ++b)
                {
                    const double along = axes(0, i) * arm[0] + axes(1, i) * arm[1] + axes(2, i) * arm[2];
                    const double term = 0.5 * (axes(a, i) * arm[b] + arm[a] * axes(b, i)) - (a == b ? along : 0.0);
                    k(6 * end + 3 + a, 6 * end + 3 + b) += term * force(end, i);
                }
    }
}

// The end forces of the preload (BeamResponse, without line loads), the free strains of the preload's initial strains
// subtracted as the recovery subtracts them (beamFreeStrains: α·ΔT + D/L; without it the thermal strain would be
// counted as a mechanical one).
[[nodiscard]] std::array<double, 12> beamPreloadEndForces(const ElementBatchView& view, std::int64_t row,
                                                          const BeamData& beam, const NodalDisplacements& preload);

// The differential stiffness facet of Bar2 and Beam2: `resolve(row)` returns the BeamData of a row.
template <typename Resolve>
void appendBeamDifferentialStiffness(const ElementBatchView& view, ElementRange range,
                                     const NodalDisplacements& preload, ElementMatrixBlock& block, Resolve&& resolve)
{
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const BeamData beam = resolve(row);
        const std::array<ElementDof, 12> dofs = beam.geometry.dofs();
        const base::MatN<12> differential =
            beamDifferentialStiffness(beam, beamPreloadEndForces(view, row, beam, preload));
        block.append(row, dofs, differential.values);
    }
}

} // namespace oos::elements
