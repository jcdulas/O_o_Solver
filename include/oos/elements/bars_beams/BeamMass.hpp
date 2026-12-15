#pragma once

#include "oos/base/math/MatN.hpp"
#include "oos/elements/bars_beams/BeamSection.hpp"
#include "oos/elements/core/ElementFamily.hpp"

namespace oos::elements
{

// Whether the mass of a bar or beam carries the torsional inertia of its section about its axis.
enum class TorsionalInertia
{
    None,  // Bar2 by default: no centroidal torsional inertia (BarTorsionalInertia.hpp)
    Polar, // Beam2: ρ·(I1 + I2) per unit length on θx
};

// Section mass over the physical end DOFs. Integrate material at the neutral axis and additional mass at its
// centre. The coupled mass of both carries the bending rotary inertia ρ·I1, ρ·I2 of the section, and Beam2 also the
// polar inertia. The lumped mass is two point masses, the halves of the mass at the ends, without the bending rotary
// inertia, as the lumped mass of the shells; a Beam2 keeps the polar inertia ρ·(I1 + I2) of its section about its
// axis, lumped at its ends the same way, and a Bar2 has none. This is what the grid point kinetic energy of the
// format shows at the end of a lumped beam: the rotation about its axis alone carries energy, ρ·(I1 + I2)·L/2 times
// its square. The grid operator applies releases and rigid offsets.
[[nodiscard]] base::MatN<12> beamMass(const BeamSection& section, double density, double addedMassPerLength,
                                      double length, MassFormulation formulation, TorsionalInertia torsionalInertia);

} // namespace oos::elements
