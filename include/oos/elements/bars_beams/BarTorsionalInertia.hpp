#pragma once

#include "oos/elements/bars_beams/BeamMass.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <optional>
#include <string>
#include <string_view>

namespace oos::elements
{

// The model parameter that gives the mass of the Bar2 the torsional inertia of their sections, ρ·(I1 + I2) per unit
// length about the element axis, as a Beam2 has it: "None", the default and the convention of the input format, or
// "Polar". Without it the twist of a line of bars has a stiffness and no inertia of its own: its torsion modes are
// missing. The MixedHybridFormulation has the inertia whatever the parameter.
inline constexpr std::string_view BAR_TORSIONAL_INERTIA_PARAMETER = "Bar2TorsionalInertia";
inline constexpr std::string_view BAR_TORSIONAL_INERTIA_NONE = "None";
inline constexpr std::string_view BAR_TORSIONAL_INERTIA_POLAR = "Polar";

[[nodiscard]] TorsionalInertia barTorsionalInertiaOf(const input::ModelSnapshot& snapshot);
// The problem of a value that is not one of the two names, or nothing.
[[nodiscard]] std::optional<std::string> barTorsionalInertiaProblem(const input::ModelSnapshot& snapshot);

} // namespace oos::elements
