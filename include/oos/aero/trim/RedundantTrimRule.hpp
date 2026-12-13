#pragma once

#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <cstdint>
#include <optional>
#include <string>
#include <string_view>

namespace oos::aero
{

// How a trim with redundant control surfaces (more free variables than supported DOFs, aero::TrimSystem) chooses the
// deflections the equations leave free: the model parameter TrimRedundantRule.
//
// - LeastDeflection, the default: the smallest sum of the squares of the deflections, each over its largest allowed
//   one, within the position and hinge moment limits (aero::TrimLimits::weights).
// - RollMoment: every free control surface deflects in proportion to δ_max² · C_l, δ_max its largest allowed
//   deflection and C_l the roll moment coefficient (CMX) of a unit deflection of the restrained elastic configuration,
//   the one factor of proportion found from the equation. This is the choice another solver was measured to make on
//   trims with one equation left to the control surfaces (docs/static-aeroelasticity.md); it is applied to such trims
//   only, and its result is not held within the limits: a limit it passes is reported.
enum class RedundantTrimRule : std::uint8_t
{
    LeastDeflection,
    RollMoment
};

inline constexpr std::string_view REDUNDANT_TRIM_RULE_PARAMETER = "TrimRedundantRule";
inline constexpr std::string_view REDUNDANT_TRIM_LEAST_DEFLECTION = "LeastDeflection";
inline constexpr std::string_view REDUNDANT_TRIM_ROLL_MOMENT = "RollMoment";

// The rule the model asks for: LeastDeflection without the parameter, or with a value that is not one of its two names
// (which redundantTrimRuleProblem says).
[[nodiscard]] RedundantTrimRule redundantTrimRuleOf(const input::ModelSnapshot& snapshot);

// Why the value of the parameter cannot be used (neither of its two names), or nothing.
[[nodiscard]] std::optional<std::string> redundantTrimRuleProblem(const input::ModelSnapshot& snapshot);

} // namespace oos::aero
