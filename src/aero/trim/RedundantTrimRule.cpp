#include "oos/aero/trim/RedundantTrimRule.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/input/tables/ParamTable.hpp"

namespace oos::aero
{

namespace
{

// The value of the parameter, as the snapshot gives it: nothing when the model does not give it.
std::optional<input::ParamValue> ruleValue(const input::ModelSnapshot& snapshot)
{
    if (!snapshot.hasTable(input::TableRole::Params))
        return std::nullopt;
    return snapshot.params().find(REDUNDANT_TRIM_RULE_PARAMETER);
}

} // namespace

RedundantTrimRule redundantTrimRuleOf(const input::ModelSnapshot& snapshot)
{
    const std::optional<input::ParamValue> value = ruleValue(snapshot);
    const bool isRollMoment =
        value && value->kind == input::ParamValue::Kind::Text && value->text == REDUNDANT_TRIM_ROLL_MOMENT;
    return isRollMoment ? RedundantTrimRule::RollMoment : RedundantTrimRule::LeastDeflection;
}

std::optional<std::string> redundantTrimRuleProblem(const input::ModelSnapshot& snapshot)
{
    const std::optional<input::ParamValue> value = ruleValue(snapshot);
    if (!value)
        return std::nullopt;
    const bool isText = value->kind == input::ParamValue::Kind::Text;
    if (isText && (value->text == REDUNDANT_TRIM_LEAST_DEFLECTION || value->text == REDUNDANT_TRIM_ROLL_MOMENT))
        return std::nullopt;
    const std::string found = isText                                            ? std::string(value->text)
                              : value->kind == input::ParamValue::Kind::Integer ? std::to_string(value->integer)
                                                                                : std::to_string(value->real);
    return base::concatenate(
        {"expected the model parameter ", REDUNDANT_TRIM_RULE_PARAMETER, " to be ", REDUNDANT_TRIM_LEAST_DEFLECTION,
         " (a redundant trim takes the smallest control surface deflections within their limits, the default) or ",
         REDUNDANT_TRIM_ROLL_MOMENT,
         " (the free control surfaces deflect in proportion to the square of their largest deflection times their "
         "roll moment coefficient), found ",
         found, "; give one of these two names, or remove the parameter"});
}

} // namespace oos::aero
