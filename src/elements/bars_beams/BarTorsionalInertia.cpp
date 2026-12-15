#include "oos/elements/bars_beams/BarTorsionalInertia.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/input/contract/TableRole.hpp"
#include "oos/input/tables/ParamTable.hpp"

namespace oos::elements
{

namespace
{

std::optional<input::ParamValue> givenValue(const input::ModelSnapshot& snapshot)
{
    if (!snapshot.hasTable(input::TableRole::Params))
        return std::nullopt;
    return snapshot.params().find(BAR_TORSIONAL_INERTIA_PARAMETER);
}

} // namespace

TorsionalInertia barTorsionalInertiaOf(const input::ModelSnapshot& snapshot)
{
    const std::optional<input::ParamValue> value = givenValue(snapshot);
    const bool isPolar =
        value && value->kind == input::ParamValue::Kind::Text && value->text == BAR_TORSIONAL_INERTIA_POLAR;
    return isPolar ? TorsionalInertia::Polar : TorsionalInertia::None;
}

std::optional<std::string> barTorsionalInertiaProblem(const input::ModelSnapshot& snapshot)
{
    const std::optional<input::ParamValue> value = givenValue(snapshot);
    if (!value)
        return std::nullopt;
    const bool isText = value->kind == input::ParamValue::Kind::Text;
    if (isText && (value->text == BAR_TORSIONAL_INERTIA_NONE || value->text == BAR_TORSIONAL_INERTIA_POLAR))
        return std::nullopt;
    return base::concatenate({"expected the model parameter ", BAR_TORSIONAL_INERTIA_PARAMETER, " to be ",
                              BAR_TORSIONAL_INERTIA_NONE, " (no inertia of a Bar2 about its axis, the default) or ",
                              BAR_TORSIONAL_INERTIA_POLAR, " (that of its section, as a Beam2), found ",
                              isText ? std::string(value->text) : std::string("a number"),
                              "; give one of these two names, or remove the parameter"});
}

} // namespace oos::elements
