#include "oos/input/tables/ModelFormulation.hpp"

#include <optional>

namespace oos::input
{

bool isMixedHybridChosen(std::string_view chosen, const ParamTable* params)
{
    if (!chosen.empty())
        return chosen == MIXED_HYBRID_FORMULATION;
    const std::optional<ParamValue> value =
        params != nullptr ? params->find(MODEL_FORMULATION_PARAMETER) : std::nullopt;
    return value && value->kind == ParamValue::Kind::Text && value->text == MIXED_HYBRID_FORMULATION;
}

} // namespace oos::input
