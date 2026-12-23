#pragma once

#include "oos/input/tables/ParamTable.hpp"

#include <string_view>

namespace oos::input
{

// The formulation chosen for a whole model (elements/core/ElementFormulation.hpp says what each one is). The names are
// here because the snapshot reads the choice too: the glued contact of a model in MixedHybridFormulation is made
// another way than that of a classic one (GlueLayerTable, glueMethodOf).
inline constexpr std::string_view MODEL_FORMULATION_PARAMETER = "ElementFormulation";
inline constexpr std::string_view MIXED_HYBRID_FORMULATION = "MixedHybridFormulation";

// Whether a model is computed in MixedHybridFormulation: `chosen`, the choice of the program that builds the snapshot
// (empty: none), else the model parameter ElementFormulation of `params` (null: no table). A wrong choice is none here;
// elements::ElementRegistry reports it.
[[nodiscard]] bool isMixedHybridChosen(std::string_view chosen, const ParamTable* params);

} // namespace oos::input
