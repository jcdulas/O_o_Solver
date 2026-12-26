#pragma once

#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <optional>
#include <string>

namespace oos::solutions
{

// The problem of the model parameter GlueMethod (input::GlueMethod), or nothing: a value that is not one of its two
// names; an interface layer, asked for or the default of the formulation, for a contact a subcase selects in a snapshot
// that lacks the surfaces of the bodies (contactFacesTable).
[[nodiscard]] std::optional<std::string> glueMethodProblem(const input::ModelSnapshot& snapshot);

} // namespace oos::solutions
