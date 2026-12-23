#pragma once

#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <optional>
#include <string>
#include <string_view>

namespace oos::solutions
{

// The problem of the model parameter GlueMethod (input::GlueMethod), or nothing: a value that is not one of its two
// names; an interface layer, asked for or the default of the formulation, for a contact a subcase selects in a snapshot
// that lacks the surfaces of the bodies (contactFacesTable).
[[nodiscard]] std::optional<std::string> glueMethodProblem(const input::ModelSnapshot& snapshot);

// Whether an interface layer holds some faces of the model.
[[nodiscard]] bool hasGlueLayer(const input::ModelSnapshot& snapshot) noexcept;

// The interface layer couples the elements of two bodies, so the analyses that take a model apart, or that derive its
// matrices element by element, do not carry it yet: throws SolverError naming `path` ("the condensed path") when the
// model has one. That holds for a layer the model has by the default of its formulation too: such an analysis never
// ties the points instead by itself, since the same model would then have other results on another path.
void refuseGlueLayerOn(const input::ModelSnapshot& snapshot, std::string_view path);

} // namespace oos::solutions
