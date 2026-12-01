#pragma once

#include "oos/api/AutomaticUnits.hpp"
#include "oos/api/ModelInput.hpp"
#include "oos/api/Optimization.hpp"

#include <memory>
#include <optional>
#include <string>

namespace oor::api { class Deck; }
namespace oos::input { class ModelSnapshot; }

namespace oos::api
{
struct DeckOptions
{
    // The members have initialisers so that a caller may name some of them only ({.condensation = true}) without a
    // warning of the compiler about the others.
    std::string elementFormulation{}; // Empty uses the deck's selection.
    bool condensation = false;      // Include the component and interface tables.
    // The geometry declarations of the program for MixedHybridFormulation (ModelInput::FormulationGeometryLists: the
    // smooth, sharp and raw edges, the mesh lines, and the normals of the surface where the program knows them), added
    // to those of the cards of the deck; where both name the same edge, mesh line or grid point, these win. Empty:
    // the cards of the deck alone. Lists that are all empty say that the model was prepared, as the model parameter
    // GeometryDeclarations does.
    std::optional<ModelInput::FormulationGeometryLists> formulationGeometry{};
};

// Build an independent analysis snapshot. Arrow release callbacks retain the exported columns;
// the caller may edit or release its deck once the snapshot has been built.
[[nodiscard]] std::shared_ptr<const input::ModelSnapshot> modelFromDeck(
    const std::shared_ptr<oor::api::Deck>& deck, const DeckOptions& options = {});
// The automatic units of a snapshot built from `deck` with DeckOptions::condensation (AutomaticUnits.hpp): the solver
// cuts the model along the elimination tree of its stiffness, the deck is asked what each unit holds, its boundary
// and its revision stamp. Give the result to CondensationSettings::unitSet of the analyses of that snapshot, or of
// another snapshot of the same deck (prepareOptimization builds its own): the units name their elements, and outlive
// the snapshot. Its summary() says what the dissection found. Throws as AutomaticUnits and its unitsFrom.
[[nodiscard]] std::shared_ptr<const ModelUnits> automaticUnitsOf(const std::shared_ptr<oor::api::Deck>& deck,
                                                                 const input::ModelSnapshot& snapshot,
                                                                 const AutomaticUnitSettings& settings = {});
// Prepare once and retain each evaluated point for subsequent derivative requests.
[[nodiscard]] std::shared_ptr<OptimizationProblem> prepareOptimization(const std::shared_ptr<oor::api::Deck>& deck,
                                                                       OptimizationSettings settings = {},
                                                                       const DeckOptions& options = {},
                                                                       OptimizationInput declarations = {});
} // namespace oos::api
