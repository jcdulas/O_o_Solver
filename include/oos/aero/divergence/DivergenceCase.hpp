#pragma once

#include "oos/base/diagnostics/Diagnostic.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/ids/EntityId.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace oos::aero
{

// The divergence analysis of a subcase of a static aeroelastic analysis: the AeroDivergence card its Case Control
// selects (DivergenceSelection = n), which gives the Mach numbers to analyse and how many of the lowest divergence
// dynamic pressures to give at each.
struct DivergenceCase
{
    std::int32_t setId = 0;
    base::EntityId subcase = 1;
    std::size_t rootCount = 1;
    std::vector<double> machs; // in the order of the card

    // The AeroDivergence `setId` of the snapshot for `subcase`. Reports to `sink` (errors `divergence-set-missing`,
    // `divergence-card-fields`, `divergence-mach`): no such card, a card table without its fields (an O_o_Model that
    // gives the card by its ID only), a Mach number that is not subsonic; nothing is returned for the first two.
    [[nodiscard]] static std::optional<DivergenceCase> forSet(const input::ModelSnapshot& snapshot,
                                                              base::EntityId subcase, std::int32_t setId,
                                                              base::DiagnosticSink& sink);
};

} // namespace oos::aero
