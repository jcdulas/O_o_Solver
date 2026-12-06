#pragma once

#include "oos/aero/trim/TrimSystem.hpp"
#include "oos/base/diagnostics/Diagnostic.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/ids/EntityId.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace oos::aero
{

// The schedule of one control surface (an AeroControlSchedule card): its deflection, in radians, at the angles of
// attack (radians) and the Mach numbers of its two AeroFactorList cards, a table with the angles varying fastest (the
// first deflections are those of the first Mach number). A card without a list of angles is a schedule over the Mach
// number alone, one without a list of Mach numbers over the angle of attack alone.
struct ControlSchedule
{
    std::int32_t surfaceId = 0;      // the AeroControlSurface it schedules
    std::vector<double> angles;      // increasing; empty: none
    std::vector<double> machs;       // increasing; empty: none
    std::vector<double> deflections; // max(1, angles) × max(1, machs) values

    // The schedule at one Mach number, for the variable `variable` of a trim case: the deflections of each angle,
    // linear in the Mach number between the two listed ones around it (of the first two, or the last two, beyond the
    // list: `isExtrapolated` is then set).
    [[nodiscard]] TrimSchedule atMach(double mach, std::size_t variable, bool& isExtrapolated) const;
};

// The control surface schedules of a subcase of a static aeroelastic analysis: the AeroControlSchedule cards of the set
// its Case Control selects (ControlScheduleSelection = n), one per scheduled control surface.
class ControlSchedules
{
public:
    // The schedules of set `setId` for `subcase`. Reports to `sink` (errors `schedule-set-missing`,
    // `schedule-card-fields`, `schedule-list`): no card of the set, a card table without its fields (an O_o_Model that
    // gives the cards by their ID only), a list that is missing, not increasing or shorter than two numbers, a table of
    // deflections that is not one per angle and Mach number. A card with an error is left out.
    [[nodiscard]] static std::vector<ControlSchedule> forSet(const input::ModelSnapshot& snapshot,
                                                             base::EntityId subcase, std::int32_t setId,
                                                             base::DiagnosticSink& sink);
};

} // namespace oos::aero
