#pragma once

#include "oos/base/diagnostics/Diagnostic.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/ids/EntityId.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace oos::aero
{

// The divergence analysis of a subcase of a static aeroelastic analysis: the AeroDivergence card its Case Control
// selects (DivergenceSelection = n), which gives the Mach numbers to analyse and how many of the lowest divergence
// dynamic pressures to give at each (rootCount, NROOT); and the ComplexEigenMethod its ComplexEigenMethodSelection
// selects, when it has one, whose number of roots wanted (ND0, or on its search regions the NDj) the analysis finds
// when it asks for more: the eigenvalue problem gives that many roots of smallest modulus, real or complex, beside the
// rootCount lowest divergences.
struct DivergenceCase
{
    std::int32_t setId = 0;
    base::EntityId subcase = 1;
    std::size_t rootCount = 1;
    std::size_t extractedCount = 1; // the roots found at each Mach number: rootCount, or those the method asks for
    std::vector<double> machs;      // in the order of the card
    std::int32_t methodId = 0;      // the ComplexEigenMethod; 0 without one
    std::string methodName; // its method by its neutral name (HessenbergMethod...); the roots are found the same way

    // The AeroDivergence `setId` of the snapshot for `subcase`, with the ComplexEigenMethod `methodId` its subcase
    // selects (none: nullopt). Reports to `sink` (errors `divergence-set-missing`, `divergence-card-fields`,
    // `divergence-mach`, `divergence-method-missing`): no such card, a card table without its fields (an O_o_Model that
    // gives the card by its ID only), a Mach number that is not subsonic, a method the model does not have; nothing is
    // returned for the first two and the last.
    [[nodiscard]] static std::optional<DivergenceCase> forSet(const input::ModelSnapshot& snapshot,
                                                              base::EntityId subcase, std::int32_t setId,
                                                              std::optional<std::int32_t> methodId,
                                                              base::DiagnosticSink& sink);
};

} // namespace oos::aero
