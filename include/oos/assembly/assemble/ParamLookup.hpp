#pragma once

#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/input/tables/ParamTable.hpp"

#include <cstdint>
#include <optional>
#include <string>

namespace oos::assembly
{

// The PARAM values the assembly and the solution sequences read, by their neutral names ("WeightToMass"), with the rule
// of every reader: a Case Control PARAM
// of the subcase overrides the Bulk Data one (ParamTable::find); `params` may be null (a snapshot without the table:
// the format's defaults apply); a value that is not what the PARAM expects stops the run (refuseParam): a default
// taken in the place of a value the user wrote would give results the user did not ask for.

// A real PARAM (an integer value is accepted and converted, so that "PARAM,WeightToMass,1" is read as 1.0 for
// WeightToMass).
[[nodiscard]] std::optional<double> findRealParam(const input::ParamTable* params, const std::string& name,
                                                  std::optional<std::int32_t> subcase, base::DiagnosticSink& sink);

// An integer PARAM.
[[nodiscard]] std::optional<std::int32_t> findIntegerParam(const input::ParamTable* params, const std::string& name,
                                                           std::optional<std::int32_t> subcase,
                                                           base::DiagnosticSink& sink);

// Stops the run on a PARAM whose value is not what `expected` says ("an integer", "a positive real number"): reports
// the Error "bad-param" to `sink`, for the callers that keep the diagnostics of a run that failed, and throws
// base::SolverError with the same message. `found` says what was given ("the text \"Yes\"", "-1"); empty when the
// caller does not have it.
[[noreturn]] void refuseParam(base::DiagnosticSink& sink, const std::string& name, const std::string& expected,
                              const std::string& found = {});

// What a PARAM value is, for the message of refuseParam: "the text \"Yes\"", "the integer 3", "the real number 0.5".
[[nodiscard]] std::string describeParamValue(const input::ParamValue& value);

} // namespace oos::assembly
