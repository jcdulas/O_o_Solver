#include "oos/assembly/assemble/ParamLookup.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"

namespace oos::assembly
{

void refuseParam(base::DiagnosticSink& sink, const std::string& name, const std::string& expected,
                 const std::string& found)
{
    base::Diagnostic diagnostic;
    diagnostic.severity = base::Severity::Error;
    diagnostic.code = "bad-param";
    diagnostic.card = base::concatenate({"Parameter ", name});
    diagnostic.message =
        base::concatenate({"Parameter ", name, ": expected ", expected, found.empty() ? "" : ", found ", found,
                           "; correct the value or remove the parameter to take its default (the run stops: an "
                           "invalid value is not replaced by the default)"});
    sink.report(diagnostic);
    throw base::SolverError(base::formatDiagnostic(diagnostic));
}

std::string describeParamValue(const input::ParamValue& value)
{
    switch (value.kind)
    {
    case input::ParamValue::Kind::Integer:
        return base::concatenate({"the integer ", std::to_string(value.integer)});
    case input::ParamValue::Kind::Real:
        return base::concatenate({"the real number ", std::to_string(value.real)});
    case input::ParamValue::Kind::Text:
        break;
    }
    return base::concatenate({"the text \"", std::string(value.text), "\""});
}

std::optional<double> findRealParam(const input::ParamTable* params, const std::string& name,
                                    std::optional<std::int32_t> subcase, base::DiagnosticSink& sink)
{
    if (params == nullptr)
        return std::nullopt;
    const std::optional<input::ParamValue> value = params->find(name, subcase);
    if (!value)
        return std::nullopt;
    if (value->kind == input::ParamValue::Kind::Real)
        return value->real;
    if (value->kind == input::ParamValue::Kind::Integer)
        return static_cast<double>(value->integer);
    refuseParam(sink, name, "a real number", describeParamValue(*value));
}

std::optional<std::int32_t> findIntegerParam(const input::ParamTable* params, const std::string& name,
                                             std::optional<std::int32_t> subcase, base::DiagnosticSink& sink)
{
    if (params == nullptr)
        return std::nullopt;
    const std::optional<input::ParamValue> value = params->find(name, subcase);
    if (!value)
        return std::nullopt;
    if (value->kind == input::ParamValue::Kind::Integer)
        return value->integer;
    refuseParam(sink, name, "an integer", describeParamValue(*value));
}

} // namespace oos::assembly
