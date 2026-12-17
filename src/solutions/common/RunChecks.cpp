#include "oos/solutions/common/RunChecks.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/base/errors/UnsupportedCardError.hpp"

#include <array>
#include <cstddef>
#include <cstdio>
#include <map>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace oos::solutions
{

namespace
{

// The other cards a line names when one problem is that of several of them.
constexpr std::size_t MAX_NAMED_CARDS = 5;

// One problem of a model: the same words, on the same field, of one card or of several. A wrong property is found by
// each of the elements that have it.
struct Problem
{
    base::Diagnostic first;
    std::vector<base::EntityId> others; // bounded by the cards of the model
};

// The problems of `diagnostics` of severity Error, in the order of their first card.
[[nodiscard]] std::vector<Problem> problemsOf(const std::vector<base::Diagnostic>& diagnostics)
{
    std::vector<Problem> problems; // bounded by the diagnostics
    std::map<std::array<std::string_view, 4>, std::size_t> places;
    for (const base::Diagnostic& diagnostic : diagnostics)
    {
        if (diagnostic.severity != base::Severity::Error)
            continue;
        const auto [place, isNew] = places.try_emplace(
            {diagnostic.code, diagnostic.card, diagnostic.field, diagnostic.message}, problems.size());
        if (isNew)
            problems.push_back({diagnostic, {}});
        else
            problems[place->second].others.push_back(diagnostic.id);
    }
    return problems;
}

// The list of the problems, one to a line, LISTED_PROBLEM_COUNT at most.
[[nodiscard]] std::string listOf(const std::vector<Problem>& problems)
{
    std::string text;
    for (std::size_t i = 0; i < problems.size() && i < LISTED_PROBLEM_COUNT; ++i)
    {
        const Problem& problem = problems[i];
        text.append("\n  ").append(base::formatDiagnostic(problem.first));
        if (problem.others.empty())
            continue;
        text.append(" (the same for ")
            .append(std::to_string(problem.others.size()))
            .append(" other ")
            .append(problem.first.card)
            .append(":");
        for (std::size_t k = 0; k < problem.others.size() && k < MAX_NAMED_CARDS; ++k)
            text.append(k == 0 ? " " : ", ").append(std::to_string(problem.others[k]));
        text.append(problem.others.size() > MAX_NAMED_CARDS ? ", ...)" : ")");
    }
    if (problems.size() > LISTED_PROBLEM_COUNT)
        text.append("\n  and ").append(std::to_string(problems.size() - LISTED_PROBLEM_COUNT)).append(" more");
    return text;
}

} // namespace

void stopOnErrors(const base::DiagnosticSink& sink, const std::string& stage)
{
    if (!sink.hasErrors())
        return;
    const std::vector<base::Diagnostic> diagnostics = sink.diagnostics();
    const std::vector<Problem> problems = problemsOf(diagnostics);
    std::string text =
        base::concatenate({"the model has ", std::to_string(problems.size()), " problem",
                           problems.size() == 1 ? " that stops" : "s that stop", " the analysis before ", stage, ":"});
    text.append(listOf(problems)).append("\ncorrect them in the model and run again");
    throw base::SolverError(text);
}

void reportSupport(const input::ModelSnapshot& snapshot, const elements::ElementRegistry& registry,
                   AnalysisKind analysis, base::DiagnosticSink& sink, bool usesAeroTransfer)
{
    const base::SupportReport report =
        checkSupport(snapshot, registry, analysis, usesAeroTransfer, snapshot.hasMaterialsAtTemperature());
    for (const base::Diagnostic& diagnostic : report.ignored)
        sink.report(diagnostic);
    if (report.isComplete())
        return;
    std::string message = base::concatenate(
        {"the model uses ", std::to_string(report.refusals.size()), " card", report.refusals.size() == 1 ? "" : "s",
         " or field", report.refusals.size() == 1 ? "" : "s", " that this version of O_o_Solver does not support:"});
    message.append(listOf(problemsOf(report.refusals)));
    throw base::UnsupportedCardError(message);
}

void reportKeptPivots(const linalg::PivotDiagnostics& pivots, const linalg::EquationNamer& namer,
                      base::EntityId subcase, base::DiagnosticSink& sink)
{
    if (!pivots.hasIssues())
        return;
    // MaxDiagonalRatio as the SingularityError of a stopping policy writes it (PivotDiagnostics::enforce).
    constexpr std::size_t RATIO_TEXT_SIZE = 32;
    char ratio[RATIO_TEXT_SIZE];
    std::snprintf(ratio, sizeof(ratio), "%.3e", pivots.maxRatio());
    base::Diagnostic diagnostic;
    diagnostic.severity = base::Severity::Warning;
    diagnostic.code = "max-diagonal-ratio-exceeded";
    diagnostic.card = "SubcaseStart";
    diagnostic.id = subcase;
    diagnostic.field = "SingularityBailOut";
    diagnostic.message = base::concatenate(
        {std::to_string(pivots.issueCount()),
         " pivots of the stiffness fail the factor diagonal ratio test (above MaxDiagonalRatio = ", ratio,
         ", or negative) and PARAM SingularityBailOut -1 keeps the factor, so the results near these DOFs may be "
         "inaccurate:\n",
         pivots.describe(namer),
         "constrain the mechanisms at these DOFs (SinglePointConstr, AutoSingularityConstr), or check the "
         "connections and the properties there"});
    sink.report(std::move(diagnostic));
}

} // namespace oos::solutions
