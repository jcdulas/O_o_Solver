#include "oos/aero/divergence/DivergenceCase.hpp"

#include "oos/base/errors/ErrorMessage.hpp"

#include <algorithm>
#include <array>
#include <span>
#include <string>
#include <string_view>

namespace oos::aero
{

namespace
{

constexpr const char* CARD = "AeroDivergence";
constexpr const char* METHOD_CARD = "ComplexEigenMethod";

base::Diagnostic divergenceProblem(std::int32_t setId, std::string code, std::string message)
{
    base::Diagnostic diagnostic;
    diagnostic.code = std::move(code);
    diagnostic.card = CARD;
    diagnostic.id = setId;
    diagnostic.message = std::move(message);
    return diagnostic;
}

// The methods of a ComplexEigenMethod by their neutral names, in the order of their codes in the card table
// (O_o_Model's ComplexMethod: INV, HESS, CLAN, IRAM, DET).
constexpr std::array<std::string_view, 5> METHOD_NAMES = {"InverseIteration", "HessenbergMethod", "ComplexLanczos",
                                                          "ImplicitRestartedArnoldi", "DeterminantMethod"};

// The neutral name of the method of a row; empty for a blank or a code this version does not know.
std::string methodNameAt(const base::ContractReader& reader, std::int64_t row)
{
    constexpr const char* COLUMN = "methodName";
    if (!reader.hasColumn(COLUMN) || !reader.validity(COLUMN).isValid(row))
        return {};
    const std::uint8_t code =
        reader.values<std::uint8_t>(COLUMN, base::NullPolicy::Allow)[static_cast<std::size_t>(row)];
    return code < METHOD_NAMES.size() ? std::string(METHOD_NAMES[code]) : std::string();
}

// The number of roots a row of the ComplexEigenMethod table asks for: the sum of those of its search regions (NDj, the
// lines after the first: the block Lanczos method gives its number there) when it has regions, otherwise ND0; 0 when
// blank.
std::int32_t wantedRootsAt(const base::ContractReader& reader, std::int64_t row)
{
    constexpr const char* REGION_WANTED = "desiredModeCount";
    if (reader.hasColumn(REGION_WANTED))
    {
        const std::span<const std::int32_t> regions =
            reader.lists<std::int32_t>(REGION_WANTED, base::NullPolicy::Allow)[row];
        if (!regions.empty())
        {
            std::int32_t sum = 0;
            for (const std::int32_t wanted : regions)
                sum += std::max(wanted, 0);
            return sum;
        }
    }
    constexpr const char* WANTED = "desiredModeCount0";
    if (reader.hasColumn(WANTED) && reader.validity(WANTED).isValid(row))
        return reader.values<std::int32_t>(WANTED, base::NullPolicy::Allow)[static_cast<std::size_t>(row)];
    return 0;
}

// The ComplexEigenMethod `methodId` of the snapshot into `divergence`: its method and its number of roots wanted
// (wantedRootsAt; 0 asks for none more than the AeroDivergence). False, reported, when the model has no such card.
bool takeMethod(const input::ModelSnapshot& snapshot, std::int32_t methodId, DivergenceCase& divergence,
                base::DiagnosticSink& sink)
{
    const input::CardTable* table = snapshot.findAeroCardTable(METHOD_CARD);
    const std::span<const std::int32_t> ids = table == nullptr ? std::span<const std::int32_t>{} : table->ids();
    const auto found = std::find(ids.begin(), ids.end(), methodId);
    if (found == ids.end())
    {
        base::Diagnostic diagnostic;
        diagnostic.code = "divergence-method-missing";
        diagnostic.card = METHOD_CARD;
        diagnostic.id = methodId;
        diagnostic.message = base::concatenate(
            {"subcase ", std::to_string(divergence.subcase), " selects ", METHOD_CARD, " ", std::to_string(methodId),
             " (ComplexEigenMethodSelection) for its divergence analysis, which the model does not have; add the "
             "card, or correct the selection"});
        sink.report(std::move(diagnostic));
        return false;
    }
    const base::ContractReader& reader = table->reader();
    const auto row = static_cast<std::int64_t>(found - ids.begin());
    divergence.methodId = methodId;
    divergence.methodName = methodNameAt(reader, row);
    const std::int32_t wanted = wantedRootsAt(reader, row);
    divergence.extractedCount = std::max(divergence.rootCount, static_cast<std::size_t>(std::max(wanted, 0)));
    return true;
}

} // namespace

std::optional<DivergenceCase> DivergenceCase::forSet(const input::ModelSnapshot& snapshot, base::EntityId subcase,
                                                     std::int32_t setId, std::optional<std::int32_t> methodId,
                                                     base::DiagnosticSink& sink)
{
    const std::string name = base::concatenate({CARD, " ", std::to_string(setId)});
    const input::CardTable* table = snapshot.findAeroCardTable(CARD);
    const std::span<const std::int32_t> ids = table == nullptr ? std::span<const std::int32_t>{} : table->ids();
    const auto found = std::find(ids.begin(), ids.end(), setId);
    if (found == ids.end())
    {
        sink.report(divergenceProblem(
            setId, "divergence-set-missing",
            base::concatenate({"subcase ", std::to_string(subcase), " selects ", name,
                               " (DivergenceSelection), which the model does not have; add the card, or correct "
                               "the selection"})));
        return std::nullopt;
    }
    const base::ContractReader& reader = table->reader();
    if (!reader.hasColumn("rootCount") || !reader.hasColumn("machNumbers"))
    {
        sink.report(divergenceProblem(
            setId, "divergence-card-fields",
            base::concatenate({name, ": expected the columns rootCount and machNumbers in the card table, found a "
                                     "table without them; build the model with a version of O_o_Model that gives "
                                     "the fields of the card"})));
        return std::nullopt;
    }
    const auto row = static_cast<std::int64_t>(found - ids.begin());
    DivergenceCase divergence;
    divergence.setId = setId;
    divergence.subcase = subcase;
    divergence.rootCount = static_cast<std::size_t>(
        std::max<std::int32_t>(1, reader.values<std::int32_t>("rootCount")[static_cast<std::size_t>(row)]));
    divergence.extractedCount = divergence.rootCount;
    const std::span<const double> machs = reader.lists<double>("machNumbers")[row];
    divergence.machs.assign(machs.begin(), machs.end());
    if (methodId && !takeMethod(snapshot, *methodId, divergence, sink))
        return std::nullopt;
    // The doublet lattice at k = 0 below Mach 1, the panels of constant pressure above; the linearised flow has no
    // solution at Mach 1.
    for (const double mach : divergence.machs)
        if (!(mach >= 0.0) || mach == 1.0)
            sink.report(divergenceProblem(
                setId, "divergence-mach",
                base::concatenate({name, ": expected Mach numbers of 0 or more, other than 1 (the doublet-lattice "
                                         "method below Mach 1, the panels of constant pressure above), found ",
                                   std::to_string(mach), "; remove it from the card"})));
    return divergence;
}

} // namespace oos::aero
