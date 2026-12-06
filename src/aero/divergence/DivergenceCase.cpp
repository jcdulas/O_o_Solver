#include "oos/aero/divergence/DivergenceCase.hpp"

#include "oos/base/errors/ErrorMessage.hpp"

#include <algorithm>
#include <string>

namespace oos::aero
{

namespace
{

constexpr const char* CARD = "AeroDivergence";

base::Diagnostic divergenceProblem(std::int32_t setId, std::string code, std::string message)
{
    base::Diagnostic diagnostic;
    diagnostic.code = std::move(code);
    diagnostic.card = CARD;
    diagnostic.id = setId;
    diagnostic.message = std::move(message);
    return diagnostic;
}

} // namespace

std::optional<DivergenceCase> DivergenceCase::forSet(const input::ModelSnapshot& snapshot, base::EntityId subcase,
                                                     std::int32_t setId, base::DiagnosticSink& sink)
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
    const std::span<const double> machs = reader.lists<double>("machNumbers")[row];
    divergence.machs.assign(machs.begin(), machs.end());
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
