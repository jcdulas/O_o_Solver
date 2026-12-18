#include "oos/solutions/sol101/StaticSubcases.hpp"

#include "oos/assembly/constraints/RigidExpansion.hpp"
#include "oos/base/errors/ErrorMessage.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>
#include <string_view>

namespace oos::solutions
{

namespace
{

base::Diagnostic subcaseProblem(base::EntityId subcase, std::string code, std::string message)
{
    base::Diagnostic diagnostic;
    diagnostic.code = std::move(code);
    diagnostic.card = "SubcaseStart";
    diagnostic.id = subcase;
    diagnostic.message = std::move(message);
    return diagnostic;
}

StaticSubcase subcaseAtRow(const input::SubcaseTable& table, std::int64_t row, base::EntityId label,
                           base::EntityId tableId)
{
    StaticSubcase subcase;
    subcase.label = label;
    subcase.tableId = tableId;
    subcase.spc = table.selectedSetAtRow(row, "spc");
    subcase.mpc = table.selectedSetAtRow(row, "mpc");
    subcase.load = table.selectedSetAtRow(row, "load");
    subcase.temperatureLoad = table.selectedSetAtRow(row, "temperatureLoad");
    subcase.temperatureInitial = table.selectedSetAtRow(row, "temperatureInitial");
    subcase.deformation = table.deformationSetAtRow(row);
    subcase.contact = table.contactTableAtRow(row);
    subcase.nonStructuralMass = table.selectedSetAtRow(row, "nonStructMass");
    subcase.divergence = table.selectedSetAtRow(row, "divergenceSelection");
    subcase.complexMethod = table.selectedSetAtRow(row, "complexMethod");
    subcase.controlSchedule = table.selectedSetAtRow(row, "controlScheduleSelection");
    return subcase;
}

} // namespace

void refuseSelectedMassSets(std::span<const StaticSubcase> subcases, std::string_view where,
                            base::DiagnosticSink& sink)
{
    for (const StaticSubcase& subcase : subcases)
    {
        if (!subcase.nonStructuralMass)
            continue;
        base::Diagnostic diagnostic;
        diagnostic.severity = base::Severity::Error;
        diagnostic.code = "unsupported-selection";
        diagnostic.card = "SubcaseStart";
        diagnostic.id = subcase.label;
        diagnostic.field = "nonStructMass";
        diagnostic.message = base::concatenate(
            {"the selection of the non-structural mass set ", std::to_string(*subcase.nonStructuralMass),
             " (NonStructMassSelection) is not implemented for ", std::string(where),
             ": its mass would be left out; remove the selection, or give the mass in the properties of the "
             "elements"});
        sink.report(std::move(diagnostic));
    }
}

InitialStrainKey initialStrainKeyOf(const StaticSubcase& subcase)
{
    InitialStrainKey key;
    key.temperatureLoad = subcase.temperatureLoad;
    // TEMPERATURE(INITIAL) without TEMPERATURE(LOAD) makes no thermal strain (a rule of the input format).
    key.temperatureInitial = subcase.temperatureLoad ? subcase.temperatureInitial : std::nullopt;
    key.deformation = subcase.deformation;
    return key;
}

bool hasRigidGrowth(const input::ModelSnapshot& snapshot, const StaticSubcase& subcase)
{
    return initialStrainKeyOf(subcase).temperatureLoad && snapshot.hasTable(input::TableRole::RigidElements) &&
           assembly::hasRigidExpansion(snapshot.rigidElements());
}

std::unique_ptr<assembly::TemperatureField> initialStrainsOf(const input::ModelSnapshot& snapshot,
                                                             const input::PointIndex& points,
                                                             const InitialStrainKey& key, base::MemoryBudget& budget,
                                                             base::DiagnosticSink& sink)
{
    if (key.isEmpty())
        return nullptr;
    // A thermal load alone takes the constructor it always took (the same field, the same bits).
    if (!key.deformation)
        return std::make_unique<assembly::TemperatureField>(snapshot, points, *key.temperatureLoad,
                                                            key.temperatureInitial, budget, sink);
    return std::make_unique<assembly::TemperatureField>(snapshot, points, key.temperatureLoad, key.temperatureInitial,
                                                        key.deformation, budget, sink);
}

std::unique_ptr<assembly::TemperatureField> initialStrainsOf(const input::ModelSnapshot& snapshot,
                                                             const input::PointIndex& points,
                                                             const StaticSubcase& subcase, base::MemoryBudget& budget,
                                                             base::DiagnosticSink& sink)
{
    if (subcase.combinedStrains.empty())
        return initialStrainsOf(snapshot, points, initialStrainKeyOf(subcase), budget, sink);
    std::vector<assembly::TemperatureField::Term> terms; // bounded by the subcases of the deck
    for (const CombinedInitialStrains& term : subcase.combinedStrains)
        terms.push_back({term.factor, initialStrainsOf(snapshot, points, term.key, budget, sink)});
    return std::make_unique<assembly::TemperatureField>(std::move(terms));
}

namespace
{

// The initial strains of a SUBCOM from the subcases it combines: one term per key, with the sum of the coefficients
// of the subcases that have it (a term whose coefficients cancel is left out).
std::vector<CombinedInitialStrains> combinedStrainsOf(const StaticSubcase& combination,
                                                      const std::vector<StaticSubcase>& all)
{
    std::vector<CombinedInitialStrains> terms; // bounded by the subcases of the deck
    for (std::size_t t = 0; t < combination.combined.size(); ++t)
        for (const StaticSubcase& subcase : all)
        {
            if (subcase.label != combination.combined[t] || subcase.isCombination)
                continue;
            const InitialStrainKey key = initialStrainKeyOf(subcase);
            if (key.isEmpty())
                continue;
            const auto found = std::find_if(terms.begin(), terms.end(),
                                            [&](const CombinedInitialStrains& term) { return term.key == key; });
            if (found == terms.end())
                terms.push_back({combination.coefficients[t], key});
            else
                found->factor += combination.coefficients[t];
        }
    std::erase_if(terms, [](const CombinedInitialStrains& term) { return term.factor == 0.0; });
    return terms;
}

// The warning of a SUBCOM that selects a temperature or a deformation set itself, when the strains of that set are
// not those of the subcases it combines: its own selection is not read.
base::Diagnostic ownSelectionNotRead(const StaticSubcase& combination)
{
    std::string strains;
    for (const CombinedInitialStrains& term : combination.combinedStrains)
    {
        strains.append(strains.empty() ? "" : ", ").append(std::to_string(term.factor)).append(" times those of ");
        if (term.key.temperatureLoad)
            strains.append("the temperature set ").append(std::to_string(*term.key.temperatureLoad));
        if (term.key.temperatureLoad && term.key.deformation)
            strains.append(" and ");
        if (term.key.deformation)
            strains.append("the deformation set ").append(std::to_string(*term.key.deformation));
    }
    base::Diagnostic diagnostic = subcaseProblem(
        combination.label, "combination-own-initial-strains",
        base::concatenate(
            {"SubcaseCombination ", std::to_string(combination.label),
             " selects a temperature or an element deformation set (TemperatureSelection(LOAD), "
             "DeformationLoadSelection), itself or from the selections above the subcases: that selection is not "
             "read. The element results of a combination subtract the initial strains of the subcases it combines, "
             "each times its coefficient, so that they are the combination of the results of these subcases",
             strains.empty() ? " (here none: no subcase it combines has a thermal or deformation load)"
                             : base::concatenate({" (here ", strains, ")"}),
             "; to combine a thermal load, give it to a subcase and combine that subcase"}));
    diagnostic.card = "SubcaseCombination";
    diagnostic.severity = base::Severity::Warning;
    return diagnostic;
}

} // namespace

std::vector<StaticSubcase> staticSubcasesOf(const input::ModelSnapshot& snapshot,
                                            const std::vector<base::EntityId>& asked, base::DiagnosticSink& sink)
{
    std::vector<StaticSubcase> result; // bounded by the subcases of the deck
    if (!snapshot.hasTable(input::TableRole::Subcases))
    {
        // A snapshot without Case Control (built by hand): one subcase that selects nothing.
        result.push_back({});
        return result;
    }
    const input::SubcaseTable& table = snapshot.subcases();
    const std::span<const std::int32_t> ids = table.ids();
    const base::DictionaryView kinds = table.kinds();
    std::vector<StaticSubcase> all; // every SUBCASE and SUBCOM of the deck, in order
    bool hasGlobal = false;
    std::int64_t globalRow = -1;
    for (std::int64_t row = 0; row < table.rowCount(); ++row)
    {
        const std::string_view kind = kinds[row];
        const base::EntityId id = ids[static_cast<std::size_t>(row)];
        if (kind == "global")
        {
            hasGlobal = true;
            globalRow = row;
            continue;
        }
        if (kind == "subcase")
        {
            all.push_back(subcaseAtRow(table, row, id, id));
            continue;
        }
        if (kind == "auxiliary")
            continue; // AUXCASE: a subcase of an auxiliary model (SOL 200 shape basis), not a static load case
        if (kind == "subcaseCombination")
        {
            StaticSubcase combination = subcaseAtRow(table, row, id, id);
            combination.isCombination = true;
            const input::SubcaseTable::Combination terms = table.combinationAtRow(row);
            if (terms.subcases.empty())
            {
                sink.report(subcaseProblem(
                    id, "subcase-combination-without-terms",
                    base::concatenate({"SubcaseCombination ", std::to_string(id),
                                       " gives no subcases to combine (no SubcaseCombinationFactors, or a "
                                       "subcasesTable without combined_subcases); write its "
                                       "SubcaseCombinationFactors coefficients"})));
                continue;
            }
            combination.combined.assign(terms.subcases.begin(), terms.subcases.end());
            combination.coefficients.assign(terms.coefficients.begin(), terms.coefficients.end());
            all.push_back(std::move(combination));
            continue;
        }
        sink.report(subcaseProblem(
            id, "unsupported-subcase",
            base::concatenate({"subcase ", std::to_string(id), " is a ", kind,
                               ", which this version does not solve (SubcaseStart and SubcaseCombination are); "
                               "remove it or ask for the other subcases"})));
    }
    if (all.empty() && hasGlobal)
        all.push_back(subcaseAtRow(table, globalRow, SUBCASE_OF_A_DECK_WITHOUT_SUBCASES, GLOBAL_SUBCASE));

    const auto find = [&](base::EntityId label) -> const StaticSubcase*
    {
        for (const StaticSubcase& subcase : all)
            if (subcase.label == label)
                return &subcase;
        return nullptr;
    };
    // The SUBCOM terms must be SUBCASEs of the deck.
    for (const StaticSubcase& subcase : all)
        for (const base::EntityId term : subcase.combined)
        {
            const StaticSubcase* found = find(term);
            if (found == nullptr || found->isCombination)
                sink.report(subcaseProblem(subcase.label, "subcase-combination-unknown-term",
                                           base::concatenate({"SubcaseCombination ", std::to_string(subcase.label),
                                                              " combines subcase ", std::to_string(term),
                                                              ", which is not a SubcaseStart of the deck; correct "
                                                              "the SubcaseCombinationFactors or the subcase "
                                                              "order"})));
        }
    // A SUBCOM has the initial strains of the subcases it combines, each times its coefficient, as it has their
    // displacements: its stresses are Σ c σ_i only when the strain they subtract is Σ c ε0_i. The sets it selects
    // itself would subtract strains its displacements do not hold (or, combined by another coefficient than 1, not
    // by that much): they are dropped, with a warning unless they amount to the same strains.
    for (std::size_t s = 0; s < all.size(); ++s)
    {
        if (!all[s].isCombination)
            continue;
        std::vector<CombinedInitialStrains> strains = combinedStrainsOf(all[s], all);
        const InitialStrainKey own = initialStrainKeyOf(all[s]);
        all[s].combinedStrains = std::move(strains);
        const std::vector<CombinedInitialStrains>& combined = all[s].combinedStrains;
        const bool isTheSame = combined.size() == 1 && combined.front().key == own && combined.front().factor == 1.0;
        if (!own.isEmpty() && !isTheSame)
            sink.report(ownSelectionNotRead(all[s]));
        all[s].dropInitialStrains();
    }
    if (asked.empty())
        return all;
    std::vector<base::EntityId> wanted; // bounded by the subcases of the deck
    for (const base::EntityId label : asked)
    {
        const StaticSubcase* subcase = find(label);
        if (subcase == nullptr)
            throw std::invalid_argument(base::concatenate(
                {"subcases: expected subcases of the Case Control of the model, found ", std::to_string(label),
                 "; ask for one of the SubcaseStart or SubcaseCombination IDs of the deck (or 1 "
                 "for a "
                 "deck without SubcaseStart)"}));
        for (const base::EntityId term : subcase->combined)
            if (std::find(wanted.begin(), wanted.end(), term) == wanted.end() &&
                std::find(asked.begin(), asked.end(), term) == asked.end())
                wanted.push_back(term);
        if (std::find(wanted.begin(), wanted.end(), label) == wanted.end())
            wanted.push_back(label);
    }
    for (const base::EntityId label : wanted)
        if (const StaticSubcase* subcase = find(label))
            result.push_back(*subcase);
    return result;
}

} // namespace oos::solutions
