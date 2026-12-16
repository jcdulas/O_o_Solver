#include "oos/solutions/sol101/EigenPreloads.hpp"

#include "oos/assembly/assemble/MassAssembler.hpp"
#include "oos/base/arrow/ContractReader.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/input/tables/ParamTable.hpp"

#include <stdexcept>
#include <string>
#include <utility>

namespace oos::solutions
{

namespace
{

// The columns of subcasesTable.
constexpr const char* LOAD_COLUMN = "staticSubcaseSelection";
constexpr const char* CONSTANT_COLUMN = "preloadSubcaseSelection";

std::optional<base::EntityId> selectedSubcase(const base::ContractReader& reader, std::int64_t row, const char* column)
{
    if (!reader.hasColumn(column) || !reader.validity(column).isValid(row))
        return std::nullopt;
    return reader.values<std::int32_t>(column, base::NullPolicy::Allow)[static_cast<std::size_t>(row)];
}

constexpr std::string_view YES = "Yes";
constexpr std::string_view NO = "No";

std::optional<input::ParamValue> followerParameter(const input::ModelSnapshot& snapshot)
{
    if (!snapshot.hasTable(input::TableRole::Params))
        return std::nullopt;
    return snapshot.params().find(FOLLOWER_STIFFNESS_PARAMETER);
}

// An information about the preload of a static subcase; `text` follows its number.
base::Diagnostic preloadNote(base::EntityId subcase, std::string code, const char* text)
{
    base::Diagnostic diagnostic;
    diagnostic.severity = base::Severity::Information;
    diagnostic.code = std::move(code);
    diagnostic.card = "SubcaseStart";
    diagnostic.id = subcase;
    diagnostic.message = base::concatenate({"the preload of subcase ", std::to_string(subcase), text});
    return diagnostic;
}

} // namespace

PreloadSelection preloadSelectionOf(const input::ModelSnapshot& snapshot, base::EntityId tableId)
{
    PreloadSelection selection;
    if (!snapshot.hasTable(input::TableRole::Subcases))
        return selection;
    const input::SubcaseTable& table = snapshot.subcases();
    const std::int64_t row = table.findRow(tableId);
    if (row < 0)
        return selection;
    selection.load = selectedSubcase(table.reader(), row, LOAD_COLUMN);
    selection.constant = selectedSubcase(table.reader(), row, CONSTANT_COLUMN);
    return selection;
}

std::optional<std::size_t> findPreloadSubcase(std::span<const StaticSubcase> deck, base::EntityId label,
                                              base::EntityId eigenSubcase, base::DiagnosticSink& sink)
{
    for (std::size_t d = 0; d < deck.size(); ++d)
        if (deck[d].label == label && !deck[d].isCombination)
            return d;
    base::Diagnostic diagnostic;
    diagnostic.severity = base::Severity::Error;
    diagnostic.code = "unknown-static-subcase";
    diagnostic.card = "SubcaseStart";
    diagnostic.id = eigenSubcase;
    diagnostic.message = base::concatenate(
        {"StaticSubcaseSelection = ", std::to_string(label), " names no static subcase of the deck; correct it"});
    sink.report(std::move(diagnostic));
    return std::nullopt;
}

bool hasFollowerStiffness(const input::ModelSnapshot& snapshot)
{
    const std::optional<input::ParamValue> value = followerParameter(snapshot);
    return !value || value->kind != input::ParamValue::Kind::Text || value->text != NO;
}

std::optional<std::string> followerStiffnessProblem(const input::ModelSnapshot& snapshot)
{
    const std::optional<input::ParamValue> value = followerParameter(snapshot);
    if (!value)
        return std::nullopt;
    const bool isText = value->kind == input::ParamValue::Kind::Text;
    if (isText && (value->text == YES || value->text == NO))
        return std::nullopt;
    return base::concatenate({"expected the model parameter ", FOLLOWER_STIFFNESS_PARAMETER, " to be ", YES,
                              " (a normal pressure follows its surface in the differential stiffness, the default) or ",
                              NO, " (it keeps its direction), found ",
                              isText ? std::string(value->text) : std::string("a number"),
                              "; give one of these two names, or remove the parameter"});
}

SolvedPreload::SolvedPreload(const input::ModelSnapshot& snapshot, const AnalysisModel& model,
                             const StaticSubcase& subcase, const StaticResults& solved, base::MemoryBudget& budget,
                             base::DiagnosticSink& sink, bool followsPressures)
    : m_strains(initialStrainsOf(snapshot, model.index().points(), subcase, budget, sink))
{
    const auto kept = std::find_if(solved.keptDisplacements.begin(), solved.keptDisplacements.end(),
                                   [&](const KeptDisplacements& entry) { return entry.subcase == subcase.label; });
    if (kept == solved.keptDisplacements.end())
        throw std::logic_error("SolvedPreload: the static solution did not keep the displacements of the preload");
    m_displacements = kept->values.span();
    if (!subcase.load || !snapshot.hasTable(input::TableRole::Loads))
        return;

    const assembly::LoadVectorBuilder loads(model.elementSet(), model.dofMap(), budget);
    if (!hasFollowerStiffness(snapshot))
        return;
    if (followsPressures)
        readRotation(model, subcase, loads, budget, sink);
    base::DiagnosticSink reported; // the static solution of the subcase reported the problems of its loads
    m_pressures = loads.elementDistributedLoads(*subcase.load, reported).pressures;
    bool hasPressure = false;
    for (std::vector<elements::ElementPressure>& ofBatch : m_pressures)
    {
        std::erase_if(ofBatch, [](const elements::ElementPressure& pressure) { return pressure.hasDirection; });
        std::stable_sort(ofBatch.begin(), ofBatch.end(),
                         [](const elements::ElementPressure& a, const elements::ElementPressure& b)
                         { return a.elementRow < b.elementRow; });
        hasPressure = hasPressure || !ofBatch.empty();
    }
    if (hasPressure && !followsPressures)
    {
        base::Diagnostic diagnostic = preloadNote(
            subcase.label, "pressure-keeps-direction",
            " has pressures normal to a surface, which keep their direction in a design problem: the derivatives of "
            "the load factors do not take the load stiffness of a pressure that follows its surface, which the "
            "buckling analysis alone has; compare the two, or give Parameter;FollowerStiffness;No for both");
        diagnostic.severity = base::Severity::Warning;
        sink.report(std::move(diagnostic));
        m_pressures.clear();
    }
    else if (hasPressure)
        sink.report(
            preloadNote(subcase.label, "pressure-follows-surface",
                        " has pressures normal to a surface: they follow it, and their load stiffness is in the "
                        "differential stiffness; give Parameter;FollowerStiffness;No for pressures that keep "
                        "their direction in space"));
    else
        m_pressures.clear();
    if (loads.hasGridPressure(*subcase.load))
        sink.report(preloadNote(subcase.label, "grid-pressure-keeps-direction",
                                " has PointsPressureLoad on grid points: they are taken as forces of a fixed "
                                "direction, without the load stiffness of a pressure that follows its surface; give "
                                "ShellPressureLoad or FacePressureLoad on the elements for it"));
}

void SolvedPreload::readRotation(const AnalysisModel& model, const StaticSubcase& subcase,
                                 const assembly::LoadVectorBuilder& loads, base::MemoryBudget& budget,
                                 base::DiagnosticSink& sink)
{
    elements::BodyAcceleration field;
    loads.addInertialAffineAcceleration(*subcase.load, field);
    const assembly::MassAssemblyOptions mass =
        assembly::MassAssemblyOptions::fromParams(model.params(), subcase.label, sink);
    assembly::CentrifugalField centrifugal;
    centrifugal.gradient = field.gradient;
    centrifugal.gradient += field.gradient.transposed();
    centrifugal.gradient *= 0.5 * mass.weightToMass;
    if (std::all_of(centrifugal.gradient.values.begin(), centrifugal.gradient.values.end(),
                    [](double value) { return value == 0.0; }))
        return;
    m_shares = std::make_unique<assembly::NonStructuralMassShares>(model.elementSet(), subcase.nonStructuralMass,
                                                                   budget, sink);
    centrifugal.formulation = mass.formulation;
    centrifugal.shares = m_shares.get();
    m_centrifugal = centrifugal;
    sink.report(preloadNote(subcase.label, "rotation-softening",
                            " has a rotation: its centrifugal forces grow with the distance to the axis, and their "
                            "load stiffness −ω²·M across the axis is in the differential stiffness; the gyroscopic "
                            "(Coriolis) forces of a vibration are not; give Parameter;FollowerStiffness;No for "
                            "centrifugal forces that do not change with the displacements"));
}

std::vector<std::int64_t> condensedUnitsOf(const reduction::CondensationPlan& plan)
{
    std::vector<std::int64_t> units; // bounded by the units of the plan
    for (const reduction::UnitPlan& unit : plan.units())
        if (unit.decision == reduction::UnitDecision::Condensed)
            units.push_back(unit.unitId);
    return units;
}

void keepDisplacementsOf(base::EntityId subcase, StaticOptions& statics)
{
    std::vector<base::EntityId>& kept = statics.keptDisplacements;
    if (std::find(kept.begin(), kept.end(), subcase) == kept.end())
        kept.push_back(subcase);
}

} // namespace oos::solutions
