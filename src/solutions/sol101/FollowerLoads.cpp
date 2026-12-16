#include "oos/solutions/sol101/FollowerLoads.hpp"

#include "oos/assembly/assemble/MassAssembler.hpp"
#include "oos/base/errors/ErrorMessage.hpp"

#include <algorithm>
#include <utility>
#include <vector>

namespace oos::solutions
{

namespace
{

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

FollowerLoads::FollowerLoads(const input::ModelSnapshot& snapshot, const assembly::ElementSet& set,
                             const assembly::DofMap& dofMap, const input::ParamTable* params,
                             const StaticSubcase& subcase, base::MemoryBudget& budget, base::DiagnosticSink& sink)
{
    if (!subcase.load || !snapshot.hasTable(input::TableRole::Loads) || !hasFollowerStiffness(snapshot))
        return;
    const assembly::LoadVectorBuilder loads(set, dofMap, budget);
    readRotation(set, params, subcase, loads, budget, sink);
    readPressures(subcase, loads, sink);
}

void FollowerLoads::readPressures(const StaticSubcase& subcase, const assembly::LoadVectorBuilder& loads,
                                  base::DiagnosticSink& sink)
{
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
    if (hasPressure)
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

void FollowerLoads::readRotation(const assembly::ElementSet& set, const input::ParamTable* params,
                                 const StaticSubcase& subcase, const assembly::LoadVectorBuilder& loads,
                                 base::MemoryBudget& budget, base::DiagnosticSink& sink)
{
    elements::BodyAcceleration field;
    loads.addInertialAffineAcceleration(*subcase.load, field);
    const assembly::MassAssemblyOptions mass = assembly::MassAssemblyOptions::fromParams(params, subcase.label, sink);
    assembly::CentrifugalField centrifugal;
    centrifugal.gradient = field.gradient;
    centrifugal.gradient += field.gradient.transposed();
    centrifugal.gradient *= 0.5 * mass.weightToMass;
    if (std::all_of(centrifugal.gradient.values.begin(), centrifugal.gradient.values.end(),
                    [](double value) { return value == 0.0; }))
        return;
    m_shares = std::make_unique<assembly::NonStructuralMassShares>(set, subcase.nonStructuralMass, budget, sink);
    centrifugal.formulation = mass.formulation;
    centrifugal.shares = m_shares.get();
    m_centrifugal = centrifugal;
    sink.report(preloadNote(subcase.label, "rotation-softening",
                            " has a rotation: its centrifugal forces grow with the distance to the axis, and their "
                            "load stiffness −ω²·M across the axis is in the differential stiffness; the gyroscopic "
                            "(Coriolis) forces of a vibration are not; give Parameter;FollowerStiffness;No for "
                            "centrifugal forces that do not change with the displacements"));
}

} // namespace oos::solutions
