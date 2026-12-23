// The JavaScript interface of the solver (embind). It only converts between JavaScript values and the plain C++ of
// oos::api; every decision is taken there. JavaScript sees:
//
//   new ModelInput()                 .setVersions .setTable .addElementTable ... .setElementFormulation
//                                    .build() -> Model
//   elementFormulations()            -> [{ card, formulations }], the card its neutral type ("ShellQuad4"), the default
//                                       formulation of each card first
//   Model                            .tableNames() .checkSupport(analysis) .surfaceEdges() .condensationUnits()
//                                    .condensationUnitTable()
//   runAnalysis(model, analysis, settings) -> { nodalTables, elementTables, gridPointForces, eigenvalues,
//                                               modalEffectiveMasses, gridPointWeight, diagnostics, condensation }
//   estimateRun(model, analysis, settings) -> { budgetBytes, full, condensed, path, fits, advice, ... }: whether that
//                                       run fits its memory, without running it
//   condensationCache(settings)      -> CondensationCache .statistics() .info() .clear(filter) .verify() .folder(),
//                                       for settings.condensation.cache
//   runSuperelements(residual, parts, analysis, settings) -> { superelements, diagnostics }
//
// The names are those of oos::api, the neutral names of O_o_Model (card types, table kinds, columns), passed through
// untranslated. Errors of the solver become JavaScript errors whose message is the solver's (what was expected, what
// was found, and what to do).

#include "Model.hpp"
#include "TrimResults.hpp"
#include "oos/api/AeroCoupling.hpp"
#include "oos/api/Analyses.hpp"
#include "oos/api/AutomaticUnits.hpp"
#include "oos/api/Capabilities.hpp"
#include "oos/api/ModelInput.hpp"
#include "oos/api/Optimization.hpp"
#include "oos/api/RunEstimate.hpp"
#include "oos/api/Threading.hpp"

#include <emscripten/bind.h>
#include <emscripten/val.h>

#include <cmath>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <vector>

using emscripten::val;

namespace
{

using namespace oos;

// Runs `work` and turns a C++ exception into a JavaScript Error with the same message.
template <typename Work>
auto guarded(Work work) -> decltype(work())
{
    try
    {
        return work();
    }
    catch (const std::exception& error)
    {
        val::global("Error").new_(std::string(error.what())).throw_();
    }
    catch (...)
    {
        val::global("Error").new_(std::string("unknown error in the solver")).throw_();
    }
    __builtin_unreachable(); // throw_() does not return
}

// A typed array that owns a copy of the values (the C++ buffer may go away after the call).
template <typename T>
val typedArray(const char* type, const T* data, std::size_t count)
{
    const val view(emscripten::typed_memory_view(count, data));
    // A number, not a size_t: in 64-bit WebAssembly a size_t reaches JavaScript as a BigInt, which the typed array
    // constructors refuse.
    val copy = val::global(type).new_(static_cast<double>(count));
    copy.call<void>("set", view);
    return copy;
}

val textArray(const std::vector<std::string>& texts)
{
    val array = val::array();
    for (const std::string& text : texts)
        array.call<void>("push", text);
    return array;
}

std::vector<std::uint8_t> bytesOf(const val& array)
{
    return emscripten::convertJSArrayToNumberVector<std::uint8_t>(array);
}

std::vector<double> numbersOf(const val& array)
{
    return emscripten::convertJSArrayToNumberVector<double>(array);
}

// ------------------------------------------------------------------------------------------------- model input

// A built model: the snapshot the analyses read (immutable, shared).
using oos::wasm::Model;

std::shared_ptr<api::AeroCoupling> aeroTransfer(Model& model)
{
    return guarded([&] { return std::make_shared<api::AeroCoupling>(model.snapshot); });
}

val boxMotion(const api::AeroCoupling& transfer, const val& nodalMotion)
{
    return guarded(
        [&]
        {
            const auto motion = transfer.boxMotion(numbersOf(nodalMotion));
            auto result = val::object();
            result.set("plunge", typedArray("Float64Array", motion.plunge.data(), motion.plunge.size()));
            result.set("slope", typedArray("Float64Array", motion.slope.data(), motion.slope.size()));
            return result;
        });
}

val structuralLoads(const api::AeroCoupling& transfer, const val& boxForces)
{
    return guarded(
        [&]
        {
            const auto loads = transfer.structuralLoads(numbersOf(boxForces));
            return typedArray("Float64Array", loads.data(), loads.size());
        });
}

val capabilitiesObject(const api::OptimizationCapabilities& source)
{
    auto result = val::object();
    result.set("version", source.version);
    result.set("responses", textArray(source.responses));
    auto analyses = val::array();
    for (const auto& entry : source.analyses)
    {
        auto item = val::object();
        item.set("analysis", entry.analysis);
        item.set("solution", entry.solution);
        item.set("sizingFirstOrder", entry.sizingFirstOrder);
        item.set("shapeFirstOrder", entry.shapeFirstOrder);
        item.set("secondOrder", entry.secondOrder);
        item.set("restrictions", textArray(entry.restrictions));
        analyses.call<void>("push", item);
    }
    result.set("analyses", analyses);
    auto fields = val::array();
    for (const auto& entry : source.fields)
    {
        auto item = val::object();
        item.set("targetKind", entry.targetKind);
        item.set("targetCard", entry.targetCard);
        item.set("field", entry.field);
        item.set("type", entry.type);
        item.set("requiresItem", entry.requiresItem);
        fields.call<void>("push", item);
    }
    result.set("fields", fields);
    return result;
}

val optimizationCatalogue()
{
    return guarded([] { return capabilitiesObject(api::optimizationCapabilities()); });
}

val modelCapabilities(const Model& model)
{
    return guarded([&] { return capabilitiesObject(api::optimizationCapabilities(model.snapshot.get())); });
}

void setVersions(api::ModelInput& input, double structure, double content)
{
    guarded([&] { input.setVersions(static_cast<std::int64_t>(structure), static_cast<std::int64_t>(content)); });
}

void setSourceCards(api::ModelInput& input, const val& cards)
{
    guarded(
        [&]
        {
            std::vector<api::SourceCard> source;
            const unsigned size = cards["length"].as<unsigned>();
            for (unsigned i = 0; i < size; ++i)
                source.push_back(
                    {cards[i]["card"].as<std::string>(), static_cast<std::int64_t>(cards[i]["count"].as<double>())});
            input.setSourceCards(std::move(source));
        });
}

// setTable(name, package, added): `added` is null or {columnName: Float64Array, ...}.
void setTable(api::ModelInput& input, const std::string& name, const val& package, const val& added)
{
    guarded(
        [&]
        {
            std::vector<api::AddedColumn> columns;
            if (!added.isNull() && !added.isUndefined())
            {
                const val names = val::global("Object").call<val>("keys", added);
                const auto count = names["length"].as<unsigned>();
                for (unsigned index = 0; index < count; ++index)
                {
                    const auto columnName = names[index].as<std::string>();
                    columns.push_back({columnName, numbersOf(added[columnName])});
                }
            }
            input.setTable(name, bytesOf(package), std::move(columns));
        });
}

void addElementTable(api::ModelInput& input, const std::string& card, const val& package)
{
    guarded([&] { input.addElementTable(card, bytesOf(package)); });
}

void addPropertyTable(api::ModelInput& input, const std::string& card, const val& package)
{
    guarded([&] { input.addPropertyTable(card, bytesOf(package)); });
}

void addMethodTable(api::ModelInput& input, const std::string& card, const std::string& idColumn, const val& package)
{
    guarded([&] { input.addMethodTable(card, idColumn, bytesOf(package)); });
}

void addMaterialTable(api::ModelInput& input, const std::string& card, const val& package)
{
    guarded([&] { input.addMaterialTable(card, bytesOf(package)); });
}

void addLoadCardTable(api::ModelInput& input, const std::string& card, const val& package)
{
    guarded([&] { input.addLoadCardTable(card, bytesOf(package)); });
}

void addAeroCardTable(api::ModelInput& input, const std::string& card, const std::string& idColumn, const val& package)
{
    guarded([&] { input.addAeroCardTable(card, idColumn, bytesOf(package)); });
}

void setDisplacementRotations(api::ModelInput& input, const val& rotations)
{
    guarded([&] { input.setDisplacementRotations(numbersOf(rotations)); });
}

void setOffsetDefinition(api::ModelInput& input, const std::string& value)
{
    guarded([&] { input.setOffsetDefinition(value); });
}

void addModelParameterName(api::ModelInput& input, const std::string& name)
{
    guarded([&] { input.addModelParameterName(name); });
}

void setElementFormulation(api::ModelInput& input, const std::string& card, const std::string& formulation)
{
    guarded([&] { input.setElementFormulation(card, formulation); });
}

void setModelFormulation(api::ModelInput& input, const std::string& formulation)
{
    guarded([&] { input.setModelFormulation(formulation); });
}

// setFormulationGeometry(lists): an object of flat arrays of IDs (and of the components of the declared normals),
// the members of api::ModelInput::FormulationGeometryLists by name (a missing member is an empty list).
void setFormulationGeometry(api::ModelInput& input, const val& lists)
{
    const auto idsOf = [&](const char* name)
    {
        const val member = lists[name];
        return member.isUndefined() ? std::vector<std::int32_t>{}
                                    : emscripten::convertJSArrayToNumberVector<std::int32_t>(member);
    };
    guarded(
        [&]
        {
            api::ModelInput::FormulationGeometryLists geometry;
            geometry.smoothEdges = idsOf("smoothEdges");
            geometry.sharpEdges = idsOf("sharpEdges");
            geometry.rawEdges = idsOf("rawEdges");
            geometry.rawElements = idsOf("rawElements");
            geometry.lineContinuations = idsOf("lineContinuations");
            geometry.lineEnds = idsOf("lineEnds");
            geometry.normalGrids = idsOf("normalGrids");
            const val directions = lists["normalDirections"];
            if (!directions.isUndefined())
                geometry.normalDirections = numbersOf(directions);
            input.setFormulationGeometry(geometry);
        });
}

val elementFormulations()
{
    val array = val::array();
    for (const api::ElementFormulations& entry : api::elementFormulations())
    {
        val object = val::object();
        object.set("card", entry.card);
        object.set("formulations", textArray(entry.formulations));
        array.call<void>("push", object);
    }
    return array;
}

// The errors of build() are about the tables the program handed over (a missing table, a column of the wrong type),
// named as the program named them (table names, columns, neutral card types): there is no model yet whose deck
// keywords they could show. The errors about the model itself come from checkSupport and runAnalysis (guardedOn).
std::shared_ptr<Model> buildModel(api::ModelInput& input)
{
    return guarded([&] { return std::make_shared<Model>(Model{input.build()}); });
}

val modelTableNames(Model& model)
{
    return textArray(model.snapshot->tableNames());
}

// ------------------------------------------------------------------------------------------------- analyses

api::Analysis analysisNamed(const std::string& name)
{
    if (name == "statics")
        return api::Analysis::Statics;
    if (name == "modes")
        return api::Analysis::Modes;
    if (name == "buckling")
        return api::Analysis::Buckling;
    if (name == "aeroelastic")
        return api::Analysis::Aeroelastic;
    throw std::invalid_argument("unknown analysis '" + name + "': expected statics, modes, buckling or aeroelastic");
}

val diagnosticObject(const base::Diagnostic& diagnostic)
{
    val object = val::object();
    object.set("severity", std::string(base::severityName(diagnostic.severity)));
    object.set("code", diagnostic.code);
    object.set("message", diagnostic.message);
    object.set("card", diagnostic.card);
    object.set("id", static_cast<double>(diagnostic.id));
    object.set("field", diagnostic.field);
    object.set("text", base::formatDiagnostic(diagnostic));
    return object;
}

val diagnosticArray(const std::vector<base::Diagnostic>& diagnostics)
{
    val array = val::array();
    for (const base::Diagnostic& diagnostic : diagnostics)
        array.call<void>("push", diagnosticObject(diagnostic));
    return array;
}

val checkSupport(Model& model, const std::string& analysis)
{
    return guarded(
        [&]
        {
            const api::SupportCheck check = analysis == "trimPreloadedBuckling"
                                                ? api::checkTrimPreloadedBuckling(*model.snapshot)
                                                : api::checkSupport(*model.snapshot, analysisNamed(analysis));
            val result = val::object();
            result.set("supported", textArray(check.supported));
            result.set("refusals", diagnosticArray(check.refusals));
            result.set("ignored", diagnosticArray(check.ignored));
            result.set("isComplete", check.refusals.empty());
            return result;
        });
}

// surfaceEdges(): { grid1, grid2, surface, state, origin, angle, kink, rounding }, one entry per edge of the surfaces
// that the formulation read from the mesh (api::SurfaceEdgeTable); every array is empty for a model that reads none.
val surfaceEdges(Model& model)
{
    return guarded(
        [&]
        {
            const api::SurfaceEdgeTable table = api::surfaceEdges(*model.snapshot);
            val result = val::object();
            result.set("grid1", typedArray("Int32Array", table.grid1.data(), table.grid1.size()));
            result.set("grid2", typedArray("Int32Array", table.grid2.data(), table.grid2.size()));
            result.set("surface", textArray(table.surface));
            result.set("state", textArray(table.state));
            result.set("origin", textArray(table.origin));
            result.set("angle", typedArray("Float64Array", table.angle.data(), table.angle.size()));
            result.set("kink", typedArray("Float64Array", table.kink.data(), table.kink.size()));
            result.set("rounding", typedArray("Float64Array", table.rounding.data(), table.rounding.size()));
            return result;
        });
}

const std::vector<std::string> NODAL_COMPONENTS = {"t1", "t2", "t3", "r1", "r2", "r3"};

// A nodal table: { kind, subcase, analysis, step, eigenvalue, components, ids, pointTypes, values }, values row-major
// (rows × 6), in the displacement system of each grid point.
val nodalTableObject(const output::NodalResultTable& table)
{
    val object = val::object();
    object.set("kind", table.kind);
    object.set("subcase", table.subcase);
    object.set("analysis", table.analysis);
    object.set("step", table.step);
    object.set("eigenvalue", table.eigenvalue);
    object.set("components", textArray(NODAL_COMPONENTS));
    object.set("ids", typedArray("Int32Array", table.ids.data(), table.ids.size()));
    object.set("pointTypes", typedArray("Int8Array", table.pointTypes.data(), table.pointTypes.size()));
    object.set("values", typedArray("Float64Array", table.values.data(), table.values.size()));
    return object;
}

// An element table: { kind, elementType, subcase, analysis, step, eigenvalue, components, ids, nodeIds, layers,
// positions?, values }, values row-major (rows × components).
val elementTableObject(const output::ElementResultTable& table)
{
    val object = val::object();
    object.set("kind", table.kind);
    object.set("elementType", table.elementType);
    object.set("subcase", table.subcase);
    object.set("analysis", table.analysis);
    object.set("step", table.step);
    object.set("eigenvalue", table.eigenvalue);
    object.set("components", textArray(table.components));
    object.set("ids", typedArray("Int32Array", table.ids.data(), table.ids.size()));
    object.set("nodeIds", typedArray("Int32Array", table.nodeIds.data(), table.nodeIds.size()));
    object.set("layers", typedArray("Int32Array", table.layers.data(), table.layers.size()));
    if (table.hasPositions)
        object.set("positions", typedArray("Float64Array", table.positions.data(), table.positions.size()));
    object.set("values", typedArray("Float64Array", table.values.data(), table.values.size()));
    return object;
}

// A grid point force table: { subcase, analysis, names, nodeIds, elementIds, nameIndices, values } (rows × 6).
val gridPointForceObject(const output::GridPointForceTable& table)
{
    val object = val::object();
    object.set("subcase", table.subcase);
    object.set("analysis", table.analysis);
    object.set("step", table.step);
    object.set("eigenvalue", table.eigenvalue);
    object.set("names", textArray(table.names));
    object.set("nodeIds", typedArray("Int32Array", table.nodeIds.data(), table.nodeIds.size()));
    object.set("elementIds", typedArray("Int32Array", table.elementIds.data(), table.elementIds.size()));
    object.set("nameIndices", typedArray("Int32Array", table.nameIndices.data(), table.nameIndices.size()));
    object.set("values", typedArray("Float64Array", table.values.data(), table.values.size()));
    return object;
}

val eigenvalueTableObject(const output::EigenvalueTable& table)
{
    val rows = val::array();
    for (const output::EigenvalueRow& row : table.rows)
    {
        val entry = val::object();
        entry.set("mode", row.mode);
        entry.set("extractionOrder", row.extractionOrder);
        entry.set("eigenvalue", row.eigenvalue);
        entry.set("radians", row.radians);
        entry.set("cycles", row.cycles);
        entry.set("generalizedMass", row.generalizedMass);
        entry.set("generalizedStiffness", row.generalizedStiffness);
        rows.call<void>("push", entry);
    }
    val object = val::object();
    object.set("subcase", table.subcase);
    object.set("analysis", table.analysis);
    object.set("rows", rows);
    return object;
}

// An array of numbers from a fixed array of reals: the six components of a rigid-body motion, a 6 × 6 or 3 × 3
// matrix row by row.
template <std::size_t Count>
val realArray(const std::array<double, Count>& values)
{
    val array = val::array();
    for (const double value : values)
        array.call<void>("push", value);
    return array;
}

// { subcase, referencePoint, rigidBodyMass, effectiveMassMatrix, totalParticipation, totalEffectiveMass,
//   totalEffectiveWeight, rows: [{ mode, cycles, participation, effectiveMass, effectiveWeight, fraction,
//   fractionSum }] }: the six components of each row in the order T1, T2, T3, R1, R2, R3; the matrices 6 × 6 row by
// row.
val modalEffectiveMassObject(const output::ModalEffectiveMassTable& table)
{
    val rows = val::array();
    for (const output::ModalEffectiveMassRow& row : table.rows)
    {
        val entry = val::object();
        entry.set("mode", row.mode);
        entry.set("cycles", row.cycles);
        entry.set("participation", realArray(row.participation));
        entry.set("effectiveMass", realArray(row.effectiveMass));
        entry.set("effectiveWeight", realArray(row.effectiveWeight));
        entry.set("fraction", realArray(row.fraction));
        entry.set("fractionSum", realArray(row.fractionSum));
        rows.call<void>("push", entry);
    }
    val object = val::object();
    object.set("subcase", table.subcase);
    object.set("referencePoint", table.referencePoint);
    object.set("rigidBodyMass", realArray(table.rigidBodyMass));
    object.set("effectiveMassMatrix", realArray(table.effectiveMassMatrix));
    object.set("totalParticipation", realArray(table.totalParticipation));
    object.set("totalEffectiveMass", realArray(table.totalEffectiveMass));
    object.set("totalEffectiveWeight", realArray(table.totalEffectiveWeight));
    object.set("rows", rows);
    return object;
}

// { referencePoint, referencePosition, rigidBodyMass (MO, 6 × 6), massAxes (S, 3 × 3), masses, centresOfGravity
//   (one [x, y, z] per mass axis), inertia (I(S), 3 × 3), principalInertia (I(Q)), principalAxes (Q, 3 × 3, column k
//   the axis of I(Q)_k) }.
val gridPointWeightObject(const assembly::GridPointWeight& weight)
{
    val centres = val::array();
    for (const base::Vec3& centre : weight.centresOfGravity)
        centres.call<void>("push", realArray(centre.components));
    val object = val::object();
    object.set("referencePoint", weight.referencePoint);
    object.set("referencePosition", realArray(weight.referencePosition.components));
    object.set("rigidBodyMass", realArray(weight.rigidBodyMass.values));
    object.set("massAxes", realArray(weight.massAxes.values));
    object.set("masses", realArray(weight.masses));
    object.set("centresOfGravity", centres);
    object.set("inertia", realArray(weight.inertia.values));
    object.set("principalInertia", realArray(weight.principalInertia));
    object.set("principalAxes", realArray(weight.principalAxes.values));
    return object;
}

// settings.condensation: "automatic" (the solver chooses the path), "all", "recommended", number[] (the units
// condensed), or { units: "automatic" | "all" | "recommended" | number[], fullUnits?: number[],
// retainedNodes?: number[], modeCount?: number, memoryMode?: "auto" | "speed" | "low_memory",
// cache?: CondensationCache, cacheModelTag?: string } (an array of units: those condensed).
api::CondensationSettings condensationSettingsOf(const val& given)
{
    api::CondensationSettings settings;
    if (given.isUndefined() || given.isNull())
        return settings;
    const auto unitsNamed = [&](const val& units)
    {
        if (units.isArray())
        {
            settings.units = api::CondensedUnits::Listed;
            const std::vector<double> ids = emscripten::convertJSArrayToNumberVector<double>(units);
            for (const double id : ids)
                settings.condensedUnits.push_back(static_cast<std::int64_t>(id));
            return;
        }
        const std::string name = units.isString() ? units.as<std::string>() : std::string();
        if (name == "all")
            settings.units = api::CondensedUnits::All;
        else if (name == "recommended")
            settings.units = api::CondensedUnits::Recommended;
        else if (name == "automatic")
            settings.units = api::CondensedUnits::Automatic;
        else if (name == "none")
            settings.units = api::CondensedUnits::None;
        else
            throw std::invalid_argument(
                "condensation: expected \"automatic\", \"all\", \"recommended\", "
                "\"none\" or an array of unit IDs");
    };
    // The units alone: a name, or the list of those condensed.
    if (given.isString() || given.isArray())
    {
        unitsNamed(given);
        return settings;
    }
    unitsNamed(given["units"]);
    if (const val full = given["fullUnits"]; !full.isUndefined() && !full.isNull())
        for (const double id : emscripten::convertJSArrayToNumberVector<double>(full))
            settings.fullUnits.push_back(static_cast<std::int64_t>(id));
    if (const val retained = given["retainedNodes"]; !retained.isUndefined() && !retained.isNull())
        settings.retainedNodes = emscripten::convertJSArrayToNumberVector<std::int32_t>(retained);
    if (const val modes = given["modeCount"]; !modes.isUndefined() && !modes.isNull())
    {
        const double count = modes.as<double>();
        if (!std::isfinite(count) || count < 0 || count > 1e6 || std::floor(count) != count)
            throw std::invalid_argument("condensation.modeCount must be an integer from 0");
        settings.modeCount = static_cast<std::int32_t>(count);
    }
    if (const val mode = given["memoryMode"]; !mode.isUndefined() && !mode.isNull())
        settings.memoryMode = reduction::memoryModeOf(mode.as<std::string>());
    if (const val cache = given["cache"]; !cache.isUndefined() && !cache.isNull())
        settings.cache = cache.as<std::shared_ptr<reduction::CondensationCache>>();
    if (const val tag = given["cacheModelTag"]; !tag.isUndefined() && !tag.isNull())
        settings.cacheModelTag = tag.as<std::string>();
    return settings;
}

// automaticUnits(model, settings): the automatic units of a model, before the reader is asked for their tables.
// settings: { maxUnitBytes?: number, memoryBytes?: number, threads?: number }.
std::shared_ptr<api::AutomaticUnits> automaticUnits(Model& model, const val& settings)
{
    return guarded(
        [&]
        {
            api::AutomaticUnitSettings chosen;
            const auto bytesNamed = [&](const char* name, std::uint64_t& into)
            {
                const val given = settings.isUndefined() || settings.isNull() ? val::undefined() : settings[name];
                if (given.isUndefined() || given.isNull())
                    return;
                const double bytes = given.as<double>();
                if (!std::isfinite(bytes) || bytes < 0)
                    throw std::invalid_argument(std::string("automatic units: ") + name +
                                                " must be a number of bytes from 0");
                into = static_cast<std::uint64_t>(bytes);
            };
            bytesNamed("maxUnitBytes", chosen.maxUnitBytes);
            bytesNamed("memoryBytes", chosen.memoryBytes);
            if (const val threads =
                    settings.isUndefined() || settings.isNull() ? val::undefined() : settings["threads"];
                !threads.isUndefined() && !threads.isNull())
            {
                const double count = threads.as<double>();
                if (!std::isfinite(count) || count < 1 || count > 64 || std::floor(count) != count)
                    throw std::invalid_argument("threads must be an integer from 1 to 64");
                chosen.threads = static_cast<std::size_t>(count);
            }
            return std::make_shared<api::AutomaticUnits>(*model.snapshot, chosen);
        });
}

// The groups the reader is asked for: [{ id, elements: Int32Array }, ...].
val automaticUnitGroups(const api::AutomaticUnits& units)
{
    val groups = val::array();
    for (const api::UnitGroup& group : units.groups())
    {
        val entry = val::object();
        entry.set("id", static_cast<double>(group.id));
        entry.set("elements", typedArray("Int32Array", group.elementIds.data(), group.elementIds.size()));
        groups.call<void>("push", entry);
    }
    return groups;
}

// What the dissection found: { unitCount, dofs, interfaceDofs, maxUnitBytes, largestUnitBytes }.
val unitSummaryObject(const api::AutomaticUnitSummary& summary)
{
    val result = val::object();
    result.set("unitCount", static_cast<double>(summary.unitCount));
    result.set("dofs", static_cast<double>(summary.dofCount));
    result.set("interfaceDofs", static_cast<double>(summary.interfaceDofs));
    result.set("maxUnitBytes", static_cast<double>(summary.maxUnitBytes));
    result.set("largestUnitBytes", static_cast<double>(summary.largestUnitBytes));
    return result;
}

// model.condensationUnits(): what the automatic units of the model are, or null when its units are its components.
val condensationUnits(const Model& model)
{
    return model.automaticUnits ? unitSummaryObject(model.automaticUnits->summary()) : val::null();
}

// The units of the model from the reader's tables of the groups (table packages): the condensed analyses of the model
// take them in place of its components.
void applyAutomaticUnits(const api::AutomaticUnits& units, Model& model, const val& elements, const val& nodes,
                         const val& boundaries, const val& summary)
{
    guarded(
        [&]
        {
            model.automaticUnits =
                units.unitsFromPackages(bytesOf(elements), bytesOf(nodes), bytesOf(boundaries), bytesOf(summary));
        });
}

// model.condensationUnitTable(): what the units of condensation of the model are made of (its automatic units, or its
// components): { unitIds, elementCounts, boundaryCounts, elementUnits, elementIds, boundaryUnits, boundaryNodeIds },
// the first three one value per unit, the others one row per element and per boundary grid point of a unit.
val condensationUnitTable(const Model& model)
{
    return guarded(
        [&]
        {
            const api::CondensationUnitTable table =
                api::condensationUnitTable(*model.snapshot, model.automaticUnits.get());
            // Unit IDs and counts as numbers: a BigInt64Array would force BigInt arithmetic on the caller.
            const auto numbers = [](const std::vector<std::int64_t>& values)
            {
                const std::vector<double> converted(values.begin(), values.end());
                return typedArray("Float64Array", converted.data(), converted.size());
            };
            val result = val::object();
            result.set("unitIds", numbers(table.unitIds));
            result.set("elementCounts", numbers(table.elementCounts));
            result.set("boundaryCounts", numbers(table.boundaryCounts));
            result.set("elementUnits", numbers(table.elementUnits));
            result.set("elementIds", typedArray("Int32Array", table.elementIds.data(), table.elementIds.size()));
            result.set("boundaryUnits", numbers(table.boundaryUnits));
            result.set("boundaryNodeIds",
                       typedArray("Int32Array", table.boundaryNodeIds.data(), table.boundaryNodeIds.size()));
            return result;
        });
}

// A count of bytes or of seconds of the settings of a cache: a number from 0, or left out (0).
std::uint64_t cacheCountOf(const val& settings, const char* name)
{
    const val given = settings.isUndefined() || settings.isNull() ? val::undefined() : settings[name];
    if (given.isUndefined() || given.isNull())
        return 0;
    const double count = given.as<double>();
    if (!std::isfinite(count) || count < 0)
        throw std::invalid_argument(std::string("condensationCache: ") + name + " must be a number from 0");
    return static_cast<std::uint64_t>(count);
}

// condensationCache(settings): a condensation cache; settings is { memoryBytes?, folder?, maxBytes?,
// recoveryMaxBytes?, maxAgeSeconds? } (api::CondensationCacheSettings). Without a folder the cache lives in memory;
// with one its entries are files of the module's file system too.
std::shared_ptr<reduction::CondensationCache> condensationCache(const val& settings)
{
    return guarded(
        [&]
        {
            api::CondensationCacheSettings chosen;
            chosen.memoryBytes = cacheCountOf(settings, "memoryBytes");
            chosen.maxBytes = cacheCountOf(settings, "maxBytes");
            chosen.recoveryMaxBytes = cacheCountOf(settings, "recoveryMaxBytes");
            chosen.maxAgeSeconds = static_cast<std::int64_t>(cacheCountOf(settings, "maxAgeSeconds"));
            if (!settings.isUndefined() && !settings.isNull())
                if (const val folder = settings["folder"]; !folder.isUndefined() && !folder.isNull())
                    chosen.folder = std::filesystem::path(folder.as<std::string>());
            return api::makeCondensationCache(chosen);
        });
}

// { memoryHits, diskHits, misses, stores, refusedStores, evictions, refusedFiles, bytesRead, bytesWritten,
// missCauses: { cause: count } }.
val cacheStatisticsObject(const reduction::CacheStatistics& statistics)
{
    val result = val::object();
    result.set("memoryHits", static_cast<double>(statistics.memoryHits));
    result.set("diskHits", static_cast<double>(statistics.diskHits));
    result.set("misses", static_cast<double>(statistics.misses));
    result.set("stores", static_cast<double>(statistics.stores));
    result.set("refusedStores", static_cast<double>(statistics.refusedStores));
    result.set("evictions", static_cast<double>(statistics.evictions));
    result.set("refusedFiles", static_cast<double>(statistics.refusedFiles));
    result.set("bytesRead", static_cast<double>(statistics.bytesRead));
    result.set("bytesWritten", static_cast<double>(statistics.bytesWritten));
    val causes = val::object();
    for (const auto& [cause, count] : statistics.missCauses)
        causes.set(cause, static_cast<double>(count));
    result.set("missCauses", causes);
    return result;
}

// cache.statistics(): what the cache did since it was made.
val cacheStatistics(const reduction::CondensationCache& cache)
{
    return guarded([&] { return cacheStatisticsObject(cache.statistics()); });
}

// cache.folder(): the folder of the cache, or null for a cache in memory.
val cacheFolder(const reduction::CondensationCache& cache)
{
    return cache.folder() ? val(cache.folder()->string()) : val::null();
}

// cache.info(): what the cache holds: { folder, maxBytes, recoveryMaxBytes, maxAgeSeconds, reductionBytes,
// recoveryBytes, reductionEntries, recoveryEntries, unitCount, memoryBytes, memoryEntries, oldest: [{ fileName, kind,
// unitId, modelTag, bytes, lastUsed }], statistics }.
val cacheInfo(const reduction::CondensationCache& cache)
{
    return guarded(
        [&]
        {
            const reduction::CacheInfo info = cache.info();
            val oldest = val::array();
            for (const reduction::CacheEntrySummary& entry : info.oldest)
            {
                val item = val::object();
                item.set("fileName", entry.fileName);
                item.set("kind", std::string(reduction::cacheEntryKindName(entry.kind)));
                item.set("unitId", static_cast<double>(entry.unitId));
                item.set("modelTag", entry.modelTag);
                item.set("bytes", static_cast<double>(entry.bytes));
                item.set("lastUsed", static_cast<double>(entry.lastUsed));
                oldest.call<void>("push", item);
            }
            val result = val::object();
            result.set("folder", info.folder ? val(info.folder->string()) : val::null());
            result.set("maxBytes", static_cast<double>(info.limits.totalBytes));
            result.set("recoveryMaxBytes", static_cast<double>(info.limits.recoveryBytes));
            result.set("maxAgeSeconds", static_cast<double>(info.limits.maxAge.count()));
            result.set("reductionBytes", static_cast<double>(info.reductionBytes));
            result.set("recoveryBytes", static_cast<double>(info.recoveryBytes));
            result.set("reductionEntries", static_cast<double>(info.reductionEntries));
            result.set("recoveryEntries", static_cast<double>(info.recoveryEntries));
            result.set("unitCount", static_cast<double>(info.unitCount));
            result.set("memoryBytes", static_cast<double>(info.memoryBytes));
            result.set("memoryEntries", static_cast<double>(info.memoryEntries));
            result.set("oldest", oldest);
            result.set("statistics", cacheStatisticsObject(info.statistics));
            return result;
        });
}

// cache.clear(filter): removes the entries the filter selects, { kind?: "reduction" | "recovery_data",
// usedBefore?: seconds since the epoch, modelTag?: string } (every entry without one), but those a running analysis
// uses. Gives { removedEntries, removedBytes, keptInUse }.
val cacheClear(reduction::CondensationCache& cache, const val& given)
{
    return guarded(
        [&]
        {
            reduction::CacheClearFilter filter;
            if (!given.isUndefined() && !given.isNull())
            {
                if (const val kind = given["kind"]; !kind.isUndefined() && !kind.isNull())
                {
                    const std::string name = kind.as<std::string>();
                    if (name == "reduction")
                        filter.kind = reduction::CacheEntryKind::Reduction;
                    else if (name == "recovery_data")
                        filter.kind = reduction::CacheEntryKind::RecoveryData;
                    else
                        throw std::invalid_argument("cache.clear: kind must be \"reduction\" or \"recovery_data\"");
                }
                if (const val before = given["usedBefore"]; !before.isUndefined() && !before.isNull())
                    filter.usedBefore = static_cast<std::int64_t>(before.as<double>());
                if (const val tag = given["modelTag"]; !tag.isUndefined() && !tag.isNull())
                    filter.modelTag = tag.as<std::string>();
            }
            const reduction::CacheClearResult cleared = cache.clear(filter);
            val result = val::object();
            result.set("removedEntries", static_cast<double>(cleared.removedEntries));
            result.set("removedBytes", static_cast<double>(cleared.removedBytes));
            result.set("keptInUse", static_cast<double>(cleared.keptInUse));
            return result;
        });
}

// cache.verify(): the files of the folder that do not read back, [{ fileName, refusal }], none removed.
val cacheVerify(const reduction::CondensationCache& cache)
{
    return guarded(
        [&]
        {
            val problems = val::array();
            for (const reduction::CacheFileProblem& problem : cache.verify())
            {
                val item = val::object();
                item.set("fileName", problem.fileName);
                item.set("refusal", problem.refusal);
                problems.call<void>("push", item);
            }
            return problems;
        });
}

// settings.externalUnits: [{ zone: { id, name?, elements: number[], boundary: [{ grid, components? }] },
// labels: [[grid, component], ...], stiffness: number[] (labels × labels, column by column), mass?: number[] }].
std::vector<api::ExternalUnitSettings> externalUnitsOf(const val& given)
{
    std::vector<api::ExternalUnitSettings> units;
    if (given.isUndefined() || given.isNull())
        return units;
    const auto numbers = [](const val& array)
    {
        return array.isUndefined() || array.isNull() ? std::vector<double>()
                                                     : emscripten::convertJSArrayToNumberVector<double>(array);
    };
    const auto length = given["length"].as<unsigned>();
    for (unsigned u = 0; u < length; ++u)
    {
        const val entry = given[u];
        const val zone = entry["zone"];
        api::ExternalUnitSettings unit;
        unit.zone.id = zone["id"].as<std::int32_t>();
        if (const val name = zone["name"]; !name.isUndefined() && !name.isNull())
            unit.zone.name = name.as<std::string>();
        for (const double id : numbers(zone["elements"]))
            unit.zone.elements.push_back(static_cast<std::int32_t>(id));
        if (const val boundary = zone["boundary"]; !boundary.isUndefined() && !boundary.isNull())
            for (unsigned b = 0; b < boundary["length"].as<unsigned>(); ++b)
            {
                const val point = boundary[b];
                output::ZoneBoundaryPoint entry;
                entry.grid = point["grid"].as<std::int32_t>();
                const val components = point["components"];
                entry.components = output::componentMaskOf(
                    components.isUndefined() || components.isNull() ? "123456" : components.as<std::string>());
                unit.zone.boundary.push_back(std::move(entry));
            }
        const val labels = entry["labels"];
        for (unsigned k = 0; k < labels["length"].as<unsigned>(); ++k)
        {
            const std::vector<double> pair = numbers(labels[k]);
            if (pair.size() != 2)
                throw std::invalid_argument("externalUnits: each label is [grid, component]");
            unit.labels.push_back({reduction::UnitPointKind::Grid, static_cast<base::EntityId>(pair[0]),
                                   reduction::FastenerSide::None, static_cast<std::uint8_t>(pair[1])});
        }
        unit.stiffness = numbers(entry["stiffness"]);
        unit.mass = numbers(entry["mass"]);
        units.push_back(std::move(unit));
    }
    return units;
}

template <typename Integer>
val numberArray(const std::vector<Integer>& values)
{
    val array = val::array();
    for (const std::int64_t value : values)
        array.call<void>("push", static_cast<double>(value));
    return array;
}

// settings.envelopes: [{ kind, quantity, mode }] (output::EnvelopeSpec).
std::vector<output::EnvelopeSpec> envelopesOf(const val& given)
{
    std::vector<output::EnvelopeSpec> envelopes;
    if (given.isUndefined() || given.isNull())
        return envelopes;
    for (unsigned i = 0; i < given["length"].as<unsigned>(); ++i)
    {
        const val entry = given[i];
        envelopes.push_back(
            {entry["kind"].as<std::string>(), entry["quantity"].as<std::string>(), entry["mode"].as<std::string>()});
    }
    return envelopes;
}

// An envelope table: { kind, elementType, quantity, mode, ids, nodeIds, layers, positions, values, cases }.
val envelopeTableObject(const output::EnvelopeTable& table)
{
    val object = val::object();
    object.set("kind", table.kind);
    object.set("elementType", table.elementType);
    object.set("quantity", table.quantity);
    object.set("mode", table.mode);
    object.set("ids", typedArray("Int32Array", table.ids.data(), table.ids.size()));
    object.set("nodeIds", typedArray("Int32Array", table.nodeIds.data(), table.nodeIds.size()));
    object.set("layers", typedArray("Int32Array", table.layers.data(), table.layers.size()));
    object.set("positions", typedArray("Float64Array", table.positions.data(), table.positions.size()));
    object.set("values", typedArray("Float64Array", table.values.data(), table.values.size()));
    object.set("cases", typedArray("Int32Array", table.cases.data(), table.cases.size()));
    return object;
}

// A pair of values along the material axes x and y, as a JavaScript array.
val axisPair(const std::array<double, 2>& values)
{
    val pair = val::array();
    pair.call<void>("push", values[0]);
    pair.call<void>("push", values[1]);
    return pair;
}

// The report of a run: { threads, kernel, dofs, solvedDofs, factorisations, seconds, stages: { name: seconds },
// peakBudgetBytes, laminateShear: [{ card, propId, stiffness: [x, y], factor: [x, y] }] } (api::RunReport).
val runReportObject(const api::RunReport& report)
{
    val stages = val::object();
    for (const api::RunStage& stage : report.stages)
        stages.set(stage.name, stage.seconds);
    val object = val::object();
    object.set("threads", static_cast<double>(report.threads));
    object.set("kernel", report.kernel);
    object.set("dofs", static_cast<double>(report.dofs));
    object.set("solvedDofs", static_cast<double>(report.solvedDofs));
    object.set("factorisations", static_cast<double>(report.factorisations));
    object.set("eigenSolver", report.eigenSolver);
    object.set("seconds", report.seconds);
    object.set("stages", stages);
    object.set("peakBudgetBytes", static_cast<double>(report.peakBudgetBytes));
    val laminates = val::array();
    for (const api::LaminateShear& row : report.laminateShear)
    {
        val laminate = val::object();
        laminate.set("card", row.card);
        laminate.set("propId", row.propId);
        laminate.set("stiffness", axisPair(row.stiffness));
        laminate.set("factor", axisPair(row.factor));
        laminates.call<void>("push", laminate);
    }
    object.set("laminateShear", laminates);
    return object;
}

val analysisObject(const api::AnalysisOutput& output)
{
    val nodal = val::array();
    for (const output::NodalResultTable& table : output.tables.nodalTables)
        nodal.call<void>("push", nodalTableObject(table));
    val elements = val::array();
    for (const output::ElementResultTable& table : output.tables.elementTables)
        elements.call<void>("push", elementTableObject(table));
    val forces = val::array();
    for (const output::GridPointForceTable& table : output.tables.gridPointForceTables)
        forces.call<void>("push", gridPointForceObject(table));
    val eigenvalues = val::array();
    for (const output::EigenvalueTable& table : output.eigenvalues)
        eigenvalues.call<void>("push", eigenvalueTableObject(table));
    val envelopes = val::array();
    for (const output::EnvelopeTable& table : output.envelopes)
        envelopes.call<void>("push", envelopeTableObject(table));
    val effectiveMasses = val::array();
    for (const output::ModalEffectiveMassTable& table : output.modalEffectiveMasses)
        effectiveMasses.call<void>("push", modalEffectiveMassObject(table));

    val result = val::object();
    if (output.selectedQuarticShells)
        result.set("selectedQuarticShells", numberArray(*output.selectedQuarticShells));
    result.set("nodalTables", nodal);
    result.set("elementTables", elements);
    result.set("gridPointForces", forces);
    result.set("eigenvalues", eigenvalues);
    result.set("modalEffectiveMasses", effectiveMasses);
    result.set("gridPointWeight",
               output.gridPointWeight ? gridPointWeightObject(*output.gridPointWeight) : val::null());
    result.set("envelopes", envelopes);
    result.set("aeroelastic", output.aeroelastic ? wasm::trimResultsObject(*output.aeroelastic) : val::null());
    result.set("diagnostics", diagnosticArray(output.diagnostics));
    result.set("report", runReportObject(output.report));
    result.set("condensation",
               output.condensation ? wasm::condensationSummaryObject(*output.condensation) : val::null());
    return result;
}

val coupledObject(const api::AeroCoupledResult& run)
{
    auto result = analysisObject(run.analysis);
    auto motions = val::array();
    for (const auto& motion : run.boxMotions)
    {
        auto field = val::object();
        field.set("plunge", typedArray("Float64Array", motion.plunge.data(), motion.plunge.size()));
        field.set("slope", typedArray("Float64Array", motion.slope.data(), motion.slope.size()));
        motions.call<void>("push", field);
    }
    result.set("boxMotions", motions);
    if (run.preload)
        result.set("preload", val(run.preload));
    if (run.modalBasis)
        result.set("modalBasis", val(run.modalBasis));
    return result;
}

// settings.eigenSolver: "lanczos", "substructuring" or "outOfCore", or { solver, scratchFolder?: string,
// cutoffFactor?: number } (api::EigenSolverSettings); undefined or null: the Lanczos solver.
api::EigenSolverSettings eigenSolverSettingsOf(const val& given)
{
    api::EigenSolverSettings settings;
    if (given.isUndefined() || given.isNull())
        return settings;
    const bool isName = given.typeOf().as<std::string>() == "string";
    const val solver = isName ? given : given["solver"];
    const std::string name = solver.isUndefined() || solver.isNull() ? "lanczos" : solver.as<std::string>();
    if (name == "substructuring")
        settings.solver = api::EigenSolver::Substructuring;
    else if (name == "outOfCore")
        settings.solver = api::EigenSolver::OutOfCore;
    else if (name != "lanczos")
        throw std::invalid_argument("eigenSolver must be \"lanczos\", \"substructuring\" or \"outOfCore\", found \"" +
                                    name + "\"");
    if (isName)
        return settings;
    if (const val folder = given["scratchFolder"]; !folder.isUndefined() && !folder.isNull())
        settings.scratchFolder = folder.as<std::string>();
    if (const val factor = given["cutoffFactor"]; !factor.isUndefined() && !factor.isNull())
        settings.cutoffFactor = factor.as<double>();
    return settings;
}

// runAnalysis(model, analysis, settings): settings is { subcases?: number[], memoryBytes?: number, threads?: number,
// condensation?: see condensationSettingsOf, eigenSolver?: see eigenSolverSettingsOf,
// externalUnits?: see externalUnitsOf, envelopes?: see envelopesOf, keepsCaseTables?: boolean }.
api::AnalysisSettings analysisSettingsOf(const Model& model, const val& settings)
{
    api::AnalysisSettings chosen;
    if (!settings.isNull() && !settings.isUndefined())
    {
        if (const val subcases = settings["subcases"]; !subcases.isUndefined() && !subcases.isNull())
            chosen.subcases = emscripten::convertJSArrayToNumberVector<std::int32_t>(subcases);
        if (const val bytes = settings["memoryBytes"]; !bytes.isUndefined() && !bytes.isNull())
            chosen.memoryBytes = static_cast<std::uint64_t>(bytes.as<double>());
        chosen.condensation = wasm::condensationSettings(settings["condensation"], model);
        if (const val corners = settings["cornerResults"]; !corners.isUndefined() && !corners.isNull())
            chosen.cornerResults = corners.as<bool>();
        chosen.eigenSolver = eigenSolverSettingsOf(settings["eigenSolver"]);
        chosen.externalUnits = externalUnitsOf(settings["externalUnits"]);
        chosen.envelopes = envelopesOf(settings["envelopes"]);
        if (const val keeps = settings["keepsCaseTables"]; !keeps.isUndefined() && !keeps.isNull())
            chosen.keepsCaseTables = keeps.as<bool>();
    }
    if (const val threads = settings.isUndefined() || settings.isNull() ? val::undefined() : settings["threads"];
        !threads.isUndefined() && !threads.isNull())
    {
        const double count = threads.as<double>();
        if (!std::isfinite(count) || count < 1 || count > 64 || std::floor(count) != count)
            throw std::invalid_argument("threads must be an integer from 1 to 64");
        chosen.threads = static_cast<std::size_t>(count);
    }
    return chosen;
}

val runAnalysis(Model& model, const std::string& analysis, const val& settings)
{
    return guarded(
        [&]
        {
            const api::AnalysisSettings chosen = analysisSettingsOf(model, settings);
            const api::AnalysisOutput output = api::runAnalysis(*model.snapshot, analysisNamed(analysis), chosen);

            return analysisObject(output);
        });
}

// One path of an estimate (api::PathEstimate): { estimated, lowerBound (memoryBytes is what the path needs at least),
// memoryBytes, fits (null without an estimate), terms: [{ name, bytes }], note }.
val pathEstimateObject(const api::PathEstimate& path)
{
    val terms = val::array();
    for (const api::MemoryTerm& term : path.terms)
    {
        val entry = val::object();
        entry.set("name", term.name);
        entry.set("bytes", static_cast<double>(term.bytes));
        terms.call<void>("push", entry);
    }
    val result = val::object();
    result.set("estimated", path.isEstimated);
    result.set("lowerBound", path.isLowerBound);
    result.set("memoryBytes", static_cast<double>(path.memoryBytes));
    result.set("fits", path.isEstimated ? val(path.fits) : val::null());
    result.set("terms", terms);
    result.set("note", path.note);
    return result;
}

// estimateRun(model, analysis, settings): whether runAnalysis with the same settings fits its memory, without running
// it (api::estimateRun). Gives { budgetBytes, dofs, solvedDofs, full, condensed (pathEstimateObject), path ("full" or
// "condensed": the path the run takes), pathChoice, fits (that path's; null without an estimate), advice,
// diagnostics, seconds }.
val estimateRun(Model& model, const std::string& analysis, const val& settings)
{
    return guarded(
        [&]
        {
            const api::AnalysisSettings chosen = analysisSettingsOf(model, settings);
            const api::RunEstimate estimate = api::estimateRun(*model.snapshot, analysisNamed(analysis), chosen);
            val result = val::object();
            result.set("budgetBytes", static_cast<double>(estimate.budgetBytes));
            result.set("dofs", static_cast<double>(estimate.dofs));
            result.set("solvedDofs", static_cast<double>(estimate.solvedDofs));
            result.set("full", pathEstimateObject(estimate.full));
            result.set("condensed", pathEstimateObject(estimate.condensed));
            result.set("path", std::string(estimate.isCondensedPath ? "condensed" : "full"));
            result.set("pathChoice", estimate.pathChoice);
            result.set("fits", estimate.fits ? val(*estimate.fits) : val::null());
            result.set("advice", estimate.advice);
            result.set("diagnostics", diagnosticArray(estimate.diagnostics));
            result.set("seconds", estimate.seconds);
            return result;
        });
}

// runSuperelements(residual, parts, analysis, settings): parts is [{ id, model, boundary: [[partPoint, residualPoint],
// ...] }], settings as runAnalysis' (subcases, memoryBytes, threads). Gives { superelements: [{ id, nodalTables,
// elementTables, eigenvalues }], diagnostics }, the residual structure (0) first.
val runSuperelements(Model& residual, const val& parts, const std::string& analysis, const val& settings)
{
    return guarded(
        [&]
        {
            api::AnalysisSettings chosen;
            if (!settings.isNull() && !settings.isUndefined())
            {
                if (const val subcases = settings["subcases"]; !subcases.isUndefined() && !subcases.isNull())
                    chosen.subcases = emscripten::convertJSArrayToNumberVector<std::int32_t>(subcases);
                if (const val bytes = settings["memoryBytes"]; !bytes.isUndefined() && !bytes.isNull())
                    chosen.memoryBytes = static_cast<std::uint64_t>(bytes.as<double>());
                if (const val threads = settings["threads"]; !threads.isUndefined() && !threads.isNull())
                    chosen.threads = static_cast<std::size_t>(threads.as<double>());
            }
            std::vector<api::SuperelementPartSettings> given;
            const auto count = parts["length"].as<unsigned>();
            for (unsigned p = 0; p < count; ++p)
            {
                const val part = parts[p];
                api::SuperelementPartSettings entry;
                entry.superelementId = part["id"].as<std::int32_t>();
                entry.snapshot = part["model"].as<Model&>().snapshot;
                const val boundary = part["boundary"];
                for (unsigned b = 0; b < boundary["length"].as<unsigned>(); ++b)
                {
                    const std::vector<double> pair = emscripten::convertJSArrayToNumberVector<double>(boundary[b]);
                    if (pair.size() != 2)
                        throw std::invalid_argument(
                            "runSuperelements: each boundary entry is [partPoint, residualPoint]");
                    entry.boundary.emplace_back(static_cast<base::EntityId>(pair[0]),
                                                static_cast<base::EntityId>(pair[1]));
                }
                given.push_back(std::move(entry));
            }
            const api::SuperelementAnalysisOutput output =
                api::runSuperelements(*residual.snapshot, std::move(given), analysisNamed(analysis), chosen);
            val superelements = val::array();
            for (const api::SuperelementOutput& entry : output.superelements)
            {
                val nodal = val::array();
                for (const output::NodalResultTable& table : entry.tables.nodalTables)
                    nodal.call<void>("push", nodalTableObject(table));
                val elements = val::array();
                for (const output::ElementResultTable& table : entry.tables.elementTables)
                    elements.call<void>("push", elementTableObject(table));
                val eigenvalues = val::array();
                for (const output::EigenvalueTable& table : entry.eigenvalues)
                    eigenvalues.call<void>("push", eigenvalueTableObject(table));
                val object = val::object();
                object.set("id", entry.superelementId);
                object.set("nodalTables", nodal);
                object.set("elementTables", elements);
                object.set("eigenvalues", eigenvalues);
                superelements.call<void>("push", object);
            }
            val result = val::object();
            result.set("superelements", superelements);
            result.set("diagnostics", diagnosticArray(output.diagnostics));
            return result;
        });
}

val threadingInfo()
{
    return guarded(
        []
        {
            const auto info = api::threadingInfo();
            auto result = val::object();
            result.set("enabled", info.enabled);
            result.set("maximumThreads", double(info.maximumThreads));
            result.set("activeWorkers", double(info.activeWorkers));
            return result;
        });
}

std::string version()
{
    return api::programName();
}

} // namespace

namespace oos::wasm
{
api::CondensationSettings condensationSettings(const val& given, const Model& model)
{
    api::CondensationSettings settings = condensationSettingsOf(given);
    settings.unitSet = model.automaticUnits;
    return settings;
}

val condensationSummaryObject(const api::CondensationSummary& summary)
{
    val condensation = val::object();
    condensation.set("condensedUnits", numberArray(summary.condensedUnits));
    condensation.set("fullUnits", numberArray(summary.fullUnits));
    condensation.set("interfaceDofs", static_cast<double>(summary.interfaceDofs));
    condensation.set("boundaryDofs", numberArray(summary.boundaryDofs));
    condensation.set("note", summary.note);
    condensation.set("unitByUnit", summary.isUnitByUnit);
    // "automatic": the path the solver chose and why; "" when the caller named the units.
    condensation.set("path", summary.isCondensedPath ? "condensed" : "full");
    condensation.set("pathChosen", summary.isPathChosen);
    condensation.set("pathChoice", summary.pathChoice);
    return condensation;
}

val diagnosticsObject(const std::vector<base::Diagnostic>& diagnostics)
{
    return diagnosticArray(diagnostics);
}

val optimizationResults(api::OptimizationEvaluation& point)
{
    return guarded(
        [&]
        {
            const auto& analysis = point.evaluation().analysis;
            val result = val::object();
            val nodal = val::array();
            val elements = val::array();
            val forces = val::array();
            const auto appendArrays = [&](const output::ResultArrays& tables)
            {
                for (const auto& table : tables.nodalTables)
                    nodal.call<void>("push", nodalTableObject(table));
                for (const auto& table : tables.elementTables)
                    elements.call<void>("push", elementTableObject(table));
                for (const auto& table : tables.gridPointForceTables)
                    forces.call<void>("push", gridPointForceObject(table));
            };
            appendArrays(analysis.results.arrays);
            val eigenvalues = val::array();
            auto diagnostics = analysis.results.diagnostics;
            if (analysis.modes)
            {
                appendArrays(analysis.modes->arrays);
                for (const auto& subcase : analysis.modes->subcases)
                    eigenvalues.call<void>("push", eigenvalueTableObject(subcase.eigenvalues));
            }
            if (analysis.buckling)
            {
                for (const auto& solve : analysis.buckling->solves)
                    eigenvalues.call<void>("push", eigenvalueTableObject(solve.eigenvalues));
            }
            diagnostics.insert(diagnostics.end(), point.evaluation().trackingWarnings.begin(),
                               point.evaluation().trackingWarnings.end());
            result.set("nodalTables", nodal);
            result.set("elementTables", elements);
            result.set("gridPointForces", forces);
            result.set("eigenvalues", eigenvalues);
            result.set("aeroelastic", analysis.trim ? trimResultsObject(*analysis.trim) : val::null());
            result.set("diagnostics", diagnosticArray(diagnostics));
            return result;
        });
}
} // namespace oos::wasm

EMSCRIPTEN_BINDINGS(oos_solver)
{
    using namespace emscripten;

    function("version", &version);
    function("optimizationCatalogue", &optimizationCatalogue);
    function("modelCapabilities", &modelCapabilities);
    function("threadingInfo", &threadingInfo);
    function("elementFormulations", &elementFormulations);

    class_<api::ModelInput>("ModelInput")
        .constructor<>()
        .function("setVersions", &setVersions)
        .function("setSourceCards", &setSourceCards)
        .function("setTable", &setTable)
        .function("setTable", optional_override([](api::ModelInput& input, const std::string& name, const val& bytes)
                                                { setTable(input, name, bytes, val::null()); }))
        .function("addElementTable", &addElementTable)
        .function("addPropertyTable", &addPropertyTable)
        .function("addMethodTable", &addMethodTable)
        .function("addMaterialTable", &addMaterialTable)
        .function("addLoadCardTable", &addLoadCardTable)
        .function("addAeroCardTable", &addAeroCardTable)
        .function("setDisplacementRotations", &setDisplacementRotations)
        .function("setOffsetDefinition", &setOffsetDefinition)
        .function("addModelParameterName", &addModelParameterName)
        .function("needsContactFaces", &api::ModelInput::needsContactFaces)
        .function("setElementFormulation", &setElementFormulation)
        .function("setModelFormulation", &setModelFormulation)
        .function("setFormulationGeometry", &setFormulationGeometry)
        .function("build", &buildModel);

    class_<api::AeroStaticPreload>("AeroStaticPreload")
        .smart_ptr<std::shared_ptr<api::AeroStaticPreload>>("AeroStaticPreloadPointer");
    class_<api::AeroModalBasis>("AeroModalBasis")
        .smart_ptr<std::shared_ptr<api::AeroModalBasis>>("AeroModalBasisPointer")
        .function("generalizedLoads", optional_override(
                                          [](const api::AeroModalBasis& basis, const val& forces)
                                          {
                                              return guarded(
                                                  [&]
                                                  {
                                                      const auto q = basis.generalizedLoads(numbersOf(forces));
                                                      return typedArray("Float64Array", q.data(), q.size());
                                                  });
                                          }));
    class_<api::AeroCoupling>("AeroTransfer")
        .smart_ptr<std::shared_ptr<api::AeroCoupling>>("AeroTransferPointer")
        .property("nodeIds", optional_override(
                                 [](const api::AeroCoupling& transfer)
                                 {
                                     const auto ids = transfer.nodeIds();
                                     return typedArray("Int32Array", ids.data(), ids.size());
                                 }))
        .property("boxIds", optional_override(
                                [](const api::AeroCoupling& transfer)
                                {
                                    const auto ids = transfer.boxIds();
                                    return typedArray("Int32Array", ids.data(), ids.size());
                                }))
        .function("solveStatic",
                  optional_override(
                      [](const api::AeroCoupling& t, int subcase, const val& forces)
                      { return guarded([&] { return coupledObject(t.solveStatic(subcase, numbersOf(forces))); }); }))
        .function("solveModes",
                  optional_override([](const api::AeroCoupling& t, int subcase)
                                    { return guarded([&] { return coupledObject(t.solveModes(subcase)); }); }))
        .function(
            "solveBuckling",
            optional_override([](const api::AeroCoupling& t, int subcase, const api::AeroStaticPreload& preload)
                              { return guarded([&] { return coupledObject(t.solveBuckling(subcase, preload)); }); }))
        .function("boxMotion", &boxMotion)
        .function("structuralLoads", &structuralLoads);

    class_<Model>("Model")
        .smart_ptr<std::shared_ptr<Model>>("ModelPointer")
        .function("aeroTransfer", &aeroTransfer)
        .function("tableNames", &modelTableNames)
        .function("condensationUnits", &condensationUnits)
        .function("condensationUnitTable", &condensationUnitTable)
        .function("checkSupport", &checkSupport)
        .function("surfaceEdges", &surfaceEdges);

    class_<api::AutomaticUnits>("AutomaticUnits")
        .smart_ptr<std::shared_ptr<api::AutomaticUnits>>("AutomaticUnitsPointer")
        .function("groups", &automaticUnitGroups)
        .function("apply", &applyAutomaticUnits);
    function("automaticUnits", &automaticUnits);

    function("runAnalysis", &runAnalysis);
    function("estimateRun", &estimateRun);
    function("runSuperelements", &runSuperelements);

    class_<reduction::CondensationCache>("CondensationCache")
        .smart_ptr<std::shared_ptr<reduction::CondensationCache>>("CondensationCachePointer")
        .function("statistics", &cacheStatistics)
        .function("folder", &cacheFolder)
        .function("info", &cacheInfo)
        .function("clear", &cacheClear)
        .function("verify", &cacheVerify);
    function("condensationCache", &condensationCache);
}
