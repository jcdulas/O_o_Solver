#include "oos/api/AeroCoupling.hpp"
#include "oos/api/Analyses.hpp"
#include "oos/api/AutomaticUnits.hpp"
#include "oos/api/Capabilities.hpp"
#include "oos/api/ConstraintJacobian.hpp"
#include "oos/api/Memory.hpp"
#include "oos/api/ModelInput.hpp"
#include "oos/api/Optimization.hpp"
#include "oos/api/RunEstimate.hpp"
#include "oos/base/arrow/ContractReader.hpp"
#include "oos/input/snapshot/SnapshotBuilder.hpp"
#include "oos/output/sections/ZoneDefinition.hpp"

#include <pybind11/complex.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl/filesystem.h>

#include <algorithm>
#include <filesystem>
#include <mutex>
#include <optional>

namespace py = pybind11;
using namespace oos;
using namespace pybind11::literals;

namespace
{
using Snapshot = std::shared_ptr<const input::ModelSnapshot>;
struct Model
{
    Snapshot snapshot;
    // The units of a condensed analysis in place of the components of the model: the automatic units made for this
    // snapshot (model_from_reader's condensation="automatic"), with what the dissection found; null: the components.
    std::shared_ptr<const api::ModelUnits> automaticUnits;
};
struct Point
{
    std::shared_ptr<api::OptimizationEvaluation> evaluation;
    std::mutex mutex;
};

using Numbers = py::array_t<double, py::array::c_style | py::array::forcecast | py::detail::npy_api::NPY_ARRAY_ALIGNED_>;

std::span<const double> vectorOf(const Numbers& values)
{
    if (values.ndim() != 1)
        throw py::value_error("Expected a one-dimensional vector");
    return {values.data(), static_cast<std::size_t>(values.size())};
}

// JVP blocks contain adjacent columns, VJP blocks adjacent rows.
struct ArraySink final : design::ProductSink
{
    ArraySink(double* output, std::size_t columns, bool byColumn)
        : data(output), stride(columns), columnBlocks(byColumn)
    {
    }
    void consume(const design::ProductBlock& block) override
    {
        if (block.values.empty())
            return;
        if (!columnBlocks || block.columns == stride)
        {
            std::copy(block.values.begin(), block.values.end(), data + (columnBlocks ? 0 : block.first * stride));
            return;
        }
        for (std::size_t row = 0; row < block.rows; ++row)
            std::copy_n(block.values.data() + row * block.columns, block.columns, data + row * stride + block.first);
    }
    double* data;
    std::size_t stride;
    bool columnBlocks;
};

py::array_t<double> productOutput(const py::object& out, const std::vector<py::ssize_t>& shape)
{
    if (out.is_none())
        return py::array_t<double>(shape);
    if (!py::isinstance<py::array_t<double>>(out))
        throw py::value_error("out must be a float64 NumPy array");
    auto array = py::reinterpret_borrow<py::array_t<double>>(out);
    if (!array.writeable() || !(array.flags() & py::array::c_style) ||
        reinterpret_cast<std::uintptr_t>(array.data()) % alignof(double) != 0 ||
        array.ndim() != py::ssize_t(shape.size()) || !std::equal(shape.begin(), shape.end(), array.shape()))
        throw py::value_error("out must be writable, aligned, C-contiguous and have the product shape");
    return array;
}

py::array_t<double> jvp(Point& point, const Numbers& directions, const py::object& out)
{
    const auto& evaluation = *point.evaluation;
    if ((directions.ndim() != 1 && directions.ndim() != 2) || directions.shape(0) != py::ssize_t(evaluation.x().size()))
        throw py::value_error("directions must have shape (variables,) or (variables, directions)");
    const bool batch = directions.ndim() == 2;
    const py::ssize_t count = batch ? directions.shape(1) : 1;
    if (!count)
        throw py::value_error("at least one direction is required");
    py::ssize_t rows = 0;
    for (const auto& response : evaluation.evaluation().responses)
        rows += static_cast<py::ssize_t>(response.itemCount());
    evaluation.requireOutput(rows, count);
    std::vector<py::ssize_t> shape{rows};
    if (batch)
        shape.push_back(count);
    auto result = productOutput(out, shape);
    if (!out.is_none() && result.size() && directions.size())
    {
        const auto inputStart = reinterpret_cast<std::uintptr_t>(directions.data());
        const auto outputStart = reinterpret_cast<std::uintptr_t>(result.data());
        if (inputStart < outputStart + result.nbytes() && outputStart < inputStart + directions.nbytes())
            throw py::value_error("out must not overlap directions");
    }
    ArraySink sink(result.mutable_data(), count, true);
    const std::span<const double> values(directions.data(), static_cast<std::size_t>(directions.size()));
    {
        py::gil_scoped_release unlock;
        std::lock_guard guard(point.mutex);
        (void)point.evaluation->jvp(values, count, std::min<py::ssize_t>(32, count), sink);
    }
    return result;
}

py::array_t<double> vjp(Point& point, const py::dict& weights, const py::object& out)
{
    design::ProductWeights native;
    native.rows = 1;
    bool batch = false;
    for (auto [key, value] : weights)
    {
        const auto array = py::cast<Numbers>(value);
        if (array.ndim() != 1 && array.ndim() != 2)
            throw py::value_error("weights must have shape (items,) or (sums, items)");
        const bool matrix = array.ndim() == 2;
        const auto rows = matrix ? static_cast<std::size_t>(array.shape(0)) : 1;
        if (!rows || (!native.weights.empty() && (rows != native.rows || matrix != batch)))
            throw py::value_error("all response weights must have the same rank and positive number of sums");
        batch = matrix;
        native.rows = rows;
        native.weights[py::cast<std::int32_t>(key)].assign(array.data(), array.data() + array.size());
    }
    const auto columns = point.evaluation->x().size();
    point.evaluation->requireOutput(native.rows, columns);
    std::vector<py::ssize_t> shape;
    if (batch)
        shape.push_back(static_cast<py::ssize_t>(native.rows));
    shape.push_back(static_cast<py::ssize_t>(columns));
    auto result = productOutput(out, shape);
    ArraySink sink(result.mutable_data(), columns, false);
    {
        py::gil_scoped_release unlock;
        std::lock_guard guard(point.mutex);
        (void)point.evaluation->vjp(native, std::min<std::size_t>(32, native.rows), sink);
    }
    return result;
}

py::dict hessianVector(Point& point, const py::dict& weights, const Numbers& directions)
{
    const auto n = static_cast<py::ssize_t>(point.evaluation->x().size());
    if ((directions.ndim() != 1 && directions.ndim() != 2) || directions.shape(0) != n)
        throw py::value_error("directions must have shape (variables,) or (variables, directions)");
    const auto count = directions.ndim() == 1 ? 1 : directions.shape(1);
    if (count == 0)
        throw py::value_error("at least one direction is required");
    design::ProductWeights native;
    native.rows = 1;
    for (auto [key, entry] : weights)
    {
        const auto array = py::cast<Numbers>(entry);
        const auto row = vectorOf(array);
        native.weights[py::cast<std::int32_t>(key)].assign(row.begin(), row.end());
    }
    auto values = std::make_unique<std::vector<double>>();
    const std::span<const double> input(directions.data(), static_cast<std::size_t>(directions.size()));
    design::ProductReport report;
    {
        py::gil_scoped_release release;
        std::lock_guard lock(point.mutex);
        report = point.evaluation->hessianVector(native, input, count, *values);
    }
    const auto* data = values->data();
    py::capsule owner(values.get(), [](void* pointer) { delete static_cast<std::vector<double>*>(pointer); });
    values.release();
    const std::vector<py::ssize_t> shape(directions.shape(), directions.shape() + directions.ndim());
    return py::dict("values"_a = py::array_t<double>(shape, data, owner),
                    "report"_a = py::dict("uses_buckling_tangents"_a = report.usesBucklingTangents,
                                          "uses_trim_tangents"_a = report.usesTrimTangents,
                                          "uses_modal_tangents"_a = report.usesModalTangents,
                                          "perturbed_linearisations"_a = report.perturbedLinearisations,
                                          "reason"_a = report.hessianBlocksReason));
}

base::ImportedTable importTable(const py::object& table)
{
    auto pair = table.attr("__arrow_c_array__")().cast<py::tuple>();
    if (pair.size() != 2)
        throw py::value_error("Expected an Arrow schema and array");
    auto* schema = static_cast<ArrowSchema*>(PyCapsule_GetPointer(pair[0].ptr(), "arrow_schema"));
    if (!schema)
        throw py::error_already_set();
    auto* array = static_cast<ArrowArray*>(PyCapsule_GetPointer(pair[1].ptr(), "arrow_array"));
    if (!array)
        throw py::error_already_set();
    return base::ImportedTable::takeOver(schema, array);
}

// run's condensation: None (the full path), "automatic" (the solver chooses the path), "all", "recommended", "none"
// or the IDs of the units condensed.
void setCondensedUnits(api::CondensationSettings& settings, const py::object& given)
{
    if (given.is_none())
        return;
    if (!py::isinstance<py::str>(given))
    {
        settings.units = api::CondensedUnits::Listed;
        settings.condensedUnits = given.cast<std::vector<std::int64_t>>();
        return;
    }
    const std::string name = given.cast<std::string>();
    if (name == "all")
        settings.units = api::CondensedUnits::All;
    else if (name == "recommended")
        settings.units = api::CondensedUnits::Recommended;
    else if (name == "automatic")
        settings.units = api::CondensedUnits::Automatic;
    else if (name != "none")
        throw py::value_error("Unknown condensation: " + name +
                              " (expected automatic, all, recommended, none or a list of unit IDs)");
}

// The condensation of a run or of an optimisation (api::CondensationSettings): which units of the model are
// condensed. The units are its automatic units when it was read with them, else its components.
api::CondensationSettings condensationOf(const Model& model, const py::object& condensation,
                                         const std::vector<std::int64_t>& fullUnits,
                                         const std::vector<std::int32_t>& retainedNodes, std::int32_t modeCount,
                                         const std::string& memoryMode,
                                         const std::shared_ptr<reduction::CondensationCache>& cache,
                                         const std::string& cacheModelTag)
{
    api::CondensationSettings settings;
    setCondensedUnits(settings, condensation);
    settings.unitSet = model.automaticUnits;
    settings.fullUnits = fullUnits;
    settings.retainedNodes = retainedNodes;
    if (modeCount < 0)
        throw py::value_error("mode_count must be an integer from 0");
    settings.modeCount = modeCount;
    try
    {
        settings.memoryMode = reduction::memoryModeOf(memoryMode);
    }
    catch (const std::invalid_argument& error)
    {
        throw py::value_error(error.what());
    }
    settings.cache = cache;
    settings.cacheModelTag = cacheModelTag;
    return settings;
}

// The values of a dictionary entry the caller must give.
py::object required(const py::dict& entry, const char* key, const char* what)
{
    if (!entry.contains(key))
        throw py::value_error(std::string(what) + ": expected a '" + key + "' entry");
    return entry[key];
}

// run's external_units: [{"zone": {"id", "name"?, "elements": [...], "boundary": [grid or (grid, "123456"), ...]},
// "labels": [(grid, component), ...], "stiffness": (n, n) array, "mass"?: (n, n) array}] (api::ExternalUnitSettings).
// A matrix is given row by row and column by column, one of each per label; the solver stores it by columns.
std::vector<api::ExternalUnitSettings> externalUnitsOf(const py::object& given)
{
    std::vector<api::ExternalUnitSettings> units;
    if (given.is_none())
        return units;
    const auto matrix = [](const py::object& values, std::size_t size, const char* name)
    {
        const auto array = py::cast<Numbers>(values);
        if (array.ndim() != 2 || array.shape(0) != py::ssize_t(size) || array.shape(1) != py::ssize_t(size))
            throw py::value_error(std::string("external_units: expected ") + name + " of shape (labels, labels)");
        std::vector<double> columns(size * size);
        for (std::size_t j = 0; j < size; ++j)
            for (std::size_t i = 0; i < size; ++i)
                columns[j * size + i] = array.at(i, j);
        return columns;
    };
    for (const py::handle item : given)
    {
        const auto entry = py::cast<py::dict>(item);
        const auto zone = py::cast<py::dict>(required(entry, "zone", "external_units"));
        api::ExternalUnitSettings unit;
        unit.zone.id = py::cast<std::int32_t>(required(zone, "id", "external_units zone"));
        if (zone.contains("name"))
            unit.zone.name = py::cast<std::string>(zone["name"]);
        unit.zone.elements = py::cast<std::vector<std::int32_t>>(required(zone, "elements", "external_units zone"));
        if (zone.contains("boundary"))
            for (const py::handle point : zone["boundary"])
            {
                // A grid point alone takes its six components.
                output::ZoneBoundaryPoint boundary;
                const bool isPair = py::isinstance<py::sequence>(point) && !py::isinstance<py::str>(point);
                const auto pair = isPair ? py::cast<py::sequence>(point) : py::sequence();
                if (isPair && py::len(pair) != 2)
                    throw py::value_error("external_units: each boundary point is a grid ID or (grid, components)");
                const py::object grid = isPair ? py::object(pair[0]) : py::reinterpret_borrow<py::object>(point);
                boundary.grid = py::cast<std::int32_t>(grid);
                boundary.components = output::componentMaskOf(isPair ? py::cast<std::string>(pair[1]) : "123456");
                unit.zone.boundary.push_back(std::move(boundary));
            }
        for (const py::handle label : required(entry, "labels", "external_units"))
        {
            const auto pair = py::cast<std::vector<std::int32_t>>(label);
            if (pair.size() != 2)
                throw py::value_error("external_units: each label is (grid, component)");
            unit.labels.push_back({reduction::UnitPointKind::Grid, pair[0], reduction::FastenerSide::None,
                                   static_cast<std::uint8_t>(pair[1])});
        }
        unit.stiffness = matrix(required(entry, "stiffness", "external_units"), unit.labels.size(), "stiffness");
        if (entry.contains("mass") && !entry["mass"].is_none())
            unit.mass = matrix(entry["mass"], unit.labels.size(), "mass");
        units.push_back(std::move(unit));
    }
    return units;
}

// run's envelopes: [(kind, quantity, mode), ...] or [{"kind", "quantity", "mode"}, ...] (output::EnvelopeSpec).
std::vector<output::EnvelopeSpec> envelopesOf(const py::object& given)
{
    std::vector<output::EnvelopeSpec> envelopes;
    if (given.is_none())
        return envelopes;
    for (const py::handle item : given)
    {
        if (py::isinstance<py::dict>(item))
        {
            const auto entry = py::cast<py::dict>(item);
            envelopes.push_back({py::cast<std::string>(required(entry, "kind", "envelopes")),
                                 py::cast<std::string>(required(entry, "quantity", "envelopes")),
                                 py::cast<std::string>(required(entry, "mode", "envelopes"))});
            continue;
        }
        const auto names = py::cast<std::vector<std::string>>(item);
        if (names.size() != 3)
            throw py::value_error("envelopes: each item is (kind, quantity, mode)");
        envelopes.push_back({names[0], names[1], names[2]});
    }
    return envelopes;
}

api::Analysis analysis(const std::string& name)
{
    if (name == "statics")
        return api::Analysis::Statics;
    if (name == "modes")
        return api::Analysis::Modes;
    if (name == "buckling")
        return api::Analysis::Buckling;
    if (name == "aeroelastic")
        return api::Analysis::Aeroelastic;
    throw py::value_error("Expected statics, modes, buckling or aeroelastic");
}

template <class Buffer>
py::array view(const Buffer& data, const py::object& owner, std::vector<py::ssize_t> shape = {})
{
    using T = std::remove_cv_t<std::remove_pointer_t<decltype(data.data())>>;
    if (shape.empty())
        shape.push_back(static_cast<py::ssize_t>(data.size()));
    py::array_t<T> result(shape, data.data(), owner);
    result.attr("setflags")(false);
    return result;
}

// Hand the computed vector to NumPy without copying its data across the coupling interface.
py::array_t<double> ownedArray(std::vector<double> values, std::vector<py::ssize_t> shape)
{
    auto storage = std::make_unique<std::vector<double>>(std::move(values));
    const double* data = storage->data();
    py::capsule owner(storage.get(), [](void* p) { delete static_cast<std::vector<double>*>(p); });
    storage.release();
    return py::array_t<double>(shape, data, owner);
}

// The tables of a result as dictionaries whose arrays are read-only views over the native storage that `owner` keeps
// alive.
py::list nodalTables(const output::ResultArrays& tables, const py::object& owner)
{
    py::list nodal;
    for (const auto& t : tables.nodalTables)
        nodal.append(py::dict("kind"_a = t.kind, "subcase"_a = t.subcase, "step"_a = t.step,
                              "eigenvalue"_a = t.eigenvalue, "ids"_a = view(t.ids, owner),
                              "point_types"_a = view(t.pointTypes, owner),
                              "values"_a = view(t.values, owner, {py::ssize_t(t.rowCount()), 6})));
    return nodal;
}

py::list elementTables(const output::ResultArrays& tables, const py::object& owner)
{
    py::list elements;
    for (const auto& t : tables.elementTables)
        elements.append(
            py::dict("kind"_a = t.kind, "element_type"_a = t.elementType, "subcase"_a = t.subcase, "step"_a = t.step,
                     "eigenvalue"_a = t.eigenvalue, "components"_a = t.components, "ids"_a = view(t.ids, owner),
                     "node_ids"_a = view(t.nodeIds, owner), "layers"_a = view(t.layers, owner),
                     "positions"_a = view(t.positions, owner),
                     "values"_a = view(t.values, owner, {py::ssize_t(t.rowCount()), py::ssize_t(t.componentCount())})));
    return elements;
}

py::list eigenvalueTables(const std::vector<output::EigenvalueTable>& tables, const py::object& owner)
{
    py::list eigen;
    for (const auto& t : tables)
        eigen.append(py::dict("subcase"_a = t.subcase, "rows"_a = view(t.rows, owner)));
    return eigen;
}

py::dict diagnosticDict(const base::Diagnostic& d)
{
    return py::dict("severity"_a = base::severityName(d.severity), "code"_a = d.code, "message"_a = d.message,
                    "card"_a = d.card, "id"_a = d.id, "field"_a = d.field);
}

py::list diagnosticList(const std::vector<base::Diagnostic>& diagnostics)
{
    py::list list;
    for (const auto& d : diagnostics)
        list.append(diagnosticDict(d));
    return list;
}

// What the plan of a condensed path decided (api::CondensationSummary).
py::dict condensationDict(const api::CondensationSummary& summary)
{
    return py::dict("condensed_units"_a = summary.condensedUnits, "full_units"_a = summary.fullUnits,
                    "interface_dofs"_a = summary.interfaceDofs, "boundary_dofs"_a = summary.boundaryDofs,
                    "note"_a = summary.note, "unit_by_unit"_a = summary.isUnitByUnit,
                    // "automatic": the path the solver chose and why; "" when the caller named the units.
                    "path"_a = summary.isCondensedPath ? "condensed" : "full",
                    "path_chosen"_a = summary.isPathChosen, "path_choice"_a = summary.pathChoice);
}

// The envelopes of a static run: per row the extreme over the load cases and the subcase that gives it.
py::list envelopeTables(const std::vector<output::EnvelopeTable>& tables, const py::object& owner)
{
    py::list envelopes;
    for (const auto& t : tables)
        envelopes.append(py::dict("kind"_a = t.kind, "element_type"_a = t.elementType, "quantity"_a = t.quantity,
                                  "mode"_a = t.mode, "ids"_a = view(t.ids, owner),
                                  "node_ids"_a = view(t.nodeIds, owner), "layers"_a = view(t.layers, owner),
                                  "positions"_a = view(t.positions, owner), "values"_a = view(t.values, owner),
                                  "cases"_a = view(t.cases, owner)));
    return envelopes;
}

// The modal effective masses of each subcase that asks for them (ModalEffectiveMassOutput): per mode six components in
// the order T1, T2, T3, R1, R2, R3, the 6 × 6 matrices as arrays.
py::list modalEffectiveMassTables(const std::vector<output::ModalEffectiveMassTable>& tables, const py::object& owner)
{
    py::list list;
    for (const output::ModalEffectiveMassTable& table : tables)
    {
        py::list rows;
        for (const output::ModalEffectiveMassRow& row : table.rows)
            rows.append(py::dict(
                "mode"_a = row.mode, "cycles"_a = row.cycles, "participation"_a = view(row.participation, owner),
                "effective_mass"_a = view(row.effectiveMass, owner),
                "effective_weight"_a = view(row.effectiveWeight, owner), "fraction"_a = view(row.fraction, owner),
                "fraction_sum"_a = view(row.fractionSum, owner)));
        list.append(py::dict("subcase"_a = table.subcase, "reference_point"_a = table.referencePoint,
                             "rigid_body_mass"_a = view(table.rigidBodyMass, owner, {6, 6}),
                             "effective_mass_matrix"_a = view(table.effectiveMassMatrix, owner, {6, 6}),
                             "total_participation"_a = view(table.totalParticipation, owner),
                             "total_effective_mass"_a = view(table.totalEffectiveMass, owner),
                             "total_effective_weight"_a = view(table.totalEffectiveWeight, owner), "rows"_a = rows));
    }
    return list;
}

// The grid point weight generator (WeightReferenceNode): the matrices MO (6 × 6), S, I(S) and Q (3 × 3) as arrays, one
// centre of gravity per mass axis.
py::dict gridPointWeightDict(const assembly::GridPointWeight& weight, const py::object& owner)
{
    py::list centres;
    for (const base::Vec3& centre : weight.centresOfGravity)
        centres.append(view(centre.components, owner));
    return py::dict("reference_point"_a = weight.referencePoint,
                    "reference_position"_a = view(weight.referencePosition.components, owner),
                    "rigid_body_mass"_a = view(weight.rigidBodyMass.values, owner, {6, 6}),
                    "mass_axes"_a = view(weight.massAxes.values, owner, {3, 3}),
                    "masses"_a = view(weight.masses, owner), "centres_of_gravity"_a = centres,
                    "inertia"_a = view(weight.inertia.values, owner, {3, 3}),
                    "principal_inertia"_a = view(weight.principalInertia, owner),
                    "principal_axes"_a = view(weight.principalAxes.values, owner, {3, 3}));
}

py::dict results(api::AnalysisOutput&& run)
{
    auto owner = py::cast(std::make_shared<api::AnalysisOutput>(std::move(run)));
    const auto& r = owner.cast<const api::AnalysisOutput&>();
    py::list forces;
    for (const auto& t : r.tables.gridPointForceTables)
        forces.append(py::dict("subcase"_a = t.subcase, "names"_a = t.names, "node_ids"_a = view(t.nodeIds, owner),
                               "element_ids"_a = view(t.elementIds, owner),
                               "name_indices"_a = view(t.nameIndices, owner),
                               "values"_a = view(t.values, owner, {py::ssize_t(t.rowCount()), 6})));
    py::dict stages;
    for (const auto& stage : r.report.stages)
        stages[py::str(stage.name)] = stage.seconds;
    const py::dict report("threads"_a = r.report.threads, "kernel"_a = r.report.kernel, "dofs"_a = r.report.dofs,
                          "solved_dofs"_a = r.report.solvedDofs, "factorisations"_a = r.report.factorisations,
                          "seconds"_a = r.report.seconds, "stages"_a = stages,
                          "peak_budget_bytes"_a = r.report.peakBudgetBytes);
    // Normal modes and buckling: "lanczos", "substructuring", "out_of_core" or "condensed"; "" otherwise.
    report["eigen_solver"] = r.report.eigenSolver == "outOfCore" ? std::string("out_of_core") : r.report.eigenSolver;
    // The transverse shear of each laminate property of the shells, along the material axes x and y.
    py::list laminates;
    for (const auto& row : r.report.laminateShear)
        laminates.append(py::dict("card"_a = row.card, "prop_id"_a = row.propId,
                                  "stiffness"_a = py::make_tuple(row.stiffness[0], row.stiffness[1]),
                                  "factor"_a = py::make_tuple(row.factor[0], row.factor[1])));
    report["laminate_shear"] = laminates;
    py::dict out("nodal_tables"_a = nodalTables(r.tables, owner), "element_tables"_a = elementTables(r.tables, owner),
                 "grid_point_forces"_a = forces, "eigenvalues"_a = eigenvalueTables(r.eigenvalues, owner),
                 "envelopes"_a = envelopeTables(r.envelopes, owner), "diagnostics"_a = diagnosticList(r.diagnostics),
                 "report"_a = report);
    out["modal_effective_masses"] = modalEffectiveMassTables(r.modalEffectiveMasses, owner);
    // None without WeightReferenceNode, and on the condensed path, which says so.
    out["grid_point_weight"] =
        r.gridPointWeight ? py::object(gridPointWeightDict(*r.gridPointWeight, owner)) : py::none();
    // What the plan of a condensed analysis decided; None on the full path.
    out["condensation"] = r.condensation ? py::object(condensationDict(*r.condensation)) : py::none();
    if (r.selectedQuarticShells)
        out["selected_quartic_shells"] = view(*r.selectedQuarticShells, owner);
    if (r.aeroelastic)
    {
        const solutions::TrimResults& trim = *r.aeroelastic;
        py::list subcases;
        for (const auto& s : trim.subcases)
        {
            py::dict variables;
            for (const auto& v : s.variables)
                variables[py::str(v.label)] = v.value;
            // The monitor points by name: the loads of a MonitorIntegratedLoad (and of the points the trim adds) per
            // contribution (rigid air, elastic restrained, inertial, rigid applied, restrained applied), the
            // resultant of a MonitorNodeForceSum, the displacement of a MonitorDisplacement (six values each, along
            // and about the axes of CD; with the same five contributions where the analysis gives them, None
            // otherwise), the Cn and Cm of each strip of a MonitorChordNormalCoeffs.
            py::list monitorLoads;
            // A hinge moment point is named after its control surface: the component tells its points apart.
            for (std::size_t i = 0; i < s.monitorLoads.size(); ++i)
                monitorLoads.append(py::dict(
                    "name"_a = trim.monitorPoints.at(i).name, "component"_a = trim.monitorPoints.at(i).component,
                    "is_aerodynamic"_a = trim.monitorPoints.at(i).isAerodynamic, "loads"_a = s.monitorLoads[i]));
            py::list monitor3Loads;
            for (std::size_t i = 0; i < s.monitor3Loads.size(); ++i)
                monitor3Loads.append(py::dict("name"_a = trim.monitorPoints3.at(i).name, "loads"_a = s.monitor3Loads[i],
                                              "contributions"_a = i < s.monitor3Contributions.size()
                                                                      ? py::cast(s.monitor3Contributions[i])
                                                                      : py::object(py::none())));
            py::list displacements;
            for (std::size_t i = 0; i < s.monitorDisplacements.size(); ++i)
                displacements.append(py::dict("name"_a = trim.monitorDisplacements.at(i).name,
                                              "displacements"_a = s.monitorDisplacements[i]));
            py::list coefficients;
            for (std::size_t i = 0; i < s.chordCoefficients.size(); ++i)
                coefficients.append(py::dict("name"_a = trim.chordStrips.at(i).definition.name,
                                             "rigid"_a = s.chordCoefficients[i].rigid,
                                             "elastic_restrained"_a = s.chordCoefficients[i].elasticRestrained));
            subcases.append(
                py::dict("subcase"_a = s.subcase, "mach"_a = s.mach, "dynamic_pressure"_a = s.dynamicPressure,
                         "variables"_a = variables, "pressures"_a = view(s.pressures, owner),
                         "box_forces"_a = view(s.boxForces, owner), "box_moments"_a = view(s.boxMoments, owner),
                         // A trim with redundant control surfaces, and what sits on one of its limits.
                         "is_redundant"_a = s.isRedundant, "limits_reached"_a = s.limitsReached,
                         // The position limits of each control surface at the dynamic pressure of the subcase.
                         "position_limits"_a = s.positionLimits, "monitor_loads"_a = monitorLoads,
                         "monitor3_loads"_a = monitor3Loads, "monitor_displacements"_a = displacements,
                         "chord_coefficients"_a = coefficients));
        }
        // The strips of each MonitorChordNormalCoeffs: their boxes from the leading edge, the middle of the leading
        // edge in the aerodynamic frame, the chord and the area.
        py::list chordStrips;
        for (const auto& point : trim.chordStrips)
        {
            py::list strips;
            for (const auto& strip : point.strips)
                strips.append(py::dict("box_ids"_a = strip.boxIds, "leading_edge"_a = strip.leadingEdge.components,
                                       "chord"_a = strip.chord, "area"_a = strip.area));
            chordStrips.append(py::dict("name"_a = point.definition.name, "label"_a = point.definition.label,
                                        "moment_chord_fraction"_a = point.definition.momentChordFraction,
                                        "strips"_a = strips));
        }
        // The divergence analyses: per subcase and Mach number, the lowest divergence dynamic pressures and the roots
        // of smallest modulus as complex dynamic pressures (as many as the method of complex eigenvalues of the
        // subcase asks for when it asks for more).
        py::list divergence;
        for (const auto& s : r.aeroelastic->divergence)
        {
            py::list machs;
            for (const auto& m : s.machs)
                machs.append(py::dict("mach"_a = m.mach, "dynamic_pressures"_a = view(m.dynamicPressures, owner),
                                      "roots"_a = m.roots, "is_complete"_a = m.isComplete));
            divergence.append(py::dict("subcase"_a = s.subcase, "divergence_set"_a = s.divergenceSet,
                                       "root_count"_a = s.rootCount, "extracted_count"_a = s.extractedCount,
                                       "method_id"_a = s.methodId, "method_name"_a = s.methodName, "machs"_a = machs));
        }
        out["aeroelastic"] = py::dict("box_ids"_a = view(trim.boxIds, owner), "subcases"_a = subcases,
                                      "divergence"_a = divergence, "chord_strips"_a = chordStrips);
    }
    return out;
}
py::dict coupledResults(api::AeroCoupledResult run)
{
    auto out = results(std::move(run.analysis));
    py::list motions;
    for (auto& motion : run.boxMotions)
    {
        const auto n = static_cast<py::ssize_t>(motion.plunge.size());
        motions.append(py::dict("plunge"_a = ownedArray(std::move(motion.plunge), {n}),
                                "slope"_a = ownedArray(std::move(motion.slope), {n})));
    }
    out["box_motions"] = motions;
    if (run.preload) out["preload"] = py::cast(run.preload);
    if (run.modalBasis) out["modal_basis"] = py::cast(run.modalBasis);
    return out;
}

// What a cache did since it was opened, in this process.
py::dict statisticsDict(const reduction::CacheStatistics& statistics)
{
    py::dict causes;
    for (const auto& [cause, count] : statistics.missCauses)
        causes[py::str(cause)] = count;
    return py::dict("memory_hits"_a = statistics.memoryHits, "disk_hits"_a = statistics.diskHits,
                    "misses"_a = statistics.misses, "stores"_a = statistics.stores,
                    "refused_stores"_a = statistics.refusedStores, "evictions"_a = statistics.evictions,
                    "refused_files"_a = statistics.refusedFiles, "bytes_read"_a = statistics.bytesRead,
                    "bytes_written"_a = statistics.bytesWritten, "miss_causes"_a = causes);
}

// Normal modes and buckling: the eigenvalue solver of a run (api::EigenSolverSettings).
api::EigenSolverSettings eigenSolverOf(const std::string& eigenSolver, const std::optional<std::string>& scratchDir,
                                       double cutoffFactor)
{
    api::EigenSolverSettings settings;
    if (eigenSolver == "substructuring")
        settings.solver = api::EigenSolver::Substructuring;
    else if (eigenSolver == "out_of_core")
        settings.solver = api::EigenSolver::OutOfCore;
    else if (eigenSolver != "lanczos")
        throw py::value_error("Unknown eigen_solver: " + eigenSolver +
                              " (expected lanczos, substructuring or out_of_core)");
    settings.scratchFolder = scratchDir.value_or(std::string());
    settings.cutoffFactor = cutoffFactor;
    return settings;
}

// The estimate of one path of a run (api::PathEstimate): "fits" is None for a path without an estimate;
// "lower_bound" says that "memory_bytes" is what the path needs at least.
py::dict pathEstimateDict(const api::PathEstimate& path)
{
    py::list terms;
    for (const api::MemoryTerm& term : path.terms)
        terms.append(py::dict("name"_a = term.name, "bytes"_a = term.bytes));
    return py::dict("estimated"_a = path.isEstimated, "lower_bound"_a = path.isLowerBound,
                    "memory_bytes"_a = path.memoryBytes,
                    "fits"_a = path.isEstimated ? py::object(py::bool_(path.fits)) : py::none(), "terms"_a = terms,
                    "note"_a = path.note);
}

// Whether a run fits the memory it may use (api::RunEstimate).
py::dict estimateDict(const api::RunEstimate& estimate)
{
    return py::dict("budget_bytes"_a = estimate.budgetBytes, "dofs"_a = estimate.dofs,
                    "solved_dofs"_a = estimate.solvedDofs, "full"_a = pathEstimateDict(estimate.full),
                    "condensed"_a = pathEstimateDict(estimate.condensed),
                    // The path a run with these settings takes, and whether it fits (None: no estimate of it).
                    "path"_a = estimate.isCondensedPath ? "condensed" : "full",
                    "path_choice"_a = estimate.pathChoice,
                    "fits"_a = estimate.fits ? py::object(py::bool_(*estimate.fits)) : py::none(),
                    "advice"_a = estimate.advice, "diagnostics"_a = diagnosticList(estimate.diagnostics),
                    "seconds"_a = estimate.seconds);
}

// The settings every run takes: the subcases, the memory and the threads.
api::AnalysisSettings baseSettings(const std::vector<std::int32_t>& subcases, std::uint64_t memoryBytes,
                                   std::optional<std::size_t> threads)
{
    api::AnalysisSettings settings;
    settings.subcases = subcases;
    // 0: the memory the machine has left (api::AnalysisSettings::memoryBytes).
    settings.memoryBytes = memoryBytes;
    settings.threads = threads.value_or(api::AUTOMATIC_THREADS);
    return settings;
}

} // namespace

PYBIND11_MODULE(_native, m)
{
    PYBIND11_NUMPY_DTYPE(output::EigenvalueRow, mode, extractionOrder, eigenvalue, radians, cycles, generalizedMass,
                         generalizedStiffness);
    py::class_<api::AnalysisOutput, std::shared_ptr<api::AnalysisOutput>>(m, "_ResultStorage");
    py::class_<api::SuperelementAnalysisOutput, std::shared_ptr<api::SuperelementAnalysisOutput>>(
        m, "_SuperelementStorage");
    py::class_<design::DesignGradients, std::shared_ptr<design::DesignGradients>>(m, "_GradientStorage");
    py::class_<input::SnapshotBuilder>(m, "_Builder")
        .def(py::init<>())
        .def("formulation", &input::SnapshotBuilder::setModelFormulation)
        .def("geometry",
             // The geometry declarations as flat lists (api::ModelInput::FormulationGeometryLists).
             [](input::SnapshotBuilder& b, const std::vector<std::int32_t>& smoothEdges,
                const std::vector<std::int32_t>& sharpEdges, const std::vector<std::int32_t>& rawEdges,
                const std::vector<std::int32_t>& rawElements, const std::vector<std::int32_t>& lineContinuations,
                const std::vector<std::int32_t>& lineEnds, const std::vector<std::int32_t>& normalGrids,
                const std::vector<double>& normalDirections)
             {
                 api::ModelInput::FormulationGeometryLists lists;
                 lists.smoothEdges = smoothEdges;
                 lists.sharpEdges = sharpEdges;
                 lists.rawEdges = rawEdges;
                 lists.rawElements = rawElements;
                 lists.lineContinuations = lineContinuations;
                 lists.lineEnds = lineEnds;
                 lists.normalGrids = normalGrids;
                 lists.normalDirections = normalDirections;
                 try
                 {
                     b.setFormulationGeometry(api::formulationGeometryOf(lists));
                 }
                 catch (const std::invalid_argument& error)
                 {
                     throw py::value_error(error.what());
                 }
             })
        .def("offset", &input::SnapshotBuilder::setOffsetDefinitionValue)
        // The names of the parameters of the ModelParams cards (their `name` column, a list per card): the analyses
        // name those they do not read, as the C++ and JavaScript inputs give them (parameter-not-read).
        .def("model_parameters",
             [](input::SnapshotBuilder& b, const py::object& t)
             {
                 const base::ContractReader reader(
                     importTable(t), base::TableContract{"ModelParams", {base::ColumnContract{"name", "list<utf8>"}}});
                 const base::TextListView names = reader.textLists("name", base::NullPolicy::Allow);
                 for (std::int64_t row = 0; row < names.size(); ++row)
                     for (std::int64_t item = 0; item < names.count(row); ++item)
                         b.addModelParameterName(std::string(names.at(row, item)));
             })
        .def("versions", &input::SnapshotBuilder::setVersions)
        .def("cards",
             [](input::SnapshotBuilder& b, const std::map<std::string, std::int64_t>& counts)
             {
                 std::vector<input::SourceCard> cards;
                 for (const auto& [name, n] : counts)
                     cards.push_back({name, n});
                 b.setSourceCards(std::move(cards));
             })
        .def("rotations",
             [](input::SnapshotBuilder& b, const py::array_t<double, py::array::c_style>& values)
             {
                 if (values.ndim() != 3 || values.shape(1) != 3 || values.shape(2) != 3)
                     throw py::value_error("Expected displacement rotations with shape (nodes, 3, 3)");
                 // The Reader creates a fresh array for this snapshot. Retain its buffer across native solves.
                 auto owner = std::shared_ptr<const void>(values.inc_ref().ptr(),
                                                          [](const void* p)
                                                          {
                                                              py::gil_scoped_acquire lock;
                                                              Py_DECREF(static_cast<PyObject*>(const_cast<void*>(p)));
                                                          });
                 b.setCdRotations({{values.data(), static_cast<std::size_t>(values.size())}, std::move(owner)});
             })
        .def("table",
             [](input::SnapshotBuilder& b, const std::string& role, const py::object& t)
             {
                 auto id = input::findTableRole(role);
                 if (!id)
                     throw py::value_error("Unknown table role: " + role);
                 b.setTable(*id, importTable(t));
             })
        .def("needs_contact_faces", &input::SnapshotBuilder::needsContactFaces)
        .def("card",
             [](input::SnapshotBuilder& b, const std::string& group, const std::string& name, const py::object& t)
             {
                 auto data = importTable(t);
                 if (group == "elements")
                     b.addElementBatch(name, std::move(data));
                 else if (group == "properties")
                     b.addPropertyTable(name, std::move(data));
                 else if (group == "methods")
                     b.addMethodTable(name, "id", std::move(data));
                 else if (group == "materials")
                     b.addMaterialCardTable(name, std::move(data));
                 else if (group == "loads")
                     b.addLoadCardTable(name, std::move(data));
                 else if (group == "aero")
                     b.addAeroCardTable(name, api::ModelInput::aeroCardIdColumn(name), std::move(data));
                 else
                     throw py::value_error("Unknown card category: " + group);
             })
        .def("build",
             [](input::SnapshotBuilder& b)
             { return Model{std::make_shared<input::ModelSnapshot>(b.build()), nullptr}; });
    py::class_<api::AeroStaticPreload, std::shared_ptr<api::AeroStaticPreload>>(m, "AeroStaticPreload");
    py::class_<api::AeroModalBasis, std::shared_ptr<api::AeroModalBasis>>(m, "AeroModalBasis")
        .def("generalized_loads", [](const api::AeroModalBasis& modes, const Numbers& forces) {
            const auto f = vectorOf(forces);
            auto q = [&] { py::gil_scoped_release release; return modes.generalizedLoads(f); }();
            const auto n = static_cast<py::ssize_t>(q.size());
            return ownedArray(std::move(q), {n});
        }, py::arg("box_forces"));
    py::class_<api::AeroCoupling, std::shared_ptr<api::AeroCoupling>>(m, "AeroTransfer")
        .def("solve_static", [](const api::AeroCoupling& t, int subcase, const Numbers& forces) {
            const auto f = vectorOf(forces);
            return coupledResults([&] { py::gil_scoped_release release; return t.solveStatic(subcase, f); }());
        }, py::arg("subcase"), py::arg("box_forces"))
        .def("solve_modes", [](const api::AeroCoupling& t, int subcase) {
            return coupledResults([&] { py::gil_scoped_release release; return t.solveModes(subcase); }());
        }, py::arg("subcase"))
        .def("solve_buckling", [](const api::AeroCoupling& t, int subcase, const api::AeroStaticPreload& preload) {
            return coupledResults([&] { py::gil_scoped_release release; return t.solveBuckling(subcase, preload); }());
        }, py::arg("subcase"), py::arg("preload"))
        .def_property_readonly("node_ids", [](const api::AeroCoupling& t) {
            return py::array_t<std::int32_t>(t.nodeIds().size(), t.nodeIds().data());
        })
        .def_property_readonly("box_ids", [](const api::AeroCoupling& t) {
            return py::array_t<std::int32_t>(t.boxIds().size(), t.boxIds().data());
        })
        .def("box_motion", [](const api::AeroCoupling& t, const Numbers& u) {
            if (u.ndim() != 2 || u.shape(0) != static_cast<py::ssize_t>(t.nodeIds().size()) || u.shape(1) != 6)
                throw py::value_error("nodal motion must have shape (number of spline nodes, 6)");
            auto motion = [&] {
                py::gil_scoped_release release;
                return t.boxMotion({u.data(), static_cast<std::size_t>(u.size())});
            }();
            const auto n = static_cast<py::ssize_t>(t.boxIds().size());
            return py::dict("plunge"_a = ownedArray(std::move(motion.plunge), {n}),
                            "slope"_a = ownedArray(std::move(motion.slope), {n}));
        }, py::arg("nodal_motion"))
        .def("structural_loads", [](const api::AeroCoupling& t, const Numbers& forces) {
            const auto input = vectorOf(forces);
            auto loads = [&] {
                py::gil_scoped_release release;
                return t.structuralLoads(input);
            }();
            return ownedArray(std::move(loads), {static_cast<py::ssize_t>(t.nodeIds().size()), 6});
        }, py::arg("box_forces"));
    py::class_<reduction::CondensationCache, std::shared_ptr<reduction::CondensationCache>>(m, "CondensationCache")
        .def_property_readonly("folder",
                               [](const reduction::CondensationCache& cache) -> py::object
                               {
                                   // The folder of the cache on disk; None for a cache in memory.
                                   return cache.folder() ? py::cast(*cache.folder()) : py::none();
                               })
        .def("statistics", [](const reduction::CondensationCache& cache) { return statisticsDict(cache.statistics()); })
        .def("info",
             [](const reduction::CondensationCache& cache)
             {
                 // What the cache holds: sizes and counts per kind, on disk and in memory, its limits, its least
                 // recently used entries.
                 const reduction::CacheInfo info = [&]
                 {
                     py::gil_scoped_release unlock;
                     return cache.info();
                 }();
                 py::list oldest;
                 for (const reduction::CacheEntrySummary& entry : info.oldest)
                     oldest.append(py::dict("file_name"_a = entry.fileName,
                                            "kind"_a = reduction::cacheEntryKindName(entry.kind),
                                            "unit_id"_a = entry.unitId, "model_tag"_a = entry.modelTag,
                                            "bytes"_a = entry.bytes, "last_used"_a = entry.lastUsed));
                 return py::dict("folder"_a = info.folder ? py::cast(*info.folder) : py::none(),
                                 "max_bytes"_a = info.limits.totalBytes,
                                 "recovery_max_bytes"_a = info.limits.recoveryBytes,
                                 "max_age_seconds"_a = info.limits.maxAge.count(),
                                 "reduction_bytes"_a = info.reductionBytes, "recovery_bytes"_a = info.recoveryBytes,
                                 "reduction_entries"_a = info.reductionEntries,
                                 "recovery_entries"_a = info.recoveryEntries, "unit_count"_a = info.unitCount,
                                 "memory_bytes"_a = info.memoryBytes, "memory_entries"_a = info.memoryEntries,
                                 "oldest"_a = oldest, "statistics"_a = statisticsDict(info.statistics));
             })
        .def(
            "clear",
            [](reduction::CondensationCache& cache, const std::optional<std::string>& kind,
               std::optional<std::int64_t> usedBefore, const std::optional<std::string>& modelTag)
            {
                // Removes the entries the arguments select (all of them when none is given), on disk and in memory,
                // but those a running analysis uses.
                reduction::CacheClearFilter filter;
                if (kind && *kind == "reduction")
                    filter.kind = reduction::CacheEntryKind::Reduction;
                else if (kind && *kind == "recovery_data")
                    filter.kind = reduction::CacheEntryKind::RecoveryData;
                else if (kind)
                    throw py::value_error("Unknown kind: " + *kind + " (expected reduction or recovery_data)");
                filter.usedBefore = usedBefore;
                filter.modelTag = modelTag;
                const reduction::CacheClearResult result = [&]
                {
                    py::gil_scoped_release unlock;
                    return cache.clear(filter);
                }();
                return py::dict("removed_entries"_a = result.removedEntries, "removed_bytes"_a = result.removedBytes,
                                "kept_in_use"_a = result.keptInUse);
            },
            py::kw_only(), py::arg("kind") = py::none(), py::arg("used_before") = py::none(),
            py::arg("model_tag") = py::none())
        .def("verify",
             [](const reduction::CondensationCache& cache)
             {
                 // Reads every file of the folder in full and lists those that do not read back, without removing
                 // them.
                 const std::vector<reduction::CacheFileProblem> problems = [&]
                 {
                     py::gil_scoped_release unlock;
                     return cache.verify();
                 }();
                 py::list list;
                 for (const reduction::CacheFileProblem& problem : problems)
                     list.append(py::dict("file_name"_a = problem.fileName, "refusal"_a = problem.refusal));
                 return list;
             });
    m.def(
        "condensation_cache",
        [](std::uint64_t memoryBytes, const std::optional<std::filesystem::path>& folder, std::uint64_t maxBytes,
           std::uint64_t recoveryMaxBytes, std::int64_t maxAgeSeconds)
        {
            api::CondensationCacheSettings settings;
            settings.memoryBytes = memoryBytes;
            settings.folder = folder.value_or(std::filesystem::path());
            settings.maxBytes = maxBytes;
            settings.recoveryMaxBytes = recoveryMaxBytes;
            settings.maxAgeSeconds = maxAgeSeconds;
            return api::makeCondensationCache(settings);
        },
        py::arg("memory_bytes") = 0, py::kw_only(), py::arg("folder") = py::none(), py::arg("max_bytes") = 0,
        py::arg("recovery_max_bytes") = 0, py::arg("max_age_seconds") = 0);
    m.def("version", [] { return api::programName(); });
    // The large working blocks the solver keeps between two analyses (oos/api/Memory.hpp).
    m.def("kept_memory",
          []
          {
              const api::KeptMemoryInfo info = api::keptMemory();
              return py::dict("bytes"_a = info.bytes, "limit_bytes"_a = info.limitBytes,
                              "beyond_peak"_a = info.goesBeyondPeak);
          });
    m.def("set_kept_memory_limit", [](std::uint64_t bytes) { api::setKeptMemoryLimit(bytes); }, py::arg("bytes"));
    m.def("set_kept_memory_beyond_peak", [](bool isAllowed) { api::setKeptMemoryBeyondPeak(isAllowed); },
          py::arg("allowed"));
    m.def("release_kept_memory", [] { api::releaseKeptMemory(); });
    m.def("element_formulations",
          []
          {
              // Every element card the solver computes with its formulations, the default first.
              py::list list;
              for (const api::ElementFormulations& entry : api::elementFormulations())
                  list.append(py::dict("card"_a = entry.card, "formulations"_a = entry.formulations));
              return list;
          });
    py::class_<api::AutomaticUnits, std::shared_ptr<api::AutomaticUnits>>(m, "_AutomaticUnits")
        .def("groups",
             [](const api::AutomaticUnits& units)
             {
                 // What the model library is asked for: (group ID, its element IDs) pairs.
                 py::list groups;
                 for (const api::UnitGroup& group : units.groups())
                     groups.append(py::make_tuple(
                         group.id, py::array_t<std::int32_t>(static_cast<py::ssize_t>(group.elementIds.size()),
                                                             group.elementIds.data())));
                 return groups;
             })
        .def("apply",
             [](const api::AutomaticUnits& units, Model& model, const py::object& elements, const py::object& nodes,
                const py::object& boundaries, const py::object& summary)
             {
                 model.automaticUnits = units.unitsFrom(
                     {importTable(elements), importTable(nodes), importTable(boundaries), importTable(summary)});
             });
    py::class_<Model>(m, "Model")
        .def("aero_transfer", [](const Model& model) {
            py::gil_scoped_release release;
            return std::make_shared<api::AeroCoupling>(model.snapshot);
        })
        .def(
            "run",
            [](const Model& model, const std::string& name, std::optional<std::size_t> threads,
               const std::vector<std::int32_t>& subcases, std::uint64_t memoryBytes,
               const std::string& eigenSolver, const std::optional<std::string>& scratchDir, double cutoffFactor,
               std::optional<bool> cornerResults, const py::object& condensation,
               const std::vector<std::int64_t>& fullUnits, const std::vector<std::int32_t>& retainedNodes,
               std::int32_t modeCount, const std::string& memoryMode,
               const std::shared_ptr<reduction::CondensationCache>& cache, const std::string& cacheModelTag,
               const py::object& externalUnits, const py::object& envelopes, bool keepsCaseTables)
            {
                auto kind = analysis(name);
                api::AnalysisSettings settings = baseSettings(subcases, memoryBytes, threads);
                settings.condensation = condensationOf(model, condensation, fullUnits, retainedNodes, modeCount,
                                                       memoryMode, cache, cacheModelTag);
                // The corner rows of the shells whatever the requests of the model write (None: they decide).
                settings.cornerResults = cornerResults;
                settings.eigenSolver = eigenSolverOf(eigenSolver, scratchDir, cutoffFactor);
                // Statics only: zones of elements replaced by the caller's matrices, and envelopes over the load
                // cases (with or without the per-case tables of their kinds).
                settings.externalUnits = externalUnitsOf(externalUnits);
                settings.envelopes = envelopesOf(envelopes);
                settings.keepsCaseTables = keepsCaseTables;
                auto run = [&]
                {
                    py::gil_scoped_release unlock;
                    return api::runAnalysis(*model.snapshot, kind, settings);
                }();
                return results(std::move(run));
            },
            py::arg("analysis") = "statics", py::kw_only(), py::arg("threads") = py::none(),
            py::arg("subcases") = std::vector<std::int32_t>{}, py::arg("memory_bytes") = 0,
            py::arg("eigen_solver") = "lanczos", py::arg("scratch_dir") = py::none(),
            py::arg("cutoff_factor") = 0.0, py::arg("corner_results") = py::none(),
            py::arg("condensation") = py::none(), py::arg("full_units") = std::vector<std::int64_t>{},
            py::arg("retained_nodes") = std::vector<std::int32_t>{}, py::arg("mode_count") = 0,
            py::arg("memory_mode") = "speed", py::arg("cache") = std::shared_ptr<reduction::CondensationCache>{},
            py::arg("cache_model_tag") = "", py::arg("external_units") = py::none(),
            py::arg("envelopes") = py::none(), py::arg("keeps_case_tables") = true)
        .def(
            "estimate",
            [](const Model& model, const std::string& name, std::optional<std::size_t> threads,
               const std::vector<std::int32_t>& subcases, std::uint64_t memoryBytes,
               const std::string& eigenSolver, const std::optional<std::string>& scratchDir, double cutoffFactor,
               std::optional<bool> cornerResults, const py::object& condensation,
               const std::vector<std::int64_t>& fullUnits, const std::vector<std::int32_t>& retainedNodes,
               std::int32_t modeCount, const std::string& memoryMode, const py::object& envelopes,
               bool keepsCaseTables)
            {
                // Whether run() with the same arguments fits its memory, without running it (api::estimateRun).
                auto kind = analysis(name);
                api::AnalysisSettings settings = baseSettings(subcases, memoryBytes, threads);
                settings.condensation =
                    condensationOf(model, condensation, fullUnits, retainedNodes, modeCount, memoryMode, {}, "");
                settings.cornerResults = cornerResults;
                settings.eigenSolver = eigenSolverOf(eigenSolver, scratchDir, cutoffFactor);
                settings.envelopes = envelopesOf(envelopes);
                settings.keepsCaseTables = keepsCaseTables;
                const api::RunEstimate estimate = [&]
                {
                    py::gil_scoped_release unlock;
                    return api::estimateRun(*model.snapshot, kind, settings);
                }();
                return estimateDict(estimate);
            },
            py::arg("analysis") = "statics", py::kw_only(), py::arg("threads") = py::none(),
            py::arg("subcases") = std::vector<std::int32_t>{}, py::arg("memory_bytes") = 0,
            py::arg("eigen_solver") = "lanczos", py::arg("scratch_dir") = py::none(),
            py::arg("cutoff_factor") = 0.0, py::arg("corner_results") = py::none(),
            py::arg("condensation") = py::none(), py::arg("full_units") = std::vector<std::int64_t>{},
            py::arg("retained_nodes") = std::vector<std::int32_t>{}, py::arg("mode_count") = 0,
            py::arg("memory_mode") = "speed", py::arg("envelopes") = py::none(),
            py::arg("keeps_case_tables") = true)
        .def(
            "check_support",
            [](const Model& model, const std::string& name)
            {
                // What the solver refuses or ignores of the model for the analysis, without running it.
                const api::SupportCheck check = [&]
                {
                    py::gil_scoped_release unlock;
                    return name == "trim_preloaded_buckling" ? api::checkTrimPreloadedBuckling(*model.snapshot)
                                                             : api::checkSupport(*model.snapshot, analysis(name));
                }();
                return py::dict("supported"_a = check.supported, "refusals"_a = diagnosticList(check.refusals),
                                "ignored"_a = diagnosticList(check.ignored),
                                "is_complete"_a = check.refusals.empty());
            },
            py::arg("analysis") = "statics")
        .def("surface_edges",
             [](const Model& model)
             {
                 // What the formulation that reads its geometry from the mesh made of every edge of its surfaces
                 // (api::SurfaceEdgeTable); every array is empty for a model that reads none.
                 const api::SurfaceEdgeTable table = [&]
                 {
                     py::gil_scoped_release unlock;
                     return api::surfaceEdges(*model.snapshot);
                 }();
                 const auto ids = [](const std::vector<std::int32_t>& values)
                 { return py::array_t<std::int32_t>(static_cast<py::ssize_t>(values.size()), values.data()); };
                 const auto numbers = [](const std::vector<double>& values)
                 { return py::array_t<double>(static_cast<py::ssize_t>(values.size()), values.data()); };
                 return py::dict("grid1"_a = ids(table.grid1), "grid2"_a = ids(table.grid2),
                                 "surface"_a = table.surface, "state"_a = table.state, "origin"_a = table.origin,
                                 "angle"_a = numbers(table.angle), "kink"_a = numbers(table.kink),
                                 "rounding"_a = numbers(table.rounding));
             })
        .def("table_names", [](const Model& model) { return model.snapshot->tableNames(); })
        .def("condensation_unit_table",
             [](const Model& model)
             {
                 // What the units of condensation of the model are made of (api::CondensationUnitTable): its automatic
                 // units when it was read with them, else its components.
                 const api::CondensationUnitTable table =
                     api::condensationUnitTable(*model.snapshot, model.automaticUnits.get());
                 const auto units = [](const std::vector<std::int64_t>& values)
                 { return py::array_t<std::int64_t>(static_cast<py::ssize_t>(values.size()), values.data()); };
                 const auto ids = [](const std::vector<std::int32_t>& values)
                 { return py::array_t<std::int32_t>(static_cast<py::ssize_t>(values.size()), values.data()); };
                 return py::dict("unit_ids"_a = units(table.unitIds), "element_counts"_a = units(table.elementCounts),
                                 "boundary_counts"_a = units(table.boundaryCounts),
                                 "element_units"_a = units(table.elementUnits), "element_ids"_a = ids(table.elementIds),
                                 "boundary_units"_a = units(table.boundaryUnits),
                                 "boundary_node_ids"_a = ids(table.boundaryNodeIds));
             })
        .def(
            "_automatic_units",
            [](const Model& model, std::uint64_t maxUnitBytes, std::uint64_t memoryBytes,
               std::optional<std::size_t> threads)
            {
                api::AutomaticUnitSettings settings;
                settings.maxUnitBytes = maxUnitBytes;
                settings.memoryBytes = memoryBytes;
                settings.threads = threads.value_or(api::AUTOMATIC_THREADS);
                py::gil_scoped_release unlock;
                return std::make_shared<api::AutomaticUnits>(*model.snapshot, settings);
            })
        .def_property_readonly(
            "condensation_units",
            [](const Model& model) -> py::object
            {
                // The units a condensed analysis of the model condenses: "components", or what the dissection made.
                if (!model.automaticUnits)
                    return py::none();
                const api::AutomaticUnitSummary& summary = model.automaticUnits->summary();
                return py::dict("unit_count"_a = summary.unitCount, "dofs"_a = summary.dofCount,
                                "interface_dofs"_a = summary.interfaceDofs, "max_unit_bytes"_a = summary.maxUnitBytes,
                                "largest_unit_bytes"_a = summary.largestUnitBytes);
            })
        .def("_optimization",
             [](const Model& model, const py::dict& tables, const py::object& analyses,
                std::optional<std::size_t> threads, std::uint64_t memoryBytes, const py::object& condensation,
                const std::vector<std::int64_t>& fullUnits, const std::vector<std::int32_t>& retainedNodes,
                std::int32_t modeCount, const std::string& memoryMode,
                const std::shared_ptr<reduction::CondensationCache>& cache, const std::string& cacheModelTag)
             {
                 api::OptimizationSettings settings;
                 settings.threads = threads.value_or(api::AUTOMATIC_THREADS);
                 settings.memoryBytes = memoryBytes;
                 // The condensed path of the analyses of every design point (api::OptimizationSettings).
                 settings.condensation = condensationOf(model, condensation, fullUnits, retainedNodes, modeCount,
                                                        memoryMode, cache, cacheModelTag);
                 settings.analyses.statics.reset();
                 auto select = [&](const std::string& name, std::vector<std::int32_t> subcases)
                 {
                     if (name == "statics") settings.analyses.statics = std::move(subcases);
                     else if (name == "modes") settings.analyses.modes = std::move(subcases);
                     else if (name == "buckling") settings.analyses.buckling = std::move(subcases);
                     else if (name == "aeroelastic") settings.analyses.aeroelastic = std::move(subcases);
                     else throw py::value_error("Unknown design analysis: " + name);
                 };
                 if (py::isinstance<py::str>(analyses))
                     select(analyses.cast<std::string>(), {});
                 else
                 {
                     const auto selected = analyses.cast<std::map<std::string, std::vector<std::int32_t>>>();
                     if (selected.empty()) throw py::value_error("Expected at least one design analysis");
                     for (const auto& [name, cases] : selected) select(name, cases);
                 }
                 std::map<std::string, base::ImportedTable> imported;
                 for (auto item : tables)
                     imported.emplace(py::cast<std::string>(item.first),
                                      importTable(py::reinterpret_borrow<py::object>(item.second)));
                 py::gil_scoped_release unlock;
                 return std::make_shared<api::OptimizationProblem>(model.snapshot, api::OptimizationInput{}, settings,
                                                                   std::move(imported));
             });
    m.def(
        "_run_superelements",
        [](const Model& residual, const std::vector<std::tuple<std::int32_t, const Model*, py::object>>& parts,
           const std::string& name, std::optional<std::size_t> threads, const std::vector<std::int32_t>& subcases,
           std::uint64_t memoryBytes)
        {
            // The residual structure with the superelements upstream of it (api::runSuperelements): each part is its
            // ID, its model and its boundary, the pairs (point of the part, point of the residual structure).
            std::vector<api::SuperelementPartSettings> given;
            for (const auto& [id, model, boundary] : parts)
            {
                api::SuperelementPartSettings part;
                part.superelementId = id;
                part.snapshot = model->snapshot;
                for (const py::handle pair : boundary)
                {
                    const auto points = py::cast<std::vector<std::int32_t>>(pair);
                    if (points.size() != 2)
                        throw py::value_error("run_superelements: each boundary entry is (part point, residual point)");
                    part.boundary.emplace_back(points[0], points[1]);
                }
                given.push_back(std::move(part));
            }
            const auto kind = analysis(name);
            const api::AnalysisSettings settings = baseSettings(subcases, memoryBytes, threads);
            auto owner = py::cast(std::make_shared<api::SuperelementAnalysisOutput>(
                [&]
                {
                    py::gil_scoped_release unlock;
                    return api::runSuperelements(*residual.snapshot, std::move(given), kind, settings);
                }()));
            const auto& run = owner.cast<const api::SuperelementAnalysisOutput&>();
            py::list superelements;
            for (const api::SuperelementOutput& entry : run.superelements)
                superelements.append(py::dict("id"_a = entry.superelementId,
                                              "nodal_tables"_a = nodalTables(entry.tables, owner),
                                              "element_tables"_a = elementTables(entry.tables, owner),
                                              "eigenvalues"_a = eigenvalueTables(entry.eigenvalues, owner)));
            return py::dict("superelements"_a = superelements, "diagnostics"_a = diagnosticList(run.diagnostics));
        });
    py::class_<api::OptimizationProblem, std::shared_ptr<api::OptimizationProblem>>(m, "OptimizationProblem")
        .def_property_readonly(
            "capabilities",
            [](const api::OptimizationProblem& p)
            {
                const auto catalog = api::optimizationCapabilities(&p.problem().snapshot());
                py::list analyses, fields;
                for (const auto& a : catalog.analyses)
                    analyses.append(py::dict("analysis"_a = a.analysis, "solution"_a = a.solution,
                                             "sizing_first_order"_a = a.sizingFirstOrder,
                                             "shape_first_order"_a = a.shapeFirstOrder,
                                             "second_order"_a = a.secondOrder, "restrictions"_a = a.restrictions));
                for (const auto& f : catalog.fields)
                    fields.append(py::dict("target_kind"_a = f.targetKind, "target_card"_a = f.targetCard,
                                           "field"_a = f.field, "type"_a = f.type, "requires_item"_a = f.requiresItem));
                return py::dict("version"_a = catalog.version, "analyses"_a = analyses,
                                "responses"_a = catalog.responses, "fields"_a = fields);
            })
        .def_property_readonly(
            "condensation",
            [](const api::OptimizationProblem& p) -> py::object
            {
                // What the plan of the condensed path decided, with the warnings of its planning; None on the full
                // path.
                if (!p.condensation())
                    return py::none();
                py::dict summary = condensationDict(*p.condensation());
                summary["diagnostics"] = diagnosticList(p.planDiagnostics());
                return summary;
            })
        .def_property_readonly("objective_definition", [](const api::OptimizationProblem& p) {
            const auto& selected = p.problem().constraints().parts().selection;
            return py::dict("response_id"_a = selected.objective, "sense"_a = (selected.isMaximised ? "max" : "min"),
                            "subcase"_a = selected.objectiveSubcase.value_or(0));
        })
        .def_property_readonly("initial_values",
                               [](const api::OptimizationProblem& p) { return p.problem().initialValues(); })
        .def_property_readonly(
            "variables",
            [](const api::OptimizationProblem& p)
            {
                py::list variables;
                const auto& model = p.problem().model();
                for (auto index : model.independentIndices())
                {
                    const auto& v = model.variables().all().at(index);
                    variables.append(py::dict("id"_a = v.id, "label"_a = v.label, "lower"_a = v.lower,
                                              "upper"_a = v.upper, "initial_value"_a = v.initialValue,
                                              "scale"_a = api::variableReferenceScale(v)));
                }
                return variables;
            })
        .def("evaluate",
             [](api::OptimizationProblem& p, const Numbers& x)
             {
                 auto v = vectorOf(x);
                 std::vector<double> owned(v.begin(), v.end());
                 auto point = std::make_unique<Point>();
                 py::gil_scoped_release unlock;
                 point->evaluation = p.evaluate(std::move(owned));
                 return point;
             });
    py::class_<api::ConstraintJacobian, std::shared_ptr<api::ConstraintJacobian>>(m, "ConstraintJacobian")
        .def_property_readonly("row_offsets", [](py::object self)
                               { return view(self.cast<api::ConstraintJacobian&>().rowOffsets(), self); })
        .def_property_readonly("column_indices", [](py::object self)
                               { return view(self.cast<api::ConstraintJacobian&>().columnIndices(), self); })
        .def_property_readonly("columns", &api::ConstraintJacobian::variableCount)
        .def(
            "values",
            [](const api::ConstraintJacobian& layout, Point& point, const py::object& out)
            {
                auto array = productOutput(out, {static_cast<py::ssize_t>(layout.columnIndices().size())});
                auto data = std::span<double>(array.mutable_data(), layout.columnIndices().size());
                {
                    py::gil_scoped_release unlock;
                    std::lock_guard guard(point.mutex);
                    layout.values(*point.evaluation, data);
                }
                return array;
            },
            py::arg("point"), py::kw_only(), py::arg("out") = py::none())
        .def(
            "constraints",
            [](const api::ConstraintJacobian& layout, const Point& point, const py::object& out)
            {
                const auto size = layout.rowOffsets().size() - 1;
                auto array = productOutput(out, {static_cast<py::ssize_t>(size)});
                layout.constraints(*point.evaluation, {array.mutable_data(), size});
                return array;
            },
            py::arg("point"), py::kw_only(), py::arg("out") = py::none());
    py::class_<Point>(m, "DesignPoint")
        .def("optimizer_values",
             [](const Point& p)
             {
                 const auto values = p.evaluation->optimizerValues();
                 py::array_t<double> constraints(values.constraints.size());
                 std::copy(values.constraints.begin(), values.constraints.end(), constraints.mutable_data());
                 return py::dict("objective"_a = values.objective, "constraints"_a = constraints,
                                 "partial"_a = values.partial, "uncertain_mode"_a = values.uncertainMode);
             })
        .def_property_readonly("objective", [](const Point& p) { return p.evaluation->evaluation().objective; })
        .def_property_readonly("responses",
                               [](py::object self)
                               {
                                   py::dict out;
                                   for (const auto& r : self.cast<Point&>().evaluation->evaluation().responses)
                                       out[py::int_(r.id)] = view(r.values, self);
                                   return out;
                               })
        .def_property_readonly(
            "constraints",
            [](const Point& p)
            {
                py::list out;
                for (const auto& c : p.evaluation->evaluation().constraints)
                    out.append(py::dict("set_id"_a = c.setId, "response_id"_a = c.responseId, "item"_a = c.item,
                                        "side"_a = c.side == design::BoundSide::Lower ? "lower" : "upper",
                                        "bound"_a = c.bound, "value"_a = c.value, "normalised"_a = c.normalised,
                                        "derivative_scale"_a = api::constraintDerivativeScale(c),
                                        "subcase"_a = c.label.subcase, "entity"_a = c.label.entity,
                                        "component"_a = c.label.component, "layer"_a = c.label.layer, "mode"_a = c.label.mode));
                return out;
            })
        .def(
            "constraint_jacobian",
            [](const Point& point, const std::optional<std::vector<std::vector<std::size_t>>>& rowColumns)
            { return std::make_shared<api::ConstraintJacobian>(*point.evaluation, rowColumns); },
            py::arg("row_columns") = py::none())
        .def("jvp", &jvp, py::arg("direction"), py::kw_only(), py::arg("out") = py::none())
        .def("hessian_vector", &hessianVector, py::arg("weights"), py::arg("direction"))
        .def("vjp", &vjp, py::arg("weights"), py::kw_only(), py::arg("out") = py::none())
        .def(
            "nodal_coordinate_gradient",
            [](Point& point, std::int32_t response, const std::vector<std::int32_t>& nodes, std::size_t item)
            {
                const auto result = [&]
                {
                    py::gil_scoped_release unlock;
                    std::lock_guard guard(point.mutex);
                    return point.evaluation->nodalCoordinateGradient(response, nodes, item);
                }();
                const auto n = static_cast<py::ssize_t>(result.nodeIds.size());
                return py::dict("node_ids"_a = py::array_t<std::int32_t>(n, result.nodeIds.data()),
                                "values"_a = py::array_t<double>(std::vector<py::ssize_t>{n, 3}, result.values.data()),
                                "report"_a = py::dict("analysis_perturbations"_a = result.report.analysisPerturbations,
                                                      "shape_perturbations"_a = result.report.shapePerturbations,
                                                      "factorisations"_a = result.report.factorisations,
                                                      "solves"_a = result.report.solves));
            },
            py::arg("response_id"), py::arg("node_ids") = std::vector<std::int32_t>{}, py::arg("item") = 0)
        .def("gradients",
             [](Point& p)
             {
                 auto storage = [&]
                 {
                     py::gil_scoped_release unlock;
                     std::lock_guard guard(p.mutex);
                     return std::make_shared<design::DesignGradients>(p.evaluation->gradients());
                 }();
                 auto owner = py::cast(storage);
                 py::dict responses;
                 for (const auto& g : storage->responses)
                     responses[py::int_(g.id)] =
                         view(g.values, owner, {py::ssize_t(g.itemCount), py::ssize_t(storage->variableCount)});
                 py::list constraints;
                 for (const auto& row : storage->constraints)
                     constraints.append(view(row, owner));
                 py::dict out("responses"_a = responses, "constraints"_a = constraints);
                 out["report"] =
                     py::dict("factorisations"_a = storage->report.factorisations, "solves"_a = storage->report.solves,
                              "analysis_perturbations"_a = storage->report.analysisPerturbations,
                              "field_perturbations"_a = storage->report.fieldPerturbations,
                              "shape_perturbations"_a = storage->report.shapePerturbations);
                 out["objective"] = storage->objective ? py::object(view(*storage->objective, owner)) : py::none();
                 return out;
             });
}
