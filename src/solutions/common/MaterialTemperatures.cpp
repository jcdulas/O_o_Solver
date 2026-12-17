#include "oos/solutions/common/MaterialTemperatures.hpp"

#include "oos/assembly/loads/TemperatureField.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/math/TableInterpolation.hpp"
#include "oos/input/snapshot/ColumnOverlay.hpp"
#include "oos/input/tables/PointIndex.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace oos::solutions
{

namespace
{

constexpr const char* CODE = "material-temperature";
constexpr const char* SUBCASE_CARD = "SubcaseStart";

// One constant of an IsoMat a temperature card may name a table for: the column of the table ID on the
// IsoMatTemperature card, the column of the constant on the IsoMat card and in the materials table.
struct ConstantColumns
{
    const char* tableId;
    const char* card;
    const char* summary;
};

constexpr std::size_t YOUNG = 0;
constexpr std::size_t SHEAR = 1;
constexpr std::size_t POISSON = 2;
constexpr std::size_t EXPANSION = 4;
constexpr std::array<ConstantColumns, 9> CONSTANTS = {{
    {"youngsModulusTableId", "youngsModulus", "e"},
    {"shearModulusTableId", "shearModulus", "g"},
    {"poissonRatioTableId", "poissonRatio", "nu"},
    {"densityTableId", "density", "density"},
    {"thermalExpansionTableId", "thermalExpansion", "a"},
    {"structuralDampingTableId", "structuralDamping", "structuralDamping"},
    {"tensionAllowableTableId", "tensionAllowable", "st"},
    {"compressionAllowableTableId", "compressionAllowable", "sc"},
    {"shearAllowableTableId", "shearAllowable", "ss"},
}};
using Constants = std::array<double, CONSTANTS.size()>;

// The IsoMat card says which of E, G and ν its card left blank (sourceBlankFields): one bit each. A material with one
// of them blank derives it from the two others.
constexpr std::uint8_t YOUNG_BLANK = 1;
constexpr std::uint8_t SHEAR_BLANK = 2;
constexpr std::uint8_t POISSON_BLANK = 4;

// The axes of a TableMaterial: linear, or logarithmic (TableAxis of O_o_Model).
constexpr std::uint8_t LOG_AXIS = 1;

// Two temperatures closer than this, relative to the larger, are one temperature.
constexpr double SAME_TEMPERATURE = 1e-12;

constexpr std::array<const char*, 2> AXIS_COLUMNS = {"xAxisKind", "yAxisKind"};

base::Diagnostic problemOf(const char* card, std::int32_t id, std::string field, std::string message)
{
    base::Diagnostic diagnostic;
    diagnostic.severity = base::Severity::Error;
    diagnostic.code = CODE;
    diagnostic.card = card;
    diagnostic.id = id;
    diagnostic.field = std::move(field);
    diagnostic.message = std::move(message);
    return diagnostic;
}

// The table of a card type and the row of an ID in it, when the model has one.
struct TableRow
{
    const input::CardTable* table = nullptr;
    std::int64_t row = -1;
    std::size_t form = 0; // 1 to 4: the TableMaterial of the row
};

TableRow findMaterialTable(const input::ModelSnapshot& snapshot, std::int32_t tableId)
{
    for (std::size_t form = 0; form < MATERIAL_TABLE_CARDS.size(); ++form)
    {
        const input::CardTable* table = snapshot.findMaterialCardTable(MATERIAL_TABLE_CARDS[form]);
        if (table == nullptr)
            continue;
        const std::span<const std::int32_t> ids = table->ids();
        const auto found = std::find(ids.begin(), ids.end(), tableId);
        if (found != ids.end())
            return {table, found - ids.begin(), form + 1};
    }
    return {};
}

} // namespace

std::optional<double> materialTableValue(const input::ModelSnapshot& snapshot, std::int32_t tableId, double temperature,
                                         double cardValue, std::string& problem)
{
    const TableRow found = findMaterialTable(snapshot, tableId);
    if (found.table == nullptr)
    {
        problem =
            base::concatenate({"the model has no TableMaterial, TableMaterialShifted, TableMaterialScaled or "
                               "TableMaterialPolynomial of ID ",
                               std::to_string(tableId)});
        return std::nullopt;
    }
    const base::ContractReader& reader = found.table->reader();
    const auto row = static_cast<std::size_t>(found.row);
    if (found.form == 4)
    {
        const double shift = reader.values<double>("abscissaShift", base::NullPolicy::Allow)[row];
        const double scale = reader.values<double>("abscissaScale", base::NullPolicy::Allow)[row];
        const double lowest = reader.values<double>("abscissaMinimum", base::NullPolicy::Allow)[row];
        const double highest = reader.values<double>("abscissaMaximum", base::NullPolicy::Allow)[row];
        if (scale == 0.0)
        {
            problem = "the scale of the TableMaterialPolynomial is zero";
            return std::nullopt;
        }
        const double x =
            (std::clamp(temperature, std::min(lowest, highest), std::max(lowest, highest)) - shift) / scale;
        const std::span<const double> coefficients = reader.lists<double>("coefficients")[found.row];
        double sum = 0.0;
        double power = 1.0;
        for (const double coefficient : coefficients)
        {
            sum += coefficient * power;
            power *= x;
        }
        return cardValue * sum;
    }
    double x = temperature;
    bool logX = false;
    bool logY = false;
    if (found.form == 1)
    {
        logX = reader.values<std::uint8_t>(AXIS_COLUMNS[0], base::NullPolicy::Allow)[row] == LOG_AXIS;
        logY = reader.values<std::uint8_t>(AXIS_COLUMNS[1], base::NullPolicy::Allow)[row] == LOG_AXIS;
    }
    else
    {
        x -= reader.values<double>("abscissaShift", base::NullPolicy::Allow)[row];
        if (found.form == 3)
        {
            const double scale = reader.values<double>("abscissaScale", base::NullPolicy::Allow)[row];
            if (scale == 0.0)
            {
                problem = "the scale of the TableMaterialScaled is zero";
                return std::nullopt;
            }
            x /= scale;
        }
    }
    const std::optional<double> y = base::interpolatedTable(
        reader.lists<double>("x")[found.row], reader.lists<double>("y")[found.row], x, logX, logY, problem);
    if (!y)
        return std::nullopt;
    // TableMaterial gives the constant itself; the others a factor of the constant of the card
    return found.form == 1 ? *y : cardValue * *y;
}

namespace
{

// The subcases the analysis computes: those of the Case Control, or its global section when it has none.
std::vector<std::int64_t> computedRows(const input::SubcaseTable& subcases)
{
    std::vector<std::int64_t> rows;
    std::int64_t globalRow = -1;
    const base::DictionaryView kinds = subcases.kinds();
    for (std::int64_t row = 0; row < subcases.rowCount(); ++row)
    {
        if (kinds[row] == "subcase")
            rows.push_back(row);
        else if (kinds[row] == "global")
            globalRow = row;
    }
    if (rows.empty() && globalRow >= 0)
        rows.push_back(globalRow);
    return rows;
}

// The temperature set of the materials of a subcase.
std::optional<std::int32_t> materialSetOf(const input::SubcaseTable& subcases, std::int64_t row, AnalysisKind analysis)
{
    if (const std::optional<std::int32_t> set = subcases.selectedSetAtRow(row, "temperatureMaterial"))
        return set;
    if (analysis == AnalysisKind::Statics)
        return subcases.selectedSetAtRow(row, "temperatureLoad");
    return std::nullopt;
}

std::string setText(const std::optional<std::int32_t>& set)
{
    return set ? "set " + std::to_string(*set) : std::string("none");
}

// True when some row of temperatureTable gives a temperature of the set.
bool isSetDefined(const input::ModelSnapshot& snapshot, std::int32_t set)
{
    if (!snapshot.hasTable(input::TableRole::Temperatures))
        return false;
    const std::span<const std::int32_t> ids = snapshot.loads().temperatures().values<std::int32_t>("setId");
    return std::find(ids.begin(), ids.end(), set) != ids.end();
}

// The temperatures of a set: at each grid point, and of the elements that have their own.
struct SetTemperatures
{
    std::vector<double> atGrid;              // per row of the node table
    std::vector<OwnTemperature> ofElements;  // by element ID, sorted
    std::optional<std::int32_t> gridWithout; // a grid point without a temperature, if any
    double lowest = 0.0;
    double highest = 0.0;

    [[nodiscard]] bool isUniform() const
    {
        return ofElements.empty() &&
               highest - lowest <= SAME_TEMPERATURE * std::max(std::abs(lowest), std::abs(highest));
    }
};

SetTemperatures temperaturesOf(const input::ModelSnapshot& snapshot, std::int32_t set, base::MemoryBudget& budget,
                               base::DiagnosticSink& sink)
{
    const input::PointIndex points(snapshot.nodes(), budget);
    const assembly::TemperatureField field(snapshot, points, set, std::nullopt, budget, sink);
    const elements::TemperatureSet& temperatures = field.temperatures().load;
    SetTemperatures result;
    result.atGrid.assign(static_cast<std::size_t>(snapshot.nodes().rowCount()),
                         std::numeric_limits<double>::quiet_NaN());
    std::copy(temperatures.atGrid.begin(), temperatures.atGrid.end(), result.atGrid.begin());
    double lowest = std::numeric_limits<double>::infinity();
    double highest = -lowest;
    const auto take = [&](double value)
    {
        lowest = std::min(lowest, value);
        highest = std::max(highest, value);
    };
    const std::span<const std::int32_t> ids = snapshot.nodes().ids();
    for (std::size_t row = 0; row < result.atGrid.size(); ++row)
    {
        if (std::isfinite(result.atGrid[row]))
            take(result.atGrid[row]);
        else if (!result.gridWithout)
            result.gridWithout = ids[row];
    }
    for (const elements::ElementTemperature& element : temperatures.ofElements)
    {
        result.ofElements.push_back({element.elementId, element.mean, element.gradient});
        take(element.mean);
    }
    result.lowest = lowest;
    result.highest = highest;
    return result;
}

// The constants of an IsoMat: those of the materials table (the derived one included), else those of its card.
Constants constantsOf(const input::ModelSnapshot& snapshot, std::int32_t materialId, std::int64_t cardRow)
{
    Constants values{};
    std::int64_t summaryRow = -1;
    if (snapshot.hasTable(input::TableRole::Materials))
    {
        const input::MaterialTable& materials = snapshot.materials();
        const std::span<const std::int32_t> ids = materials.ids();
        for (std::size_t row = 0; row < ids.size() && summaryRow < 0; ++row)
        {
            if (ids[row] == materialId && materials.types()[static_cast<std::int64_t>(row)] == "IsoMat")
                summaryRow = static_cast<std::int64_t>(row);
        }
    }
    const input::CardTable* card = snapshot.findMaterialCardTable("IsoMat");
    for (std::size_t k = 0; k < CONSTANTS.size(); ++k)
    {
        const auto valueIn = [](const base::ContractReader& reader, const char* column,
                                std::int64_t row) -> std::optional<double>
        {
            if (row < 0 || !reader.hasColumn(column) || !reader.validity(column).isValid(row))
                return std::nullopt;
            return reader.values<double>(column, base::NullPolicy::Allow)[static_cast<std::size_t>(row)];
        };
        std::optional<double> value;
        if (summaryRow >= 0)
            value = valueIn(snapshot.materials().reader(), CONSTANTS[k].summary, summaryRow);
        if (!value && card != nullptr)
            value = valueIn(card->reader(), CONSTANTS[k].card, cardRow);
        values[k] = value.value_or(0.0);
    }
    return values;
}

// The row of the IsoMat card of a material, -1 when the model has none.
std::int64_t isoMatRowOf(const input::ModelSnapshot& snapshot, std::int32_t materialId)
{
    const input::CardTable* card = snapshot.findMaterialCardTable("IsoMat");
    if (card == nullptr)
        return -1;
    const std::span<const std::int32_t> ids = card->ids();
    const auto found = std::find(ids.begin(), ids.end(), materialId);
    return found == ids.end() ? -1 : found - ids.begin();
}

// The table IDs of the constants of the IsoMatTemperature card of row `row` (0: no table).
std::array<std::int32_t, CONSTANTS.size()> tableIdsOf(const input::CardTable& cards, std::int64_t row)
{
    std::array<std::int32_t, CONSTANTS.size()> ids{};
    const base::ContractReader& reader = cards.reader();
    for (std::size_t k = 0; k < CONSTANTS.size(); ++k)
    {
        if (reader.hasColumn(CONSTANTS[k].tableId) && reader.validity(CONSTANTS[k].tableId).isValid(row))
            ids[k] = reader.values<std::int32_t>(CONSTANTS[k].tableId,
                                                 base::NullPolicy::Allow)[static_cast<std::size_t>(row)];
    }
    return ids;
}

// The constants of a material at a temperature: each with a table evaluated, the one its card left blank derived
// again. Problems in `sink`.
Constants constantsAt(const input::ModelSnapshot& snapshot, std::int32_t materialId,
                      const std::array<std::int32_t, CONSTANTS.size()>& tableIds, double temperature,
                      base::DiagnosticSink& sink)
{
    const std::int64_t cardRow = isoMatRowOf(snapshot, materialId);
    const Constants atCard = constantsOf(snapshot, materialId, cardRow);
    Constants values = atCard;
    for (std::size_t k = 0; k < CONSTANTS.size(); ++k)
    {
        if (tableIds[k] == 0)
            continue;
        if (tableIds[k] < 0)
        {
            sink.report(problemOf(
                MATERIAL_TEMPERATURE_CARD.data(), materialId, CONSTANTS[k].tableId,
                k == EXPANSION
                    ? base::concatenate({"the table ", std::to_string(-tableIds[k]),
                                         " of the expansion coefficient has a negative ID: a table of thermal strains, "
                                         "which this version does not take; give a table of the coefficient"})
                    : base::concatenate({"expected the ID of a TableMaterial, TableMaterialShifted, "
                                         "TableMaterialScaled or TableMaterialPolynomial, found ",
                                         std::to_string(tableIds[k])})));
            continue;
        }
        std::string problem;
        const std::optional<double> value = materialTableValue(snapshot, tableIds[k], temperature, atCard[k], problem);
        if (!value || !std::isfinite(*value))
        {
            sink.report(
                problemOf(MATERIAL_TEMPERATURE_CARD.data(), materialId, CONSTANTS[k].tableId,
                          base::concatenate({"the table ", std::to_string(tableIds[k]),
                                             " cannot be evaluated at the temperature ", std::to_string(temperature),
                                             ": ", value ? std::string("its value is not finite") : problem})));
            continue;
        }
        values[k] = *value;
    }
    // the constant the card left blank, from the two others at the temperature
    const input::CardTable* card = snapshot.findMaterialCardTable("IsoMat");
    std::uint8_t blanks = 0;
    if (card != nullptr && cardRow >= 0 && card->reader().hasColumn("sourceBlankFields"))
        blanks = card->reader().values<std::uint8_t>("sourceBlankFields")[static_cast<std::size_t>(cardRow)];
    if (blanks == SHEAR_BLANK && tableIds[SHEAR] == 0 && values[POISSON] != -1.0)
        values[SHEAR] = values[YOUNG] / (2.0 * (1.0 + values[POISSON]));
    else if (blanks == YOUNG_BLANK && tableIds[YOUNG] == 0)
        values[YOUNG] = 2.0 * values[SHEAR] * (1.0 + values[POISSON]);
    else if (blanks == POISSON_BLANK && tableIds[POISSON] == 0 && values[SHEAR] != 0.0)
        values[POISSON] = values[YOUNG] / (2.0 * values[SHEAR]) - 1.0;
    return values;
}

} // namespace

bool hasMaterialTemperatures(const input::ModelSnapshot& snapshot)
{
    if (const input::CardTable* cards = snapshot.findMaterialCardTable(MATERIAL_TEMPERATURE_CARD))
    {
        if (cards->rowCount() > 0)
            return true;
    }
    const std::vector<input::SourceCard>& sources = snapshot.sourceCards();
    if (std::any_of(sources.begin(), sources.end(), [](const input::SourceCard& source)
                    { return source.card == MATERIAL_TEMPERATURE_CARD && source.count > 0; }))
        return true;
    if (!snapshot.hasTable(input::TableRole::Subcases))
        return false;
    const base::ContractReader& subcases = snapshot.subcases().reader();
    return subcases.hasColumn("temperatureMaterial") &&
           subcases.validity("temperatureMaterial").nullCount() < subcases.rowCount();
}

std::optional<input::ModelSnapshot> withMaterialsOfCards(const input::ModelSnapshot& snapshot)
{
    if (!hasMaterialTemperatures(snapshot) || snapshot.hasMaterialsAtTemperature())
        return std::nullopt;
    return materialsAtTemperature(snapshot, MaterialTemperaturePlan{}, {});
}

MaterialTemperaturePlan planMaterialTemperatures(const input::ModelSnapshot& snapshot, AnalysisKind analysis,
                                                 base::MemoryBudget& budget, base::DiagnosticSink& sink)
{
    MaterialTemperaturePlan plan;
    const input::CardTable* cards = snapshot.findMaterialCardTable(MATERIAL_TEMPERATURE_CARD);
    plan.hasTemperatureMaterials = cards != nullptr && cards->rowCount() > 0;
    // Cards the model has and the snapshot was taken without: the run would keep the constants of the IsoMat cards.
    if (!plan.hasTemperatureMaterials)
        for (const input::SourceCard& source : snapshot.sourceCards())
            if (source.card == MATERIAL_TEMPERATURE_CARD && source.count > 0)
                sink.report(problemOf(
                    MATERIAL_TEMPERATURE_CARD.data(), 0, "",
                    "the model has IsoMatTemperature cards and the snapshot was taken without their "
                    "table (\"materials/IsoMatTemperature\"); take it with that table and those of "
                    "its TableMaterial, TableMaterialShifted, TableMaterialScaled or TableMaterialPolynomial"));
    if (!snapshot.hasTable(input::TableRole::Subcases))
        return plan;

    // A material temperature set no card defines: a mistyped set, which would give no temperature without a word.
    const input::SubcaseTable& subcases = snapshot.subcases();
    const std::vector<std::int64_t> rows = computedRows(subcases);
    bool isEverySetDefined = true;
    for (const std::int64_t row : rows)
    {
        const std::optional<std::int32_t> set = subcases.selectedSetAtRow(row, "temperatureMaterial");
        if (!set || isSetDefined(snapshot, *set))
            continue;
        isEverySetDefined = false;
        sink.report(problemOf(SUBCASE_CARD, subcases.ids()[static_cast<std::size_t>(row)], "temperatureMaterial",
                              base::concatenate({"expected the temperature cards of set ", std::to_string(*set),
                                                 ", which TEMPERATURE(MATERIAL) selects for the materials, found "
                                                 "none; correct the set or add its DefaultTemperatureLoad"})));
    }
    if (!plan.hasTemperatureMaterials || !isEverySetDefined)
        return plan;

    // The set of each subcase: one for the whole run.
    std::map<std::optional<std::int32_t>, std::vector<std::int32_t>> subcasesOfSet;
    for (const std::int64_t row : rows)
        subcasesOfSet[materialSetOf(subcases, row, analysis)].push_back(subcases.ids()[static_cast<std::size_t>(row)]);
    if (subcasesOfSet.size() > 1)
    {
        std::string sets;
        for (const auto& [set, ids] : subcasesOfSet)
            sets += (sets.empty() ? "" : "; ") + setText(set) + " for subcase " + std::to_string(ids.front()) +
                    (ids.size() > 1 ? " and " + std::to_string(ids.size() - 1) + " more" : "");
        sink.report(problemOf(SUBCASE_CARD, subcasesOfSet.begin()->second.front(), "temperatureMaterial",
                              base::concatenate({"the subcases evaluate the temperature-dependent materials "
                                                 "(IsoMatTemperature) at different temperature sets (",
                                                 sets,
                                                 "; TEMPERATURE(MATERIAL), else TEMPERATURE(LOAD) in a static "
                                                 "analysis): this version evaluates them at one set for the whole "
                                                 "run; give every subcase the same TEMPERATURE(MATERIAL)"})));
        return plan;
    }
    if (subcasesOfSet.empty() || !subcasesOfSet.begin()->first)
        return plan; // the constants of the cards
    const std::int32_t set = *subcasesOfSet.begin()->first;
    const std::int32_t firstSubcase = subcasesOfSet.begin()->second.front();
    if (!isSetDefined(snapshot, set))
        return plan; // a set of TEMPERATURE(LOAD): the thermal load says it has no card (TemperatureField)
    SetTemperatures temperatures = temperaturesOf(snapshot, set, budget, sink);
    if (temperatures.gridWithout)
    {
        sink.report(problemOf(SUBCASE_CARD, firstSubcase, "temperatureMaterial",
                              base::concatenate({"the temperature set ", std::to_string(set),
                                                 " of the materials gives no temperature to grid point ",
                                                 std::to_string(*temperatures.gridWithout),
                                                 ", and the temperature-dependent materials (IsoMatTemperature) are "
                                                 "evaluated at the temperature of each element; add a "
                                                 "DefaultTemperatureLoad to the set"})));
        return plan;
    }
    plan.set = set;
    plan.temperature = temperatures.lowest;
    plan.highestTemperature = temperatures.highest;
    plan.isUniform = temperatures.isUniform();
    // every table the cards name, evaluated at the ends of the temperatures to say what cannot be
    for (std::int64_t row = 0; row < cards->rowCount(); ++row)
        for (const double temperature : {plan.temperature, plan.highestTemperature})
        {
            static_cast<void>(constantsAt(snapshot, cards->ids()[static_cast<std::size_t>(row)],
                                          tableIdsOf(*cards, row), temperature, sink));
            if (plan.isUniform)
                break;
        }
    if (!plan.isUniform)
    {
        plan.atGrid = std::move(temperatures.atGrid);
        plan.ofElements = std::move(temperatures.ofElements);
    }
    return plan;
}

namespace
{

// The constants of CONSTANTS in the order of input::IsotropicConstants (structural damping is no constant of it).
constexpr std::size_t NOT_READ = static_cast<std::size_t>(-1);
constexpr std::array<std::size_t, CONSTANTS.size()> PLACES{0, 1, 6, 2, 7, NOT_READ, 3, 4, 5};

// The materials of a snapshot at the temperature of each element (input::MaterialTemperatureField). Ownership: borrows
// the tables of the snapshot it was made from, which the overlaid snapshot keeps alive as its own.
class EvaluatedMaterials final : public input::MaterialTemperatureField
{
public:
    EvaluatedMaterials(const input::ModelSnapshot& snapshot, const MaterialTemperaturePlan& plan)
        : m_snapshot(&snapshot), m_atGrid(plan.atGrid), m_ofElements(plan.ofElements)
    {
        const input::CardTable& cards = *snapshot.findMaterialCardTable(MATERIAL_TEMPERATURE_CARD);
        for (std::int64_t row = 0; row < cards.rowCount(); ++row)
            m_tableIds.emplace(cards.ids()[static_cast<std::size_t>(row)], tableIdsOf(cards, row));
    }

    [[nodiscard]] double temperatureOf(std::int32_t elementId, std::span<const std::int32_t> gridRows) const override
    {
        const auto own =
            std::lower_bound(m_ofElements.begin(), m_ofElements.end(), elementId,
                             [](const OwnTemperature& entry, std::int32_t id) { return entry.elementId < id; });
        // The second value of a line element is the change of its temperature along it; that of a shell is a gradient
        // through its thickness, of zero mean.
        if (own != m_ofElements.end() && own->elementId == elementId)
            return own->mean + (gridRows.size() == 2 ? 0.5 * own->gradient : 0.0);
        double sum = 0.0;
        std::size_t count = 0;
        for (const std::int32_t row : gridRows)
            if (row >= 0 && static_cast<std::size_t>(row) < m_atGrid.size())
            {
                sum += m_atGrid[static_cast<std::size_t>(row)];
                ++count;
            }
        return count > 0 ? sum / static_cast<double>(count) : 0.0;
    }

    void evaluate(std::int32_t materialId, double temperature, input::IsotropicConstants& constants) const override
    {
        const auto tables = m_tableIds.find(materialId);
        if (tables == m_tableIds.end())
            return;
        base::DiagnosticSink ignored; // the plan said every problem
        const Constants values = constantsAt(*m_snapshot, materialId, tables->second, temperature, ignored);
        for (std::size_t k = 0; k < PLACES.size(); ++k)
            if (PLACES[k] != NOT_READ)
                constants[PLACES[k]] = values[k];
    }

private:
    const input::ModelSnapshot* m_snapshot;
    std::vector<double> m_atGrid;
    std::vector<OwnTemperature> m_ofElements; // by element ID, sorted
    std::map<std::int32_t, std::array<std::int32_t, CONSTANTS.size()>> m_tableIds;
};

} // namespace

input::ModelSnapshot materialsAtTemperature(const input::ModelSnapshot& snapshot, const MaterialTemperaturePlan& plan,
                                            const std::shared_ptr<const void>& keepAlive)
{
    input::ColumnOverlay overlay;
    overlay.markMaterialsAtTemperature();
    const input::CardTable* cards = snapshot.findMaterialCardTable(MATERIAL_TEMPERATURE_CARD);
    if (plan.set && cards != nullptr && !plan.isUniform)
        overlay.setMaterialTemperatureField(std::make_shared<const EvaluatedMaterials>(snapshot, plan));
    else if (plan.set && cards != nullptr)
    {
        base::DiagnosticSink ignored; // the plan said every problem
        const input::CardTable* isoMat = snapshot.findMaterialCardTable("IsoMat");
        for (std::int64_t row = 0; row < cards->rowCount(); ++row)
        {
            const std::int32_t materialId = cards->ids()[static_cast<std::size_t>(row)];
            const std::int64_t cardRow = isoMatRowOf(snapshot, materialId);
            const Constants before = constantsOf(snapshot, materialId, cardRow);
            const Constants after =
                constantsAt(snapshot, materialId, tableIdsOf(*cards, row), plan.temperature, ignored);
            std::int64_t summaryRow = -1;
            if (snapshot.hasTable(input::TableRole::Materials))
            {
                const std::span<const std::int32_t> ids = snapshot.materials().ids();
                for (std::size_t m = 0; m < ids.size() && summaryRow < 0; ++m)
                {
                    if (ids[m] == materialId && snapshot.materials().types()[static_cast<std::int64_t>(m)] == "IsoMat")
                        summaryRow = static_cast<std::int64_t>(m);
                }
            }
            for (std::size_t k = 0; k < CONSTANTS.size(); ++k)
            {
                if (after[k] == before[k])
                    continue;
                if (summaryRow >= 0 && snapshot.materials().reader().hasColumn(CONSTANTS[k].summary))
                    overlay.setValue(std::string(input::tableName(input::TableRole::Materials)), CONSTANTS[k].summary,
                                     {summaryRow, input::CellValue::SCALAR_ITEM, after[k]});
                if (isoMat != nullptr && cardRow >= 0 && isoMat->reader().hasColumn(CONSTANTS[k].card))
                    overlay.setValue("materials/IsoMat", CONSTANTS[k].card,
                                     {cardRow, input::CellValue::SCALAR_ITEM, after[k]});
            }
        }
    }
    return overlay.applyTo(snapshot, keepAlive);
}

} // namespace oos::solutions
