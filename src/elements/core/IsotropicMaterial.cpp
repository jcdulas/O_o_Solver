#include "oos/elements/core/IsotropicMaterial.hpp"

#include "oos/base/errors/ContractError.hpp"
#include "oos/base/errors/ErrorMessage.hpp"

#include <cmath>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace oos::elements
{

namespace
{

// The materialsTable columns of IsotropicMaterial, in the order of IsotropicMaterialColumns::constants.
constexpr std::array<const char*, 9> CONSTANT_COLUMNS{
    "e", "g", "density", "st", "sc", "ss", "nu", "a", "referenceTemperature"};

// The node table rows of the grid points an element takes its temperature from: those of its list (nodesRows), or the
// two ends of a card that names them one by one (a bar, a beam, a weld), or the one point of a weld without ends.
// Throws ContractError for a card of another form: its materials would be evaluated at no temperature.
std::vector<std::int32_t> gridRowsOf(const ElementBatchView& view, std::int64_t row)
{
    const base::ContractReader& columns = view.columns();
    if (columns.hasColumn("nodesRows"))
    {
        const std::span<const std::int32_t> listed = view.batch().nodeRows()[row];
        return {listed.begin(), listed.end()};
    }
    std::vector<std::int32_t> rows; // at most 2
    for (const char* name : {"nodeA", "nodeB", "spotNode"})
    {
        if (rows.size() == 2 || !columns.hasColumn(name) || !columns.validity(name).isValid(row))
            continue;
        const std::int32_t id =
            columns.values<std::int32_t>(name, base::NullPolicy::Allow)[static_cast<std::size_t>(row)];
        if (const std::optional<std::int32_t> found = view.index().points().findGrid(id))
            rows.push_back(*found);
    }
    if (rows.empty())
        throw base::ContractError(base::concatenate({view.card(), " ", std::to_string(view.elementId(row)),
                                                     ": no grid point to take the temperature of its material from"}));
    return rows;
}

// What keeps the constants from being a stiffness (MaterialUse::Stiffness), or nothing.
std::optional<std::string> stiffnessProblem(const IsotropicMaterial& material, std::int32_t matId)
{
    const double young = material.youngModulus;
    const double shear = material.shearModulus;
    const double poisson = material.poissonRatio;
    const bool isPositive = young >= 0.0 && shear >= 0.0 && (young > 0.0 || shear > 0.0);
    if (isPositive && poisson > -1.0 && std::isfinite(young) && std::isfinite(shear) && std::isfinite(poisson))
        return std::nullopt;
    return base::concatenate({"expected the constants of a stiffness on IsoMat ", std::to_string(matId),
                              " (youngsModulus and shearModulus not negative, one of them at least positive, "
                              "poissonRatio above -1), found youngsModulus ",
                              base::formatReal(young), ", shearModulus ", base::formatReal(shear), " and poissonRatio ",
                              base::formatReal(poisson),
                              " (a constant left blank is the one the two others give); correct the material"});
}

} // namespace

IsotropicMaterialColumns::IsotropicMaterialColumns(const ElementBatchView& view)
{
    if (!view.snapshot().hasTable(input::TableRole::Materials))
        return;
    const input::MaterialTable& materials = view.snapshot().materials();
    types = materials.types();
    for (std::size_t k = 0; k < CONSTANT_COLUMNS.size(); ++k)
    {
        constants[k] = materials.reader().values<double>(CONSTANT_COLUMNS[k], base::NullPolicy::Allow);
        isGiven[k] = materials.reader().validity(CONSTANT_COLUMNS[k]);
    }
}

Resolution<IsotropicMaterial> resolveIsotropicMaterial(const ElementBatchView& view,
                                                       const IsotropicMaterialColumns& columns, std::int64_t row,
                                                       std::int32_t matId, const char* matIdField, MaterialUse use)
{
    using Result = Resolution<IsotropicMaterial>;
    const std::optional<std::int32_t> materialRow = view.index().findMaterialRow(matId);
    if (!materialRow)
        return Result::failure(elementProblem(
            view, row, problem_code::MISSING_MATERIAL, matIdField,
            base::concatenate({"expected the ID of a material card, found ", std::to_string(matId),
                               ", which the model does not define; define the IsoMat or correct the property"})));
    const std::string_view type = columns.types[*materialRow];
    if (type != "IsoMat")
        return Result::failure(
            elementProblem(view, row, problem_code::UNSUPPORTED_MATERIAL, matIdField,
                           base::concatenate({"expected a IsoMat for material ", std::to_string(matId), ", found a ",
                                              type, "; ", view.card(), " takes an isotropic material"})));
    // A null constant is a blank field that the IsoMat rules leave blank: it counts as 0 (see the struct comment).
    input::IsotropicConstants values{};
    for (std::size_t k = 0; k < values.size(); ++k)
        values[k] = columns.isGiven[k].isValid(*materialRow)
                        ? columns.constants[k][static_cast<std::size_t>(*materialRow)]
                        : 0.0;
    // A material that depends on the temperature, at that of the element.
    if (const input::MaterialTemperatureField* field = view.snapshot().materialTemperatureField().get())
        field->evaluate(matId, field->temperatureOf(view.elementId(row), gridRowsOf(view, row)), values);
    const IsotropicMaterial material{values[0], values[1], values[2], values[3], values[4],
                                     values[5], values[6], values[7], values[8]};
    if (use == MaterialUse::Stiffness)
        if (std::optional<std::string> problem = stiffnessProblem(material, matId))
            return Result::failure(
                elementProblem(view, row, problem_code::INVALID_FIELD, matIdField, std::move(*problem)));
    return Result::success(material);
}

} // namespace oos::elements
