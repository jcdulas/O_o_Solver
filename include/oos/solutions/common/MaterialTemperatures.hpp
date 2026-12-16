#pragma once

#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"
#include "oos/solutions/common/RunCatalog.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace oos::solutions
{

// The temperature-dependent isotropic materials. An IsoMatTemperature card names, for constants of the IsoMat of its
// ID (its Young's and shear moduli, its Poisson's ratio, its density, its expansion coefficient, its structural
// damping and its three stress limits), a material table of the temperature. The value of a constant at the
// temperature T, with Z the constant of the IsoMat and x = T:
//
//   TableMaterial1  y(x): the table gives the constant itself, interpolated linearly between its points (on the
//                   logarithm of x, or of y, for an axis the table says is logarithmic) and extrapolated linearly from
//                   its two first or two last points
//   TableMaterial2  Z · y(x − X1), X1 the shift of the table
//   TableMaterial3  Z · y((x − X1) / X2), X2 its scale
//   TableMaterial4  Z · Σ Ai · ((x − X1) / X2)^i, x held within [X3, X4]
//
// A constant the IsoMat derives from two others (a modulus or the ratio its card leaves blank: E = 2 G (1 + ν),
// G = E / (2 (1 + ν)), ν = E / (2 G) − 1) is derived again from their values at T.
//
// The temperature of the materials of a subcase is that of its TEMPERATURE(MATERIAL) set or, in a static analysis
// that selects none, that of its TEMPERATURE(LOAD) set, as the input format defines them; with neither, the
// materials keep the constants of their cards. The stiffness is made once for the run: the subcases the analysis
// computes must come to the same set (or all to none), and that set must give a temperature to every grid point;
// otherwise the run is refused, the subcases or the set named.
//
// Each element takes its materials at its own temperature: that of its PlateTemperatureLoad or LineElemTemperatureLoad,
// or the mean of its grid points. The constants are uniform in the element, an approximation of the order of the mesh
// size squared. A set that gives one temperature to every grid point changes the tables of the snapshot once; another
// one gives it an input::MaterialTemperatureField, which the elements read.

inline constexpr std::string_view MATERIAL_TEMPERATURE_CARD = "IsoMatTemperature";
inline constexpr std::array<std::string_view, 4> MATERIAL_TABLE_CARDS = {"TableMaterial1", "TableMaterial2",
                                                                         "TableMaterial3", "TableMaterial4"};

// The temperature an element has of its own (elements::ElementTemperature): its mean, and the gradient through the
// thickness of a shell or the change along a line element.
struct OwnTemperature
{
    std::int32_t elementId = 0;
    double mean = 0.0;
    double gradient = 0.0;
};

// What a run does with the temperature-dependent materials of its model.
struct MaterialTemperaturePlan
{
    bool hasTemperatureMaterials = false; // the model has IsoMatTemperature cards
    std::optional<std::int32_t> set;      // the temperature set of the materials; none: the constants of the cards
    bool isUniform = true;                // that set gives one temperature to every grid point and element
    double temperature = 0.0;             // that temperature, or the lowest one
    double highestTemperature = 0.0;
    // A set of several temperatures: at each row of the node table, and of the elements that have their own, by ID.
    std::vector<double> atGrid;
    std::vector<OwnTemperature> ofElements;
};

// The plan of a run of `analysis` on `snapshot`. Errors (code "material-temperature") in `sink`: subcases that come
// to different sets, a set no temperature card defines, a set that leaves a grid point without a temperature, and, for
// each IsoMatTemperature card, a table the model does not define, a table of thermal strains (a negative ID for the
// expansion coefficient) and a table that cannot be evaluated at the temperature.
[[nodiscard]] MaterialTemperaturePlan planMaterialTemperatures(const input::ModelSnapshot& snapshot,
                                                               AnalysisKind analysis, base::MemoryBudget& budget,
                                                               base::DiagnosticSink& sink);

// Whether the model has temperature-dependent materials or a subcase selects a temperature set for the materials: an
// analysis then runs on the snapshot with its materials evaluated (materialsAtTemperature).
[[nodiscard]] bool hasMaterialTemperatures(const input::ModelSnapshot& snapshot);

// For such a model, its snapshot marked as evaluated with the constants of its cards, for what reads the structure of
// the model and not its stiffness (the units of a condensation, the estimate of the memory of a run); nothing for
// another model.
[[nodiscard]] std::optional<input::ModelSnapshot> withMaterialsOfCards(const input::ModelSnapshot& snapshot);

// The snapshot with its temperature-dependent materials at the temperature of the plan: the constants of the
// materials table and of the IsoMat cards (input::ColumnOverlay, `keepAlive` as for ColumnOverlay::applyTo), marked
// (ModelSnapshot::hasMaterialsAtTemperature). A plan without a set marks the snapshot and changes no value.
// Precondition: the plan is of this snapshot, with no error.
[[nodiscard]] input::ModelSnapshot materialsAtTemperature(const input::ModelSnapshot& snapshot,
                                                          const MaterialTemperaturePlan& plan,
                                                          const std::shared_ptr<const void>& keepAlive);

// The value at `temperature` of the material table `tableId` for a constant `cardValue` of the IsoMat, or nothing,
// `problem` saying why: the model has no table of that ID, or it has no point, or a logarithmic axis meets a value
// that is not above zero.
[[nodiscard]] std::optional<double> materialTableValue(const input::ModelSnapshot& snapshot, std::int32_t tableId,
                                                       double temperature, double cardValue, std::string& problem);

} // namespace oos::solutions
