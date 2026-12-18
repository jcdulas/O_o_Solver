#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <string_view>
#include <utility>

namespace oos::elements
{

// The temperature an element-wise card gives to one element (PlateTemperatureLoad: the mean temperature TBAR of a shell
// and its gradient TPRIME through the thickness; LineElemTemperatureLoad: the temperature at end A of a bar and the
// change to end B, and its gradients across the section).
struct ElementTemperature
{
    std::int32_t elementId = 0;
    double mean = 0.0;
    double gradient = 0.0;
    // LineElemTemperatureLoad only (0 for the other cards): the temperature gradients across the section of a bar or
    // beam, along the element y axis at ends A and B, then along z at ends A and B (per unit length).
    std::array<double, 4> lineGradients{};
};

// The places of ElementTemperature::lineGradients.
inline constexpr std::size_t LINE_GRADIENT_Y_AT_A = 0;
inline constexpr std::size_t LINE_GRADIENT_Y_AT_B = 1;
inline constexpr std::size_t LINE_GRADIENT_Z_AT_A = 2;
inline constexpr std::size_t LINE_GRADIENT_Z_AT_B = 3;

// The temperatures of one temperature set as the element facets read them: one value per grid point row (TEMP, the
// DefaultTemperatureLoad default in place of a grid point the TEMP cards leave out; NaN for a grid point with neither)
// and the element-wise temperatures (PlateTemperatureLoad, LineElemTemperatureLoad), sorted by element ID.
struct TemperatureSet
{
    std::span<const double> atGrid; // empty: the set gives no temperature
    std::span<const ElementTemperature> ofElements;

    [[nodiscard]] bool isEmpty() const noexcept { return atGrid.empty() && ofElements.empty(); }
    // The temperature of a grid point row, or nothing.
    [[nodiscard]] std::optional<double> atGridRow(std::int32_t row) const
    {
        if (atGrid.empty() || !std::isfinite(atGrid[static_cast<std::size_t>(row)]))
            return std::nullopt;
        return atGrid[static_cast<std::size_t>(row)];
    }
    // The element-wise temperature of an element, or nothing.
    [[nodiscard]] const ElementTemperature* ofElement(std::int32_t elementId) const
    {
        const auto found =
            std::lower_bound(ofElements.begin(), ofElements.end(), elementId,
                             [](const ElementTemperature& t, std::int32_t id) { return t.elementId < id; });
        return found != ofElements.end() && found->elementId == elementId ? &*found : nullptr;
    }
};

// An enforced axial deformation of one element (DEFORM: D, the change of length of a Rod2, Rod2InlineSection,
// Tube2, Bar2 or Beam2, positive an elongation).
struct ElementDeformation
{
    std::int32_t elementId = 0;
    double elongation = 0.0;
};

// The element types DEFORM applies to (the one-dimensional elements), sorted.
inline constexpr std::array<std::string_view, 5> DEFORMABLE_LINE_CARDS{
    "Bar2", "Beam2", "Rod2", "Rod2InlineSection", "Tube2"};
static_assert(std::is_sorted(DEFORMABLE_LINE_CARDS.begin(), DEFORMABLE_LINE_CARDS.end()));
[[nodiscard]] inline bool takesElementDeformations(std::string_view card) noexcept
{
    return std::binary_search(DEFORMABLE_LINE_CARDS.begin(), DEFORMABLE_LINE_CARDS.end(), card);
}

// The initial strains of a static subcase: its thermal load and its element deformations, which load the structure
// the same way (an imposed strain held by the stiffness; the total load is the sum of the external, thermal, element
// deformation and enforced displacement loads).
// - The temperatures (linear statics): the thermal strain is α (T − T0), T the
//   temperatures of the TEMPERATURE(LOAD) set and T0 those of the TEMPERATURE(INITIAL) set when the Case Control gives
//   one, else the reference temperature TREF of each element's material (`initial` empty). `hasTemperatureLoad` false:
//   the subcase has no TEMPERATURE(LOAD) (a DEFORM alone), no element takes a thermal strain.
// - The element deformations of the DEFORM set (Case Control DEFORM, Bulk Data DEFORM), sorted by element ID, one
//   per element: the free axial strain D/L of a rod, bar or beam, added to its thermal strain α ΔT (the equivalent
//   loads are those of the free elongation, the recovery subtracts it: the axial force is EA (ε − α ΔT − D/L)).
//
// The initial strains of a combination of subcases (SUBCOM) are those of the subcases it combines, each times its
// coefficient, as its displacements are: `terms` then holds them and the sets above are empty. An initial strain is
// linear in the temperatures and the elongations of a term, but the temperature a term starts from is its own
// (its TEMPERATURE(INITIAL) set, or the TREF of each material), so the terms are not summed into one set: each
// element sums its changes (combinedChangeOf).
//
// Thread-safety: a view (spans); immutable. Ownership: borrows the buffers of its builder (assembly::TemperatureField).
struct ElementTemperatures;

// One term of the initial strains of a combination of subcases: those of `temperatures` times `factor`.
struct WeightedTemperatures
{
    double factor = 1.0;
    const ElementTemperatures* temperatures = nullptr;
};

struct ElementTemperatures
{
    TemperatureSet load;
    TemperatureSet initial;
    bool hasTemperatureLoad = true;
    std::span<const ElementDeformation> deformations{};
    std::int32_t deformationSet = 0; // the DEFORM set ID, for the messages (0: none)
    std::span<const WeightedTemperatures> terms{}; // a combination of subcases: its terms (the sets above are empty)

    [[nodiscard]] bool isCombination() const noexcept { return !terms.empty(); }

    // The enforced elongation D of an element, 0 when the DEFORM set gives it none; of a combination, the sum of
    // those of its terms times their factors.
    [[nodiscard]] double elongationOf(std::int32_t elementId) const
    {
        if (isCombination())
        {
            double sum = 0.0;
            for (const WeightedTemperatures& term : terms)
                sum += term.factor * term.temperatures->elongationOf(elementId);
            return sum;
        }
        const auto found =
            std::lower_bound(deformations.begin(), deformations.end(), elementId,
                             [](const ElementDeformation& d, std::int32_t id) { return d.elementId < id; });
        return found != deformations.end() && found->elementId == elementId ? found->elongation : 0.0;
    }
};

// The change of a combination of subcases: the sum over its terms of `add(sum, change of the term, factor)`, where
// `resolve(temperatures of the term)` gives the change of one term (a Resolution, or any type with the same `value`
// and `problem`, tested as a bool). The first term that cannot be resolved gives its problem.
template <typename Change, typename Resolve, typename Add>
[[nodiscard]] auto combinedChangeOf(const ElementTemperatures& temperatures, Change sum, Resolve&& resolve, Add&& add)
    -> decltype(resolve(temperatures))
{
    using Result = decltype(resolve(temperatures));
    for (const WeightedTemperatures& term : temperatures.terms)
    {
        Result part = resolve(*term.temperatures);
        if (!part)
            return part;
        add(sum, *part.value, term.factor);
    }
    return Result::success(std::move(sum));
}

} // namespace oos::elements
