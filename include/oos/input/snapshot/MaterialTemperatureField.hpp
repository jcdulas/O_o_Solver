#pragma once

#include <array>
#include <cstdint>
#include <span>

namespace oos::input
{

// The constants of an isotropic material in the order of the materials table: e, g, density, st, sc, ss, nu, a,
// referenceTemperature.
using IsotropicConstants = std::array<double, 9>;

// The temperature-dependent isotropic materials of a snapshot whose elements are at different temperatures: the
// temperature of each element, and the constants of a material at a temperature. An element of the snapshot reads its
// IsoMat through it (elements::resolveIsotropicMaterial) instead of taking the constants of the materials table.
// solutions::MaterialTemperatures makes it from the temperature set of the subcases and the material tables.
//
// Thread-safety: const methods may run concurrently.
class MaterialTemperatureField
{
public:
    virtual ~MaterialTemperatureField() = default;

    // The temperature of an element: that of its PlateTemperatureLoad or LineElemTemperatureLoad, or the mean of its
    // grid points (their rows in the node table; a negative row, an absent mid-side node, is left out).
    [[nodiscard]] virtual double temperatureOf(std::int32_t elementId,
                                               std::span<const std::int32_t> gridRows) const = 0;
    // Replaces the constants of a material that depend on the temperature by their values at `temperature`; a material
    // without a temperature card keeps them.
    virtual void evaluate(std::int32_t materialId, double temperature, IsotropicConstants& constants) const = 0;
};

} // namespace oos::input
