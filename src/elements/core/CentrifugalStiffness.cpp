#include "oos/elements/core/CentrifugalStiffness.hpp"

namespace oos::elements
{

std::vector<double> centrifugalStiffness(std::span<const double> mass, std::size_t size,
                                         std::span<const TranslationUnknowns> translations)
{
    std::vector<double> stiffness(size * size, 0.0);
    for (const TranslationUnknowns& vector : translations)
        for (std::size_t to = 0; to < 3; ++to)
            for (std::size_t from = 0; from < 3; ++from)
            {
                // A(i, j): the acceleration along `to` of a unit displacement along `from`.
                const double rate = vector.gradient(to, from);
                if (rate == 0.0 || vector.places[to] < 0 || vector.places[from] < 0)
                    continue;
                const auto i = static_cast<std::size_t>(vector.places[to]);
                const auto j = static_cast<std::size_t>(vector.places[from]);
                for (std::size_t row = 0; row < size; ++row)
                {
                    const double half = -0.5 * rate * mass[row * size + i];
                    stiffness[row * size + j] += half;
                    stiffness[j * size + row] += half;
                }
            }
    return stiffness;
}

} // namespace oos::elements
