#pragma once

#include <array>
#include <cmath>
#include <cstddef>

namespace oos::output
{

// A stress in three rectangular axes: oxx, oyy, ozz, txy, tyz, txz (the order of the rows of the solids).
inline constexpr std::size_t STRESS_COMPONENTS = 6;
using StressTensor = std::array<double, STRESS_COMPONENTS>;

// The von Mises value of a stress: √(½[(σxx − σyy)² + (σyy − σzz)² + (σzz − σxx)²] + 3[τxy² + τyz² + τxz²]).
[[nodiscard]] inline double vonMisesOf(const StressTensor& s)
{
    const double normal = 0.5 * ((s[0] - s[1]) * (s[0] - s[1]) + (s[1] - s[2]) * (s[1] - s[2]) +
                                 (s[2] - s[0]) * (s[2] - s[0]));
    return std::sqrt(normal + 3.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5]));
}

// value / reference, 0 when the reference is zero (a discontinuity over a stress that vanishes).
[[nodiscard]] inline double discontinuityRatio(double value, double reference)
{
    return reference > 0.0 ? value / reference : 0.0;
}

// The discontinuities of the elements of a model gathered into one relative value (O. C. Zienkiewicz, J. Z. Zhu, A
// simple error estimator and adaptive procedure for practical engineering analysis, IJNME 24, 1987, equation 10 of
// the percentage error, here with the von Mises value of the stresses in place of their energy): with σ* the smoothed
// stress (the mean at each grid point), Δ = σ − σ* and V the volume of an element,
//   relative = √( Σ V·mean(vm(Δ)²) / Σ V·(mean(vm(σ*)²) + mean(vm(Δ)²)) ),
// the means over the corners of the element (and over the two fibres of a shell). Each element counts for its volume,
// so a singularity, which spoils a few elements, weighs less as the mesh is refined.
struct StressErrorSums
{
    double volume = 0.0;
    double errorSquares = 0.0;  // Σ V·mean(vm(Δ)²)
    double stressSquares = 0.0; // Σ V·mean(vm(σ*)²)

    void add(double elementVolume, double meanErrorSquare, double meanStressSquare)
    {
        volume += elementVolume;
        errorSquares += elementVolume * meanErrorSquare;
        stressSquares += elementVolume * meanStressSquare;
    }
    // The root mean square over the volume of the smoothed stress and of the difference to it.
    [[nodiscard]] double stress() const { return volume > 0.0 ? std::sqrt(stressSquares / volume) : 0.0; }
    [[nodiscard]] double error() const { return volume > 0.0 ? std::sqrt(errorSquares / volume) : 0.0; }
    [[nodiscard]] double relative() const
    {
        return std::sqrt(discontinuityRatio(errorSquares, errorSquares + stressSquares));
    }
};

} // namespace oos::output
