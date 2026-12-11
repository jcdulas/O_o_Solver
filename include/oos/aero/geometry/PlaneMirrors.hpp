#pragma once

#include "oos/base/math/Vec3.hpp"

#include <cstdint>
#include <vector>

namespace oos::aero
{

// The symmetry keys of a model (AeroStaticParams), about the xz plane (y → −y) and about the xy plane (z → −z): +1 the
// flow of the mirror is the mirror image of the flow of the model (symmetric), −1 its opposite (antisymmetric), 0 the
// model has no mirror in that plane.
struct SymmetryKeys
{
    std::int32_t xz = 0;
    std::int32_t xy = 0;
};

// One mirror of a model in its planes of symmetry: in the xz plane, in the xy plane or in both, with the factor of its
// flow (the key of the plane, or the product of the two keys). The flow of the copy is `factor` times the mirror image
// of the flow of the model: a point, a velocity, a force and the axis of a doublet go to their mirror images (`of`); a
// vortex, whose sense is that of a rotation, also turns over (DoubletLatticeSteady).
struct PlaneMirror
{
    bool inXz = false;
    bool inXy = false;
    double factor = 1.0;

    [[nodiscard]] base::Vec3 of(const base::Vec3& v) const noexcept
    {
        return {v.x(), inXz ? -v.y() : v.y(), inXy ? -v.z() : v.z()};
    }
};

// The mirrors of the keys that are not zero: in the xz plane, in the xy plane, then in both when neither key is zero.
// Without a key, none: the model is the whole configuration.
[[nodiscard]] inline std::vector<PlaneMirror> planeMirrorsOf(SymmetryKeys keys)
{
    std::vector<PlaneMirror> mirrors; // three at most
    if (keys.xz != 0)
        mirrors.push_back({true, false, static_cast<double>(keys.xz)});
    if (keys.xy != 0)
        mirrors.push_back({false, true, static_cast<double>(keys.xy)});
    if (keys.xz != 0 && keys.xy != 0)
        mirrors.push_back({true, true, static_cast<double>(keys.xz * keys.xy)});
    return mirrors;
}

} // namespace oos::aero
