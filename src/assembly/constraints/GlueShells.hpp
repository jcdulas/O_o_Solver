#pragma once

#include "oos/assembly/constraints/GlueSearch.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/elements/core/FormulationModel.hpp"
#include "oos/elements/core/SnapshotIndex.hpp"

#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace oos::assembly
{

// Where the material of a shell is across it: half its thickness, and the distance from the reference surface its grid
// points describe to its middle surface, along its normal (the offset of the element plus that of its laminate).
struct ShellSkin
{
    std::int32_t elementId = 0;
    double halfThickness = 0.0;
    double offset = 0.0;
};

// The skins of the shells of the model (PIERCED_SHELL_CARDS), by element and by grid point: two sheets laid on one
// another touch with their middle surfaces the sum of their half thicknesses apart (the distance the contact search of
// the model measures).
struct ShellSkins
{
    std::vector<ShellSkin> byElement;        // sorted by element ID; bounded by the shells
    std::vector<double> halfThicknessByGrid; // the largest of the shells at each grid point, by grid row
    // The way from each grid point to the middle surface of its shells, in the basic system: the mean of theirs by
    // their areas, as the contact search of the model takes it. Empty when no shell has an offset.
    std::vector<base::Vec3> offsetByGrid;
    double largestHalfThickness = 0.0; // of halfThicknessByGrid
    double largestOffset = 0.0;        // the largest length of offsetByGrid

    [[nodiscard]] ShellSkin ofElement(std::int32_t elementId) const
    {
        const auto found = std::lower_bound(byElement.begin(), byElement.end(), elementId,
                                            [](const ShellSkin& skin, std::int32_t id) { return skin.elementId < id; });
        return found != byElement.end() && found->elementId == elementId ? *found : ShellSkin{};
    }
    [[nodiscard]] base::Vec3 offsetAt(std::int32_t gridRow) const
    {
        return offsetByGrid.empty() ? base::Vec3{} : offsetByGrid[static_cast<std::size_t>(gridRow)];
    }
    // How far from its grid point the surface of a shell may be.
    [[nodiscard]] double reach() const noexcept { return largestHalfThickness + largestOffset; }
};

// The skins of the shells of the snapshot of `index`. The thickness of a shell is the mean of its corners (a corner as
// given, a fraction of T under TFLAG 1, T when blank) where its card gives them, else T; nothing for a shell whose
// section the element itself refuses (it reports why).
[[nodiscard]] ShellSkins shellSkinsOf(const elements::SnapshotIndex& index, const DofMap& dofMap);

// How far from a face a point may be and still be tied: the tolerances, and how far the surfaces of the shells on
// either side are from their grid points.
[[nodiscard]] double searchRadiusOf(std::span<const GlueFace> faces, const GlueTolerances& tolerances,
                                    const ShellSkins& skins);

// What a tie reads of the motion of a primary face of a formulation with unknowns besides its grid points: that of its
// surface too under a point that may be off its shell (an offset shell, a shell on the face of a solid).
[[nodiscard]] elements::FormulationModel::FaceRotation rotationToRead(bool isOfShell, const GlueFace& face,
                                                                      base::Vec3 offset);

// The way from the point of a shell that a face holds to the reference point `position` of the shell, when they are
// apart (zero otherwise): on the face of a shell that point is on the middle surface of the shell, `offset` away; on
// the face of a solid, which has no rotation to carry a point off it, it is the one on the face.
[[nodiscard]] base::Vec3 ownArmOf(const elements::FormulationModel::PointMotion& motion, base::Vec3 position,
                                  base::Vec3 offset, double tolerance);

} // namespace oos::assembly
