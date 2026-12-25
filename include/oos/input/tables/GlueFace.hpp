#pragma once

#include "oos/base/math/Vec3.hpp"
#include "oos/input/tables/FaceShapeFunctions.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>

namespace oos::input
{

// The most grid points of a face: a quadratic quadrilateral.
inline constexpr std::size_t MAX_GLUE_FACE_POINTS = 8;

// One face of a glued surface: the grid points of the face in the order of O_o_Model (the corners, then the
// mid-side points of its edges, 0 for an absent one, as FaceShapeFunctions reads them) and their positions in the basic
// system (zero for an absent mid-side point). Trivially copyable: kept in budgeted arrays.
struct GlueFace
{
    std::array<std::int32_t, MAX_GLUE_FACE_POINTS> gridIds{};
    std::array<base::Vec3, MAX_GLUE_FACE_POINTS> positions{};
    std::int32_t pointCount = 0; // 3, 4, 6 or 8
    // Half the thickness of the shell whose face it is (0 for the face of a solid): its surface is that far from the
    // reference surface the grid points describe.
    double halfThickness = 0.0;
    // Of a shell: the distance from its reference surface to its middle surface along the normal of the face (the
    // offset of the element, and that of a laminate that is not centred on its reference surface).
    double offset = 0.0;

    [[nodiscard]] std::span<const std::int32_t> grids() const noexcept
    {
        return {gridIds.data(), static_cast<std::size_t>(pointCount)};
    }
    [[nodiscard]] std::size_t cornerCount() const noexcept { return pointCount == 3 || pointCount == 6 ? 3 : 4; }
    // The functions of the face at local coordinates (ξ, η). Precondition (and of what follows): a valid face, one
    // faceShapeFunctions accepts.
    [[nodiscard]] FaceShapeValues shapeAt(FaceCoordinates at) const;
    // The point of the face at local coordinates (ξ, η): Σ N_i(ξ, η)·x_i.
    [[nodiscard]] base::Vec3 pointAt(FaceCoordinates at) const;
    // Its two tangents there, x_,ξ and x_,η.
    [[nodiscard]] std::array<base::Vec3, 2> tangentsAt(FaceCoordinates at) const;
    // The unit normal there, x_,ξ × x_,η (zero where the tangents are parallel).
    [[nodiscard]] base::Vec3 normalAt(FaceCoordinates at) const;
    // The local coordinates of the foot of `target` on the surface of the face, by Gauss-Newton on
    // |target − x(ξ, η)|²: outside the face when the foot is. Nothing when the iterations leave the finite numbers (a
    // degenerate face).
    [[nodiscard]] std::optional<FaceCoordinates> footOf(base::Vec3 target) const;
};

} // namespace oos::input
