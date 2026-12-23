#pragma once

#include "oos/base/math/Vec3.hpp"
#include "oos/elements/core/ElementBatchView.hpp"
#include "oos/elements/core/ElementDof.hpp"
#include "oos/input/tables/GlueLayerTable.hpp"

#include <array>
#include <vector>

namespace oos::elements
{

// One term of the translation of a point: a DOF and the translation (basic) a unit value of it gives.
struct GlueMotionTerm
{
    ElementDof dof;
    base::Vec3 motion;
};

// Appends the terms of the translation of the point `position` of space carried by the surface of `face` from its
// point at the local coordinates `at` (GlueLayerElement.hpp, "Motion of a surface"). False when the formulation of the
// view has its own unknowns and does not have the face.
[[nodiscard]] bool appendSurfaceMotion(const ElementBatchView& view, const input::GlueLayerFace& face,
                                       input::FaceCoordinates at, const base::Vec3& position,
                                       std::vector<GlueMotionTerm>& terms);

} // namespace oos::elements
