#pragma once

#include "oos/assembly/constraints/FormulationRelations.hpp"
#include "oos/assembly/constraints/RigidElimination.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/elements/core/ElementTemperatures.hpp"
#include "oos/input/tables/PointIndex.hpp"
#include "oos/input/tables/RigidTable.hpp"

#include <span>

namespace oos::assembly
{

// Whether a rigid element of the table has a thermal expansion coefficient other than zero.
[[nodiscard]] bool hasRigidExpansion(const input::RigidTable& table);

// The growth of the rigid elements under the temperatures of a subcase: the displacement u0 of their dependent DOFs
// when every independent DOF is at rest, so that
//     u_m = Gm·u_n + u0.
// An element of coefficient α whose point p is at the temperature T_p grows along the arm from its first point 0, the
// first independent one (the reference point of a RigidInterpolation):
//     w_p = α·(½(T_0 + T_p) − T_ref)·(x_p − x_0),
// T_ref the initial temperature of the point, or the reference temperature of the element in a subcase without initial
// temperatures. Its relation u_m = Σ c_j·u_j, which every rigid motion satisfies, holds for the displacements less w:
//     u_m = Σ c_j·u_j + (w_m − Σ c_j·w_j).
// The choice of the point 0 changes w by a translation under one temperature, hence nothing. A relation on the
// dependent DOF of another adds the growth of that one (the chains of RigidElimination).
//
// Adds u0 to `growthG` (g set), at the dependent DOFs of `gm` alone. A point without a temperature has that of the
// reference: no growth. `formulation`: the relations of the element formulation among those of `gm` (null: none),
// whose terms on the dependent DOFs of a rigid element were replaced by its own (FormulationRelations::growthTerms):
// an edge of shells between two points of a star grows with them.
void addRigidExpansion(const input::RigidTable& table, const RigidElimination& gm, const DofMap& dofMap,
                       const input::PointIndex& points, const elements::ElementTemperatures& temperatures,
                       std::span<double> growthG, const FormulationRelations* formulation);

} // namespace oos::assembly
