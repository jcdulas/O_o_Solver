#pragma once

#include "oos/assembly/assemble/ElementSet.hpp"
#include "oos/assembly/constraints/RigidElimination.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/base/ids/EntityId.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/CancellationToken.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/elements/core/ElementTemperatures.hpp"
#include "oos/input/tables/PointIndex.hpp"
#include "oos/input/tables/RigidTable.hpp"

#include <span>
#include <vector>

namespace oos::assembly
{

// The growth of the rigid elements in one load case, kept on the DOFs it moves: the displacement u0 of their dependent
// DOFs (addRigidExpansion) and the forces K·u0 the structure opposes to it. The displacements of the case satisfy
//     u_m = Gm·u_n + u0,   that is   u = v + u0,   v_m = Gm·v_n,
// so that v is the solution, under the relations alone, of the loads P − K·u0:
//     K·v − (P − K·u0) = K·u − P,
// the same reactions. An analysis that solves with the relations takes −K·u0 among its thermal loads (addForces) and
// adds u0 to the displacements it finds (addTo). Empty without a growth.
struct RigidGrowth
{
    std::vector<base::DofIndex> dofs;      // the DOFs that grow, increasing (bounded by the rigid elements)
    std::vector<double> values;            // u0 there
    std::vector<base::DofIndex> forceDofs; // the DOFs of the elements on them, increasing
    std::vector<double> forces;            // K·u0 there

    [[nodiscard]] bool isEmpty() const noexcept { return dofs.empty(); }
    // Adds u0, or `factor`·K·u0, to a g-set vector.
    void addTo(std::span<double> displacementsG) const;
    void addForces(double factor, std::span<double> forcesG) const;
};

// The growth under the temperatures of a case with the relations `gm` of its constraint set, those of the element
// formulation among them (`formulation`, null: none): `dofs` and `values` alone (makeGrowthForces makes the others).
[[nodiscard]] RigidGrowth rigidGrowthOf(const input::RigidTable& table, const RigidElimination& gm,
                                        const FormulationRelations* formulation, const DofMap& dofMap,
                                        const input::PointIndex& points,
                                        const elements::ElementTemperatures& temperatures, base::MemoryBudget& budget);

// Makes the forces K·u0 of every growth in one pass over the elements with stiffness (an element without a DOF that
// grows computes its stiffness only when its family does not give its DOFs apart).
void makeGrowthForces(const ElementSet& set, const DofMap& dofMap, std::span<RigidGrowth> growths,
                      base::ThreadPool* pool, const base::CancellationToken* cancellation);

} // namespace oos::assembly
