#pragma once

#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/assembly/dofs/EntityForceCarry.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/output/arrays/NodalResultTable.hpp"
#include "oos/output/arrays/OutputPlan.hpp"

#include <cstdint>
#include <optional>
#include <span>
#include <string>

namespace oos::output
{

// Makes the nodal result tables of the data contract from g-set vectors (one value per DOF of DofMap: six per grid
// point in its CD system, one per scalar point): every point of the model is a row, in the order of the node table,
// the grid points before the scalar points, the order of the tables of DISPLACEMENT = ALL and SPCFORCES = ALL.
//
// An element formulation that has unknowns outside the grid points (those of the edges, faces and interiors of the
// mixed hybrid formulation) also has loads and forces of relations on them. The tables name grid points only:
// buildForces() carries these forces to the grid points of their entities, as the support forces are, so that a table
// has the resultant of what it reports (docs/mixed-hybrid-formulation-spec.md section 10.1).
//
// Thread-safety: const; safe concurrently. Ownership: borrows the DOF map, which must outlive this.
class NodalResultBuilder
{
public:
    explicit NodalResultBuilder(const assembly::DofMap& dofMap);

    // Throws std::invalid_argument when `valuesG` is not of the g-set size.
    [[nodiscard]] NodalResultTable build(std::string kind, std::int32_t subcase, std::span<const double> valuesG,
                                         base::MemoryBudget& budget) const;
    // The table of the points of a SET only (`members` sorted; every point when `isAll`), in the same order.
    [[nodiscard]] NodalResultTable build(std::string kind, std::int32_t subcase, std::span<const double> valuesG,
                                         base::MemoryBudget& budget, bool isAll,
                                         std::span<const std::int32_t> members) const;
    // The same for the applied loads and the multipoint constraint forces: with the forces on the unknowns of the
    // element formulation carried to the grid points (build() without such unknowns). The support forces are given to
    // build(): the constraint set carries its own reactions (assembly::SpcSet::carryDerivedReactions).
    [[nodiscard]] NodalResultTable buildForces(std::string kind, std::int32_t subcase, std::span<const double> forcesG,
                                               base::MemoryBudget& budget, bool isAll,
                                               std::span<const std::int32_t> members) const;
    // The table of an output request, of the points it names: buildForces() for the applied loads and the multipoint
    // constraint forces, build() for the others.
    [[nodiscard]] NodalResultTable buildOutput(OutputKind kind, std::int32_t subcase, std::span<const double> valuesG,
                                               base::MemoryBudget& budget, const OutputRequestPlan& request) const;

private:
    const assembly::DofMap* m_dofMap;
    std::optional<assembly::EntityForceCarry> m_carry; // empty without unknowns outside the grid points
};

} // namespace oos::output
