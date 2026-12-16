#pragma once

#include "oos/assembly/assemble/PreloadState.hpp"
#include "oos/assembly/constraints/RigidElimination.hpp"
#include "oos/assembly/singularities/NodeDiagonalBlockSet.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/CancellationToken.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/solutions/common/AnalysisModel.hpp"

namespace oos::solutions
{

// The n-set diagonal blocks of the grid point singularity processor (ConstrainedSystemOptions::diagonalBlocks) of a
// model whose matrices are not assembled (the pencils from the elements, ElementEigenSystem): the stiffness of each
// element carried onto the n set through Gm (Knn's terms: K_red = Tᵀ·K_e·T, a dependent DOF its row of Gm) and the
// 3 × 3 blocks of the translations and of the rotations of each grid point it reaches summed, with the diagonal of
// each scalar point. With a constant preload, the stiffness of an element is K_e + K_d,e of that state. The nodes of
// the entities of an element formulation have no block (they do not enter the singularity processor:
// docs/mixed-hybrid-formulation-spec.md section 5.8).
//
// With a pool, the elements' matrices are made in pieces of a fixed size on it and their blocks summed in element
// order after each wave: the same values whatever the threads. Throws MemoryBudgetError and OperationCancelledError.
[[nodiscard]] assembly::NodeDiagonalBlockSet elementDiagonalBlocks(const AnalysisModel& model,
                                                                   const assembly::RigidElimination& gm,
                                                                   const assembly::PreloadState& constantPreload,
                                                                   base::MemoryBudget& budget, base::ThreadPool* pool,
                                                                   const base::CancellationToken* cancellation);

} // namespace oos::solutions
