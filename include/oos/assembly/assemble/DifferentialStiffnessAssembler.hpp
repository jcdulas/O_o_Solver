#pragma once

#include "oos/assembly/assemble/ElementSet.hpp"
#include "oos/assembly/assemble/PreloadState.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/threading/CancellationToken.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/linalg/sparse/SparseAssembler.hpp"

namespace oos::assembly
{

// The differential stiffness matrix K_d of the g set under a preload (SOL 105): the
// element differential stiffness matrices of every batch with stiffness (ElementFamily::computeDifferentialStiffness,
// from the element's internal forces under the preload displacements, and its temperatures for a thermal preload), in
// the displacement systems of the grid points, added by linalg::SparseAssembler on the node pattern of the stiffness
// (the pattern couples the nodes of every element, so K_d has the structure of K: one symbolic factor serves
// K + σ·K_d). The element types without differential stiffness (ElementFamily::isDifferentiallyInert: springs, bushes,
// gaps, fasteners) add nothing. The order of the sums is that of StiffnessAssembler, whatever the number of threads.
//
// The rigid elements. A rigid element whose six components of one point are independent (a RigidBodyStar, a
// RigidBodyMulti, a RigidBar or RigidBarFromA of that kind) moves its points with that point as a rigid body, to the
// second order u_p = u_a + θ × r_p + ½ θ × (θ × r_p), r_p = x_p − x_a and θ the rotation of the point a. The forces f_p
// that the rest of the model applies to it at its dependent points (the opposite of the forces of the relation on
// them, −q_mpc of the preload: PreloadState::constraintForces) then have the potential −Σ f_p · u_p, whose second
// variation is the differential stiffness on the rotation of a,
//     K_θθ = Σ_p [ (f_p · r_p) I − ½ (f_p r_pᵀ + r_p f_pᵀ) ]
// (J. H. Argyris, "An excursion into large rotations", Computer Methods in Applied Mechanics and Engineering 32, 1982:
// the second-order term of a finite rotation). A force carried along a rigid arm of length c in compression gives
// −P c: a column loaded through a rigid extension of length c buckles under k L tan(k L) = L / c, where without the
// term it buckled as the column alone. The other rigid elements (RigidRod, RigidInterpolation, the rigid plates) add
// nothing.
//
// SOL 105 solves (K + λ·K_d)·φ = 0 with K_d of the preload at scale 1. A constant preload is added to the stiffness
// itself, K + K_d, in both eigenvalue analyses.
//
// Thread-safety: const methods; assemble() may run concurrently on different targets. Ownership: borrows the set and
// the DOF map, which must outlive it.
class DifferentialStiffnessAssembler
{
public:
    DifferentialStiffnessAssembler(const ElementSet& set, const DofMap& dofMap, linalg::AssemblyOptions options = {})
        : m_set(&set), m_dofMap(&dofMap), m_options(options)
    {
    }

    // Reports every element whose differential stiffness the facets cannot compute
    // (ElementFamily::checkDifferentialStiffness of every batch with stiffness).
    void check(base::DiagnosticSink& sink) const;

    // Adds K_d of the preload to `target` (not cleared first). Preconditions: check() reported no error, and the
    // pattern of `target` couples the nodes of every element (ElementConnectivity). Throws std::invalid_argument when
    // the displacements of the preload are not of the g-set size, and as linalg::SparseAssembler.
    void assemble(const PreloadState& preload, linalg::BlockSparseMatrix& target, base::ThreadPool* pool = nullptr,
                  const base::CancellationToken* cancellation = nullptr) const;

private:
    const ElementSet* m_set;
    const DofMap* m_dofMap;
    linalg::AssemblyOptions m_options;
};

} // namespace oos::assembly
