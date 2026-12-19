#pragma once

#include "oos/assembly/assemble/ElementSet.hpp"
#include "oos/assembly/assemble/NonStructuralMassShares.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/base/math/Mat3.hpp"
#include "oos/elements/core/ElementFamily.hpp"
#include "oos/elements/core/ElementMatrixBlock.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace oos::assembly
{

// The pressures of a preload that follow the surface they act on, per batch of an element set (its index in
// ElementSet::batches()), in the order of the batch rows.
using FollowerPressures = std::vector<std::vector<elements::ElementPressure>>;

// The inertial loads of a preload that change with the displacements: those of an acceleration field that varies with
// the position, a rotation (RotationalForceLoad). Ownership: borrows the shares.
struct CentrifugalField
{
    base::Mat3 gradient{}; // of the field, its symmetric part, in the basic system, times PARAM WeightToMass
    elements::MassFormulation formulation = elements::MassFormulation::Lumped;
    const NonStructuralMassShares* shares = nullptr; // the non-structural mass the loads have, on the same element set
};

// A preload as the elements read it (PreloadState::onElements), and its differential stiffness element by element: the
// one place where the terms of it are put together, for every way of assembling them. Ownership: as PreloadState.
struct PreloadOnElements
{
    elements::NodalDisplacements displacements;
    const FollowerPressures* pressures = nullptr;  // null: none
    const CentrifugalField* centrifugal = nullptr; // null: none

    // Whether a batch may have a differential stiffness: its elements have a stiffness, or a mass that the rotation of
    // the preload pulls.
    [[nodiscard]] bool reaches(const AssemblyBatch& batch) const noexcept;
    // Appends the differential stiffness of the rows `range` of a batch of index `batchIndex`, the rows in order: that
    // of the element forces (ElementFamily::computeDifferentialStiffness), then the load stiffness of its pressures
    // (computeFollowerStiffness) and of its centrifugal forces (computeCentrifugalStiffness). Nothing for a batch that
    // the preload does not reach.
    void appendDifferentialStiffness(std::size_t batchIndex, const AssemblyBatch& batch, elements::ElementRange range,
                                     elements::ElementMatrixBlock& block) const;
};

// The static state whose internal forces make a differential stiffness K_d: the displacements of a static subcase on
// the g set of the model, and what its element forces need beside them. An eigenvalue analysis may have two: the state
// that its load factor multiplies (buckling), and a state that stays constant, whose K_d is added to the stiffness
// (the constant preload of buckling, the prestress of normal modes).
//
// Ownership: borrows everything it names, which must outlive it.
struct PreloadState
{
    std::span<const double> displacements; // one value per g-set DOF of the DOF map; empty: no preload
    // The temperatures and element deformations of the subcase, subtracted from the element strains, or null.
    const elements::ElementTemperatures* temperatures = nullptr;
    // The pressures of the subcase that follow the surface, or null: none, or all of them of a fixed direction.
    const FollowerPressures* pressures = nullptr;
    // The rotation of the subcase, or null: none, or centrifugal forces that do not change with the displacements.
    const CentrifugalField* centrifugal = nullptr;
    // The forces that the MPCs and the rigid elements apply to the grid points under the preload, one value per g-set
    // DOF (RigidElimination::computeMpcForces), or empty: none known. A rigid element that carries a force from one of
    // its points to another turns it as it turns (DifferentialStiffnessAssembler, "the rigid elements"); without these
    // forces its differential stiffness is left out.
    std::span<const double> constraintForces{};

    [[nodiscard]] bool isEmpty() const noexcept { return displacements.empty(); }
    // The state as the element families read it. Throws std::invalid_argument when the displacements are not of the
    // g-set size of `dofMap`.
    [[nodiscard]] PreloadOnElements onElements(const DofMap& dofMap) const;
};

} // namespace oos::assembly
