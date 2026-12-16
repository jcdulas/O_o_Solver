#pragma once

#include "oos/assembly/assemble/ElementSet.hpp"
#include "oos/assembly/assemble/NonStructuralMassShares.hpp"
#include "oos/assembly/assemble/PreloadState.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/assembly/loads/LoadVectorBuilder.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"
#include "oos/input/tables/ParamTable.hpp"
#include "oos/solutions/sol101/StaticSubcases.hpp"

#include <memory>
#include <optional>
#include <string>
#include <string_view>

namespace oos::solutions
{

// The model parameter that says whether the loads of a preload change with the displacements in its differential
// stiffness: "Yes", the default, adds the load stiffness of the normal pressures (ShellPressureLoad, FacePressureLoad
// without a direction: they follow the surface, ElementFamily::computeFollowerStiffness) and of the centrifugal forces
// (RotationalForceLoad: they grow with the distance to the axis, ElementFamily::computeCentrifugalStiffness); "No"
// keeps every load as it is on the structure at rest.
inline constexpr std::string_view FOLLOWER_STIFFNESS_PARAMETER = "FollowerStiffness";
[[nodiscard]] bool hasFollowerStiffness(const input::ModelSnapshot& snapshot);
// The problem of a value that is not Yes or No, or nothing.
[[nodiscard]] std::optional<std::string> followerStiffnessProblem(const input::ModelSnapshot& snapshot);

// The loads of a static subcase that change with the displacements when it is a preload: its pressures that follow
// the surface and its rotation. An information to `sink` says which, and another one the loads whose change is left
// out (a pressure on grid points). Ownership: owns the pressures (the corners of their faces borrowed from the load
// tables of the snapshot) and the rotation.
class FollowerLoads
{
public:
    // None.
    FollowerLoads() = default;
    // `set` and `dofMap`: those the preload was solved on; `params`: PARAMs of the model (null: none).
    FollowerLoads(const input::ModelSnapshot& snapshot, const assembly::ElementSet& set, const assembly::DofMap& dofMap,
                  const input::ParamTable* params, const StaticSubcase& subcase, base::MemoryBudget& budget,
                  base::DiagnosticSink& sink);

    [[nodiscard]] bool isEmpty() const noexcept { return m_pressures.empty() && !m_centrifugal; }
    // Per batch of the set, increasing rows; null without one.
    [[nodiscard]] const assembly::FollowerPressures* pressures() const noexcept
    {
        return m_pressures.empty() ? nullptr : &m_pressures;
    }
    [[nodiscard]] const assembly::CentrifugalField* centrifugal() const noexcept
    {
        return m_centrifugal ? &*m_centrifugal : nullptr;
    }

private:
    void readPressures(const StaticSubcase& subcase, const assembly::LoadVectorBuilder& loads,
                       base::DiagnosticSink& sink);
    void readRotation(const assembly::ElementSet& set, const input::ParamTable* params, const StaticSubcase& subcase,
                      const assembly::LoadVectorBuilder& loads, base::MemoryBudget& budget, base::DiagnosticSink& sink);

    assembly::FollowerPressures m_pressures;                     // per batch; empty without one
    std::unique_ptr<assembly::NonStructuralMassShares> m_shares; // of the rotation
    std::optional<assembly::CentrifugalField> m_centrifugal;     // it borrows m_shares
};

} // namespace oos::solutions
