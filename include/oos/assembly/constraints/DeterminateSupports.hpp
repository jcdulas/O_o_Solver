#pragma once

#include "oos/assembly/constraints/MpcEquations.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/elements/core/FormulationModel.hpp"

#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace oos::assembly
{

// The translations held at grid points whose reaction the equilibrium of the body gives from its loads alone
// (docs/mixed-hybrid-formulation-spec.md section 5.6): the supports of an isostatic body, and those of a redundant one
// that no other support can replace (the only support along a direction).
//
// Such a support states the place of its grid point and nothing more: it takes no part of a self-balanced state, in
// which its reaction is zero. An element formulation that reads supports along the edges of its elements would hold
// the edge between two of them, and strain a body that they leave free. So the edges do not read them, and their
// reactions, which are known forces, act along the edges as the forces at the grid points do
// (FormulationModel::spreadReactions).
//
// Which they are. The reactions r of the held components of a body balance its loads P: Rᵀ·r = −Dᵀ·P, with D the six
// rigid motions on its DOFs and R their rows at the held components. Component h is determinate when its row is
// independent of the others: no self-balanced system of reactions names it. With G = RᵀR this is
// R_h·G⁻¹·R_hᵀ = 1 (1 is the largest value that this number, the leverage of a row, takes). The rigid motion
// m_h = G⁻¹·R_hᵀ then moves the body by 1 along h and leaves every other held component at rest, so that the virtual
// work of m_h gives the reaction: r_h = −m_hᵀ·P.
//
// Only a closed body (elements::ModelBodies) whose six rigid motions are held is looked at.
//
// Thread-safety: an immutable value. Ownership: owns its lists (bounded by six supports per body); the DOF map must
// outlive the calls that take it.
class DeterminateSupports
{
public:
    DeterminateSupports() = default;
    // Of the held components `held` (sorted by grid point and component). Empty without a formulation that gives the
    // bodies of the model.
    DeterminateSupports(std::span<const elements::HeldGridComponent> held, const DofMap& dofMap,
                        const elements::FormulationModel& model);

    // The determinate translations, g-set DOFs in increasing order.
    [[nodiscard]] std::span<const base::DofIndex> dofs() const noexcept { return m_dofs; }
    [[nodiscard]] bool contains(base::DofIndex dof) const noexcept;
    // Whether the reaction of one of them acts along an edge or over a face.
    [[nodiscard]] bool hasSpreadReactions() const noexcept { return !m_spread.empty(); }

    // The loads that make the reactions of the case of loads `loadsG` (g set) act along the edges: for each such
    // support, its reaction spread, less the same force at its grid point. Each has no resultant, so that the reaction
    // reported at the grid point is the whole one. `pointLoadsG`: the part of `loadsG` that acts at grid points alone
    // (LoadVectorBuilder::addPointLoads; empty: none); what it gives at the held component itself goes to the support
    // directly and is not spread.
    [[nodiscard]] std::vector<std::pair<base::DofIndex, double>> reactionLoads(std::span<const double> loadsG,
                                                                               std::span<const double> pointLoadsG,
                                                                               const DofMap& dofMap) const;

private:
    struct SpreadReaction
    {
        base::DofIndex dof = 0;
        std::int32_t body = 0;
        // The rigid motion m_h, u(x) = translation + rotation × x in the basic system.
        base::Vec3 translation{};
        base::Vec3 rotation{};
        std::vector<ConstraintTerm> loads; // of a unit force
    };
    std::vector<base::DofIndex> m_dofs;
    std::vector<SpreadReaction> m_spread;
    std::vector<std::int32_t> m_bodyOfGrid; // with spread reactions only
};

} // namespace oos::assembly
