#pragma once

#include "oos/assembly/constraints/FormulationConstraints.hpp"
#include "oos/assembly/constraints/FormulationRelations.hpp"
#include "oos/assembly/constraints/GlueConstraints.hpp"
#include "oos/assembly/constraints/RigidElimination.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/design/sensitivity/AffectedElements.hpp"
#include "oos/design/sensitivity/FieldPerturbation.hpp"
#include "oos/elements/core/FormulationModel.hpp"
#include "oos/solutions/sol101/StaticSubcases.hpp"

#include <array>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace oos::design::detail
{

// What a designed quantity changes in the relations of a constraint set, u_m = Σ c_mj(v)·u_j, by differences over the
// four sides of its perturbation:
// - a shape, in those of an element formulation (MixedHybridFormulation: its ties and observer relations, functions of
//   the positions; docs/mixed-hybrid-formulation-spec.md section 5.15), each side's formulation model giving the rows;
// - a field that moves the middle surface of a glued shell off its grid points (its offset, a ply of a laminate whose
//   bottomOffset is given), in those of the glued contact: the tie holds the middle surface (GlueConstraints).

// The formulation model of each side of `perturbation` (one per snapshot, shared by the batches of its set). Throws
// std::logic_error when a side has none (the design point has one: a bug).
[[nodiscard]] std::array<const elements::FormulationModel*, FIELD_SIDE_COUNT> sideFormulationModels(
    const FieldPerturbation& perturbation);

// Whether a field moves the middle surface of one of the shells `elements` relative to its grid points: from the plus
// side of its perturbation to the minus one, another offset of the element or of its laminate.
[[nodiscard]] bool movesMiddleSurface(const FieldPerturbation& perturbation, const std::vector<ElementRef>& elements);

// The glued contact of a constraint set on the four sides of a perturbation: the tied grid points, edges and faces are
// those of the design point.
struct GlueSides
{
    std::array<std::unique_ptr<assembly::GlueConstraints>, FIELD_SIDE_COUNT> sides;
};

// The glued contact of the constraint set of `subcase` on the sides of `perturbation`, on the DOFs `dofMap` of the
// design point `point`; nothing when the subcase has none or the field moves none of its ties. `models`:
// sideFormulationModels, null without an element formulation. Throws OptimisationError when a side ties other grid
// points than the design point (a point at the very tolerance of the tie).
[[nodiscard]] std::optional<GlueSides> glueSidesOf(
    const input::ModelSnapshot& point, const assembly::DofMap& dofMap, const solutions::StaticSubcase& subcase,
    const FieldPerturbation& perturbation,
    const std::array<const elements::FormulationModel*, FIELD_SIDE_COUNT>& models, base::MemoryBudget& budget);

// The relations of one constraint set that a quantity moves, on the sides of its perturbation.
//
// Thread-safety: immutable once built. Ownership: borrows the elimination, the formulation's constraints and the
// perturbation, which must outlive it; owns the rows of the sides.
class MovingRelations
{
public:
    // `formulation`: the constraints of the element formulation in `gm` (null: none), taken on `models`; `glue`: the
    // glued contact on the sides (null: the quantity does not move it). Throws OptimisationError when `gm` lacks a row
    // of the glue (eliminated inside a unit of the condensed solution).
    MovingRelations(const assembly::RigidElimination& gm, const assembly::FormulationConstraints* formulation,
                    const std::array<const elements::FormulationModel*, FIELD_SIDE_COUNT>& models,
                    const GlueSides* glue, const FieldPerturbation& perturbation);

    // Whether no relation of the set moves.
    [[nodiscard]] bool empty() const noexcept { return m_rows.empty(); }

    // The derivative of a g-set vector `values` that satisfies the relations of `gm` (a solution, a mode shape) with
    // respect to the quantity at fixed independent values: on the dependent DOF m of row i of Gm,
    //     D_m = Σ_j (∂c_mj/∂v)·values_j + Σ_j c_mj·D_j,
    // the first sum over the rows that move (with the growth of the rigid elements that those of the formulation take:
    // FormulationRelations::growthTerms), the second over each row's own terms (RigidElimination::relationTerms: a
    // relation of the model whose independent DOF a formulation row makes dependent follows it), by passes until it
    // holds (one per level of the chains); zero on the other DOFs.
    [[nodiscard]] std::vector<double> dependentDerivative(std::span<const double> values) const;

    // −Σ_m λ_m·∂c_mj/∂v at the DOFs j, with λ the multiplier of each row of Gm: written to `load` (the g set).
    void forceRate(std::span<const double> multipliers, std::span<double> load) const;

private:
    // A row that moves: its row of Gm, and its place among the rows of each side.
    struct Row
    {
        std::size_t gmRow = 0;
        bool isGlue = false;
        std::size_t index = 0; // in the formulation's relations, or in the glue's rows
    };
    [[nodiscard]] std::span<const assembly::ConstraintTerm> termsOf(const Row& row, std::size_t side) const;

    const assembly::RigidElimination* m_gm;
    const assembly::FormulationConstraints* m_formulation;
    const FieldPerturbation* m_perturbation;
    std::vector<assembly::FormulationRelations> m_relations; // one per side, or none
    const GlueSides* m_glue;
    std::vector<Row> m_rows; // bounded by the rows of Gm
};

} // namespace oos::design::detail
