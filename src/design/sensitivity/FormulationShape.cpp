#include "FormulationShape.hpp"

#include "oos/assembly/constraints/FastenerConstraints.hpp"
#include "oos/assembly/constraints/MpcEquations.hpp"
#include "oos/assembly/constraints/SpcSet.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/OptimisationError.hpp"
#include "oos/elements/shells/ShellSection.hpp"
#include "oos/input/tables/PiercingFootprint.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace oos::design::detail
{

namespace
{

// The derivative of the offset of a shell with respect to a field (a length by a length: 1 for the offset of the
// element, 1/2 for a ply) under which it is the rounding of the differences: a blank bottomOffset follows the plies.
constexpr double ROUNDED_OFFSET_RATE = 1.0e-6;

// Whether two glues that tie the same DOFs tie them by the same terms, to the bit.
bool haveSameTerms(const assembly::GlueConstraints& a, const assembly::GlueConstraints& b)
{
    const auto areSame = [](std::span<const assembly::ConstraintTerm> x, std::span<const assembly::ConstraintTerm> y)
    {
        return std::equal(x.begin(), x.end(), y.begin(), y.end(),
                          [](const assembly::ConstraintTerm& s, const assembly::ConstraintTerm& t)
                          { return s.dof == t.dof && s.coefficient == t.coefficient; });
    };
    bool isSame = true;
    for (std::size_t i = 0; isSame && i < a.rowCount(); ++i)
        isSame = areSame(a.row(i), b.row(i));
    for (std::size_t i = 0; isSame && i < a.boundaryRowCount(); ++i)
        isSame = areSame(a.boundaryRow(i), b.boundaryRow(i));
    return isSame;
}

} // namespace

std::array<const elements::FormulationModel*, FIELD_SIDE_COUNT> sideFormulationModels(
    const FieldPerturbation& perturbation)
{
    std::array<const elements::FormulationModel*, FIELD_SIDE_COUNT> models{};
    for (std::size_t side = 0; side < FIELD_SIDE_COUNT; ++side)
        for (const assembly::AssemblyBatch& batch : perturbation.set(static_cast<FieldSide>(side)).batches())
            if (batch.view.formulation() != nullptr)
                models[side] = batch.view.formulation();
    if (std::any_of(models.begin(), models.end(), [](const auto* model) { return model == nullptr; }))
        throw std::logic_error("sideFormulationModels: a side of a shape perturbation without the element formulation "
                               "of the design point (a bug of O_o_Solver: report it)");
    return models;
}

bool movesMiddleSurface(const FieldPerturbation& perturbation, const std::vector<ElementRef>& elements)
{
    // The distance from the reference surface of a shell to its middle surface (0 for another element), as the glued
    // contact takes it.
    const auto middleOf = [&](FieldSide side, const ElementRef& element)
    {
        const elements::ElementBatchView& view = perturbation.set(side).batches()[element.batch].view;
        const auto& cards = input::PIERCED_SHELL_CARDS;
        if (std::find(cards.begin(), cards.end(), view.card()) == cards.end())
            return 0.0;
        const elements::Resolution<elements::ShellSection> section =
            elements::resolveShellSection(view, elements::ShellSectionColumns(view), element.row);
        const double middle = section ? section.required().middleOffset() : 0.0;
        return view.columns().validity("offset").isValid(element.row)
                   ? middle + view.columns().values<double>(
                                  "offset", base::NullPolicy::Allow)[static_cast<std::size_t>(element.row)]
                   : middle;
    };
    return std::any_of(elements.begin(), elements.end(),
                       [&](const ElementRef& element)
                       {
                           const double rate = perturbation.derivative(
                               middleOf(FieldSide::Plus, element), middleOf(FieldSide::Minus, element),
                               middleOf(FieldSide::HalfPlus, element), middleOf(FieldSide::HalfMinus, element));
                           return std::fabs(rate) > ROUNDED_OFFSET_RATE;
                       });
}

std::optional<GlueSides> glueSidesOf(const input::ModelSnapshot& point, const assembly::DofMap& dofMap,
                                     const solutions::StaticSubcase& subcase, const FieldPerturbation& perturbation,
                                     const std::array<const elements::FormulationModel*, FIELD_SIDE_COUNT>& models,
                                     base::MemoryBudget& budget)
{
    if (!subcase.contact)
        return std::nullopt;
    // The other constraints of the set, which the glue leaves out: a field changes none of them.
    base::DiagnosticSink reported; // the analysis reported the problems of the model
    const input::ConstraintTable* constraints = point.hasTable(input::TableRole::Spc) ? &point.constraints() : nullptr;
    const input::RigidTable* rigidElements =
        point.hasTable(input::TableRole::RigidElements) ? &point.rigidElements() : nullptr;
    const input::FastenerPiercingTable* piercings =
        point.hasTable(input::TableRole::FastenerPiercings) ? &point.fastenerPiercings() : nullptr;
    const assembly::MpcEquations mpc(constraints, dofMap, subcase.mpc, budget, reported);
    const assembly::FastenerConstraints fasteners(piercings, dofMap, budget, reported, dofMap.formulation());
    const assembly::SpcSet spc = assembly::withFormulationSupports(
        assembly::SpcSet(constraints, point.findLoads(), dofMap, subcase.spc, subcase.load, budget, reported), dofMap,
        dofMap.formulation(), dofMap.layoutKind(), budget, reported);
    const auto glueOn = [&](const input::ModelSnapshot& snapshot, const elements::FormulationModel* model)
    {
        const assembly::GlueContext context{rigidElements, &mpc, &fasteners, spc.sbDofs(), spc.sgDofs(), model};
        return std::make_unique<assembly::GlueConstraints>(snapshot, subcase.contact, subcase.label, dofMap, context,
                                                           budget, reported);
    };
    const std::unique_ptr<assembly::GlueConstraints> base = glueOn(point, dofMap.formulation());
    if (base->rowCount() == 0 && base->boundaryRowCount() == 0)
        return std::nullopt;
    const auto tiesTheSame = [&](const assembly::GlueConstraints& other)
    {
        bool isSame = other.rowCount() == base->rowCount() && other.boundaryRowCount() == base->boundaryRowCount();
        for (std::size_t i = 0; isSame && i < base->rowCount(); ++i)
            isSame = other.dependentDof(i) == base->dependentDof(i);
        for (std::size_t i = 0; isSame && i < base->boundaryRowCount(); ++i)
            isSame = other.boundaryDependentDof(i) == base->boundaryDependentDof(i);
        return isSame;
    };
    GlueSides result;
    for (std::size_t side = 0; side < FIELD_SIDE_COUNT; ++side)
    {
        result.sides[side] = glueOn(*perturbation.snapshot(static_cast<FieldSide>(side)), models[side]);
        if (!tiesTheSame(*result.sides[side]))
            throw base::OptimisationError(base::concatenate(
                {"the sensitivities of a field that moves the middle surface of a glued shell off its grid points "
                 "(subcase ",
                 std::to_string(subcase.label),
                 "): expected the same grid points tied when the field changes a little, found others: a grid point is "
                 "at the very position tolerance of the glued contact; give a larger tolerance in the ContactTable"}));
    }
    if (haveSameTerms(*result.sides[static_cast<std::size_t>(FieldSide::Plus)],
                      *result.sides[static_cast<std::size_t>(FieldSide::Minus)]))
        return std::nullopt;
    return result;
}

MovingRelations::MovingRelations(const assembly::RigidElimination& gm,
                                 const assembly::FormulationConstraints* formulation,
                                 const std::array<const elements::FormulationModel*, FIELD_SIDE_COUNT>& models,
                                 const GlueSides* glue, const FieldPerturbation& perturbation)
    : m_gm(&gm), m_formulation(formulation), m_perturbation(&perturbation), m_glue(glue)
{
    base::DiagnosticSink reported; // the analysis reported the problems of the relations
    if (formulation != nullptr && !formulation->relations().empty())
    {
        for (std::size_t side = 0; side < FIELD_SIDE_COUNT; ++side)
            m_relations.push_back(
                glue != nullptr ? formulation->withGlue(gm, *glue->sides[side]).relationsOn(*models[side], reported)
                                : formulation->relationsOn(*models[side], reported));
        const assembly::FormulationRelations& base = formulation->relations();
        for (std::size_t k = 0; k < base.rowCount(); ++k)
            if (const std::optional<std::size_t> row = gm.findRow(base.dependentDof(k)))
                m_rows.push_back({*row, false, k});
    }
    if (glue == nullptr)
        return;
    const assembly::GlueConstraints& first = *glue->sides.front();
    for (std::size_t i = 0; i < first.rowCount(); ++i)
    {
        const std::optional<std::size_t> row = gm.findRow(first.dependentDof(i));
        if (!row)
            throw base::OptimisationError(
                "the sensitivities of a field that moves the middle surface of a glued shell off its grid points: a "
                "tie of the glued contact is eliminated inside a unit of the condensed solution, where its derivative "
                "is unavailable; solve without condensation");
        m_rows.push_back({*row, true, i});
    }
}

std::span<const assembly::ConstraintTerm> MovingRelations::termsOf(const Row& row, std::size_t side) const
{
    return row.isGlue ? m_glue->sides[side]->row(row.index) : m_relations[side].row(row.index);
}

std::vector<double> MovingRelations::dependentDerivative(std::span<const double> values) const
{
    // ∂(Σ c_mj·values_j)/∂v of each row that moves, on its row of Gm.
    const assembly::RigidElimination& gm = *m_gm;
    std::vector<double> source(gm.rowCount(), 0.0);
    for (const Row& row : m_rows)
    {
        std::array<double, FIELD_SIDE_COUNT> sums{};
        for (std::size_t side = 0; side < FIELD_SIDE_COUNT; ++side)
        {
            for (const assembly::ConstraintTerm& term : termsOf(row, side))
                sums[side] += term.coefficient * values[static_cast<std::size_t>(term.dof)];
            if (row.isGlue)
                continue;
            for (const assembly::ConstraintTerm& term : m_relations[side].growthTerms(row.index))
                sums[side] += term.coefficient * m_formulation->growthAt(term.dof, values);
        }
        source[row.gmRow] = m_perturbation->derivative(sums[0], sums[1], sums[2], sums[3]);
    }
    std::vector<double> derivative(values.size(), 0.0);
    for (std::size_t pass = 0; pass <= gm.rowCount(); ++pass)
    {
        bool isChanged = false;
        for (std::size_t i = 0; i < gm.rowCount(); ++i)
        {
            double value = source[i];
            for (const assembly::ConstraintTerm& term : gm.relationTerms(i))
                value += term.coefficient * derivative[static_cast<std::size_t>(term.dof)];
            const auto m = static_cast<std::size_t>(gm.mDofs()[i]);
            isChanged = isChanged || value != derivative[m];
            derivative[m] = value;
        }
        if (!isChanged)
            break;
    }
    return derivative;
}

void MovingRelations::forceRate(std::span<const double> multipliers, std::span<double> load) const
{
    std::array<std::vector<double>, FIELD_SIDE_COUNT> forces;
    for (std::size_t side = 0; side < FIELD_SIDE_COUNT; ++side)
    {
        forces[side].assign(load.size(), 0.0);
        for (const Row& row : m_rows)
            for (const assembly::ConstraintTerm& term : termsOf(row, side))
                forces[side][static_cast<std::size_t>(term.dof)] -= multipliers[row.gmRow] * term.coefficient;
    }
    m_perturbation->derivatives(forces[0], forces[1], forces[2], forces[3], load);
}

} // namespace oos::design::detail
