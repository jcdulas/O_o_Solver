#include "oos/assembly/constraints/FormulationConstraints.hpp"

#include "oos/assembly/constraints/GlueConstraints.hpp"
#include "oos/assembly/dofs/EntityForceCarry.hpp"
#include "oos/base/errors/ErrorMessage.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>

namespace oos::assembly
{

namespace
{

// The concentrated load cards of loadsTable: each acts on the components of one grid point.
constexpr std::array<std::string_view, 6> CONCENTRATED_LOAD_CARDS{"PointForceLoad",           "PointForceLoadAlongLine",
                                                                  "PointForceLoadNormal",     "PointMomentLoad",
                                                                  "PointMomentLoadAlongLine", "PointMomentLoadNormal"};

// The enforced value of a held DOF (0 when it has none).
double enforcedValueOf(const SpcSet& spc, base::DofIndex dof)
{
    const std::span<const EnforcedDisplacement> values = spc.enforcedDisplacements();
    const auto found =
        std::lower_bound(values.begin(), values.end(), dof,
                         [](const EnforcedDisplacement& value, base::DofIndex key) { return value.dof < key; });
    return found != values.end() && found->dof == dof ? found->value : 0.0;
}

bool isHeld(const SpcSet& spc, base::DofIndex dof)
{
    return std::binary_search(spc.sbDofs().begin(), spc.sbDofs().end(), dof) ||
           std::binary_search(spc.sgDofs().begin(), spc.sgDofs().end(), dof);
}

// Whether `dof` is a support the formulation derived from the supports of the set (withFormulationSupports).
bool isDerived(const SpcSet& spc, base::DofIndex dof)
{
    const std::span<const DerivedSupportDof> derived = spc.derivedSupports();
    const auto found = std::lower_bound(derived.begin(), derived.end(), dof,
                                        [](const DerivedSupportDof& support, base::DofIndex key)
                                        { return support.dof < key; });
    return found != derived.end() && found->dof == dof;
}

bool isBefore(const elements::HeldGridComponent& a, const elements::HeldGridComponent& b)
{
    return a.gridRow != b.gridRow ? a.gridRow < b.gridRow : a.component < b.component;
}

elements::ElementDof elementDofOf(const DofLabel& label)
{
    if (label.kind == input::PointKind::Grid)
        return elements::ElementDof::grid(label.row, static_cast<int>(label.component));
    if (label.kind == input::PointKind::Scalar)
        return elements::ElementDof::scalar(label.row);
    return elements::ElementDof::entity(label.row, static_cast<int>(label.component));
}

// A tied row is written on an unknown whose coefficient is at least this times the largest of the row.
constexpr double PIVOT_RATIO = 1.0e-3;
// An axis lies in the plane of the shells of a grid point when its part along their normal is below this.
constexpr double IN_PLANE = 1.0e-8;

// The directions (in the CD system of a grid point of shells) about which a support of the rotation components
// `held` holds the mean rotation of the shells, `normal` their common normal there when they have one: the axes held
// that lie in the plane of the shells. The rotation about the normal is not held: it is the rotation of the membrane
// field in its plane, which the same support leaves free on a shell without drilling stiffness (a support of the
// rotation about the normal at every grid point of a plate, written to remove that singularity, must not stiffen
// it). Each held axis is a direction at a fold, where every rotation bends a shell, and at a grid point that holds
// its rotations alone (`isAlone`: no grid point joined to it by an edge holds a rotation), the clamp that holds a
// free body at one point.
std::vector<std::array<double, 3>> heldRotationDirections(const std::array<bool, 3>& held,
                                                          const std::optional<base::Vec3>& normal, bool isAlone)
{
    std::vector<std::array<double, 3>> directions;
    const auto axis = [](std::size_t s)
    {
        std::array<double, 3> e{};
        e[s] = 1.0;
        return e;
    };
    const auto count = static_cast<int>(held[0]) + static_cast<int>(held[1]) + static_cast<int>(held[2]);
    if (count == 0)
        return directions;
    if (!normal || isAlone)
    {
        for (std::size_t s = 0; s < 3; ++s)
            if (held[s])
                directions.push_back(axis(s));
        return directions;
    }
    const base::Vec3& n = *normal;
    if (count == 1)
    {
        const std::size_t s = held[0] ? 0 : (held[1] ? 1 : 2);
        if (std::fabs(n[s]) <= IN_PLANE)
            directions.push_back(axis(s));
        return directions;
    }
    if (count == 2)
    {
        // The held axes span the plane normal to the free axis f; it meets the plane of the shells along e_f × n.
        const std::size_t f = !held[0] ? 0 : (!held[1] ? 1 : 2);
        const std::size_t a = (f + 1) % 3;
        const std::size_t b = (f + 2) % 3;
        std::array<double, 3> d{};
        d[a] = -n[b]; // (e_f × n)_a = −n_b, (e_f × n)_b = n_a for (f, a, b) cyclic
        d[b] = n[a];
        const double length = std::hypot(d[a], d[b]);
        if (length <= IN_PLANE)
        {
            directions.push_back(axis(a)); // the held plane is the plane of the shells
            directions.push_back(axis(b));
            return directions;
        }
        d[a] /= length;
        d[b] /= length;
        directions.push_back(d);
        return directions;
    }
    // The three axes held: the two rotations about axes of the plane of the shells, t1 the CD axis farthest from the
    // normal projected on that plane, t2 = n × t1.
    std::size_t s0 = 0;
    for (std::size_t s = 1; s < 3; ++s)
        if (std::fabs(n[s]) < std::fabs(n[s0]))
            s0 = s;
    std::array<double, 3> t1 = axis(s0);
    for (std::size_t s = 0; s < 3; ++s)
        t1[s] -= n[s0] * n[s];
    const double length = std::sqrt(t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]);
    for (double& value : t1)
        value /= length;
    directions.push_back(t1);
    directions.push_back({n[1] * t1[2] - n[2] * t1[1], n[2] * t1[0] - n[0] * t1[2], n[0] * t1[1] - n[1] * t1[0]});
    return directions;
}

// A direction is in the span of others when its part out of them is below this fraction of its length: the axes the
// edges take come from the geometry of the shells at the grid point, to the round-off of the surface read.
constexpr double TAKEN_RATIO = 1.0e-3;

// What holds the rotation of a grid point of shells (CD system, orthonormal): `basis` the axes the edges take, then
// the directions tied to the mean rotation of the shells, `tied` the latter.
struct HeldRotationAxes
{
    std::vector<std::array<double, 3>> basis;
    std::vector<std::array<double, 3>> tied;
};

// The directions about which the rotation held at a grid point is tied: the part of `candidates`
// (heldRotationDirections, orthonormal: the directions of the held span that the ties may hold) out of the span of
// the axes the edges take there (FormulationModel::takenRotationAxes), these brought into the span of the candidates
// first. An axis's part out of it is nothing a tie would hold: the tangent of a curved edge leaves the plane of the
// common normal by the kink of the surface read there, and that part would tie a direction near the normal. By
// direction, not by component: an edge oblique to the axes of the CD system reads every component of a rotation
// held about it, and leaves the others to the grid point.
HeldRotationAxes heldRotationAxes(std::span<const base::Vec3> taken, std::span<const std::array<double, 3>> candidates)
{
    HeldRotationAxes axes;
    // Gram-Schmidt: v joins the basis when its part out of it is longer than TAKEN_RATIO times `length`.
    const auto joins = [&](std::array<double, 3> v, double length)
    {
        for (const std::array<double, 3>& b : axes.basis)
        {
            const double along = v[0] * b[0] + v[1] * b[1] + v[2] * b[2];
            for (std::size_t s = 0; s < 3; ++s)
                v[s] -= along * b[s];
        }
        const double rest = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        if (rest <= TAKEN_RATIO * length)
            return false;
        for (double& value : v)
            value /= rest;
        axes.basis.push_back(v);
        return true;
    };
    for (const base::Vec3& axis : taken)
    {
        std::array<double, 3> inSpan{};
        for (const std::array<double, 3>& c : candidates)
        {
            const double along = axis[0] * c[0] + axis[1] * c[1] + axis[2] * c[2];
            for (std::size_t s = 0; s < 3; ++s)
                inSpan[s] += along * c[s];
        }
        joins(inSpan, std::sqrt(base::dot(axis, axis)));
    }
    for (const std::array<double, 3>& candidate : candidates)
        if (joins(candidate, 1.0))
            axes.tied.push_back(axes.basis.back());
    return axes;
}

} // namespace

std::vector<elements::HeldGridComponent> heldGridComponentsOf(const SpcSet& spc, const DofMap& dofMap)
{
    std::vector<elements::HeldGridComponent> held; // bounded by the s set
    const auto add = [&](std::span<const base::DofIndex> dofs)
    {
        for (const base::DofIndex dof : dofs)
        {
            const DofLabel label = dofMap.labelOf(dof);
            if (label.kind == input::PointKind::Grid)
                held.push_back({label.row, static_cast<int>(label.component), enforcedValueOf(spc, dof), false,
                                spc.determinateSupports().contains(dof)});
        }
    };
    add(spc.sgDofs());
    add(spc.sbDofs());
    // A component in both sets is held once (by sg, with sb's value: an SPC value on a permanent constraint is 0).
    std::sort(held.begin(), held.end(), isBefore);
    held.erase(std::unique(held.begin(), held.end(),
                           [](const elements::HeldGridComponent& a, const elements::HeldGridComponent& b)
                           { return a.gridRow == b.gridRow && a.component == b.component; }),
               held.end());
    return held;
}

SpcSet withFormulationSupports(const SpcSet& spc, const DofMap& dofMap, const elements::FormulationModel* model,
                               elements::EntityLayout::Kind kind, base::MemoryBudget& budget,
                               base::DiagnosticSink& sink, SupportReading reading)
{
    if (model == nullptr)
        return spc;
    std::vector<elements::HeldGridComponent> held = heldGridComponentsOf(spc, dofMap);
    DeterminateSupports determinate;
    if (reading == SupportReading::PointsWhenDeterminate)
        determinate = DeterminateSupports(held, dofMap, *model);
    for (elements::HeldGridComponent& component : held)
        component.isAtPointOnly = determinate.contains(dofMap.gridDof(component.gridRow, component.component));
    std::vector<elements::DerivedSupport> supports;
    model->deriveSupports(kind, held, supports, sink);
    std::vector<DerivedSupportDof> derived; // bounded by the entity DOFs of the held edges and faces
    derived.reserve(supports.size());
    // The reactions are carried to the grid points as every force on an entity DOF is.
    const EntityForceCarry carry(dofMap);
    for (const elements::DerivedSupport& support : supports)
    {
        DerivedSupportDof dof{dofMap.dofOf(support.dof), support.value, {}, {}};
        dof.reactionTo = carry.termsOf(dof.dof);
        for (const elements::FormulationRelationTerm& term : support.carriedTo)
            if (term.coefficient != 0.0)
                dof.carriedTo.push_back({dofMap.dofOf(term.dof), term.coefficient});
        derived.push_back(std::move(dof));
    }
    std::sort(derived.begin(), derived.end(),
              [](const DerivedSupportDof& a, const DerivedSupportDof& b) { return a.dof < b.dof; });
    derived.erase(std::unique(derived.begin(), derived.end(),
                              [](const DerivedSupportDof& a, const DerivedSupportDof& b) { return a.dof == b.dof; }),
                  derived.end());
    return spc.withDerivedSupports(std::move(derived), std::move(determinate), budget);
}

void UsedElsewhere::markConcentratedLoads(const input::ModelSnapshot& snapshot, const DofMap& dofMap)
{
    const input::LoadTable* loads = snapshot.findLoads();
    if (loads == nullptr)
        return;
    const base::ContractReader& table = loads->loads();
    const base::DictionaryView cards = loads->loadCards();
    const std::span<const std::int32_t> targets = table.values<std::int32_t>("targetId", base::NullPolicy::Allow);
    const base::ValidityView validTargets = table.validity("targetId");
    for (std::int64_t row = 0; row < loads->loadRowCount(); ++row)
    {
        const std::string_view card = cards[row];
        if (std::find(CONCENTRATED_LOAD_CARDS.begin(), CONCENTRATED_LOAD_CARDS.end(), card) ==
                CONCENTRATED_LOAD_CARDS.end() ||
            !validTargets.isValid(row))
            continue;
        const std::optional<std::int32_t> grid = dofMap.points().findGrid(targets[static_cast<std::size_t>(row)]);
        if (!grid)
            continue;
        if (loaded.size() != flags.size())
            loaded.assign(flags.size(), 0);
        const int first = card.starts_with("PointMomentLoad") ? 4 : 1;
        for (int component = first; component < first + 3; ++component)
        {
            const auto dof = static_cast<std::size_t>(dofMap.gridDof(*grid, component));
            flags[dof] = 1;
            loaded[dof] = 1;
        }
    }
}

void UsedElsewhere::markStiffened(std::span<const std::uint8_t> stiffenedComponents, const DofMap& dofMap)
{
    for (std::int32_t node = 0; node < dofMap.gridCount(); ++node)
    {
        const std::uint8_t bits = stiffenedComponents[static_cast<std::size_t>(node)];
        for (int c = 0; c < 6; ++c)
            if ((bits & (1U << static_cast<unsigned>(c))) != 0)
                flags[static_cast<std::size_t>(dofMap.gridDof(node, c + 1))] = 1;
    }
}

void UsedElsewhere::markIndependentTerms(const RigidElimination& gm)
{
    for (std::size_t i = 0; i < gm.rowCount(); ++i)
        for (const ConstraintTerm& term : gm.relationTerms(i))
            flags[static_cast<std::size_t>(term.dof)] = 1;
}

FormulationConstraints::FormulationConstraints(const elements::FormulationModel& model,
                                               elements::EntityLayout::Kind kind, const DofMap& dofMap,
                                               const SpcSet& spc, const UsedElsewhere& usedElsewhere,
                                               const RigidElimination& userRelations, base::DiagnosticSink& sink,
                                               const GlueConstraints* glue)
    : m_model(&model), m_kind(kind), m_dofMap(&dofMap), m_relations(dofMap), m_held(heldGridComponentsOf(spc, dofMap))
{
    // The unknowns of the edges and faces between grid points a glued contact ties (increasing): each of these grid
    // points follows its own point of a face, so such an edge or face does not follow them as it follows a support;
    // the glue ties it over its extent, or leaves it to itself.
    const std::span<const base::DofIndex> gluedBoundaryDofs =
        glue != nullptr ? glue->boundaryDofs() : std::span<const base::DofIndex>();
    // The grid components the formulation reads along its edges and faces: those the set holds and those a relation
    // of the model makes dependent (a rigid element, a multipoint constraint).
    m_followed = m_held;
    bool hasDependentGrids = false;
    for (const base::DofIndex dof : userRelations.mDofs())
    {
        const DofLabel label = dofMap.labelOf(dof);
        if (label.kind != input::PointKind::Grid)
            continue;
        m_followed.push_back({label.row, static_cast<int>(label.component), 0.0, true, false});
        hasDependentGrids = true;
    }
    std::sort(m_followed.begin(), m_followed.end(), isBefore);
    // The rows of those relations (resolved on their independent DOFs), which the relations of the formulation take
    // in place of the dependent DOFs they name (addRelation).
    m_userOffsets.push_back(0);
    for (std::size_t i = 0; i < userRelations.rowCount(); ++i)
    {
        if (dofMap.labelOf(userRelations.mDofs()[i]).kind != input::PointKind::Grid)
            continue;
        m_userDofs.push_back(userRelations.mDofs()[i]);
        const std::span<const ConstraintTerm> terms = userRelations.row(i);
        m_userTerms.insert(m_userTerms.end(), terms.begin(), terms.end());
        m_userOffsets.push_back(m_userTerms.size());
    }

    // The ties (section 3.4).
    std::vector<elements::ElementDof> dependents;
    std::vector<std::size_t> offsets{0};
    std::vector<elements::FormulationRelationTerm> terms;
    model.ties(kind, m_followed, dependents, offsets, terms, sink);
    std::vector<FormulationTerm> row; // bounded by one relation
    for (std::size_t i = 0; i < dependents.size(); ++i)
    {
        row.clear();
        for (std::size_t t = offsets[i]; t < offsets[i + 1]; ++t)
            row.push_back({terms[t].dof, terms[t].coefficient});
        addRelation(m_relations, dependents[i], row);
    }
    m_tieCount = m_relations.rowCount();

    // The edges and faces that follow a relation of the model (section 5.6): the entity DOFs that the grid components
    // held or dependent hold together and the supports alone do not, each the image of its grid components by the map
    // that carries the values of a support along the edge. `isCarried`: the grid components an edge or a face reads.
    std::vector<std::uint8_t> isCarried(static_cast<std::size_t>(dofMap.gSetSize()), 0);
    if (hasDependentGrids)
    {
        base::DiagnosticSink quiet; // the notes of the supports are those of withFormulationSupports
        std::vector<elements::DerivedSupport> supports;
        model.deriveSupports(kind, m_followed, supports, quiet);
        std::set<base::DofIndex> taken;
        for (const elements::DerivedSupport& support : supports)
        {
            for (const elements::FormulationRelationTerm& term : support.carriedTo)
                isCarried[static_cast<std::size_t>(dofMap.dofOf(term.dof))] = 1;
            const base::DofIndex dof = dofMap.dofOf(support.dof);
            if (isDerived(spc, dof) || std::binary_search(gluedBoundaryDofs.begin(), gluedBoundaryDofs.end(), dof) ||
                !taken.insert(dof).second)
                continue;
            row.clear();
            for (const elements::FormulationRelationTerm& term : support.carriedTo)
                row.push_back({term.dof, term.coefficient});
            addRelation(m_relations, support.dof, row);
            m_followedDofs.push_back(dof);
        }
    }
    else
    {
        for (const DerivedSupportDof& derived : spc.derivedSupports())
            for (const ConstraintTerm& term : derived.carriedTo)
                isCarried[static_cast<std::size_t>(term.dof)] = 1;
    }

    // The edges and faces a glued contact ties over their extent (section 5.10): each of their unknowns follows
    // the motion of the face under it, by the row of the glue; one a support holds or a relation above determines
    // keeps to that.
    if (glue != nullptr && glue->boundaryRowCount() > 0)
    {
        std::set<base::DofIndex> determined;
        for (std::size_t i = 0; i < m_relations.rowCount(); ++i)
            determined.insert(m_relations.dependentDof(i));
        for (std::size_t i = 0; i < glue->boundaryRowCount(); ++i)
        {
            const base::DofIndex dof = glue->boundaryDependentDof(i);
            if (isDerived(spc, dof) || isHeld(spc, dof) || !determined.insert(dof).second)
                continue;
            const std::span<const ConstraintTerm> glued = glue->boundaryRow(i);
            m_gluedBoundaryDofs.push_back(dof);
            m_gluedBoundaryTerms.insert(m_gluedBoundaryTerms.end(), glued.begin(), glued.end());
            m_gluedBoundaryOffsets.push_back(m_gluedBoundaryTerms.size());
        }
        addGluedBoundaries(m_relations);
    }

    // The determined grid components (section 5.4): read along an edge, tied where no edge reads them, observed, or
    // excluded.
    std::vector<elements::HeldGridComponent> determined;
    model.determinedGridComponents(kind, determined);
    std::set<std::int32_t> loadedZero;
    std::set<std::int32_t> heldZero;
    // Per grid point, its rotation components held, and those dependent that no edge reads.
    struct IsolatedRotations
    {
        std::array<bool, 3> held{};
        std::array<bool, 3> dependent{};
    };
    std::map<std::int32_t, IsolatedRotations> isolated;
    std::vector<elements::FormulationRelationTerm> determinedTerms;
    for (const elements::HeldGridComponent& component : determined)
    {
        const base::DofIndex dof = dofMap.gridDof(component.gridRow, component.component);
        if (std::binary_search(usedElsewhere.undetermined.begin(), usedElsewhere.undetermined.end(), dof))
            continue;
        const bool isHeldBySet = isHeld(spc, dof);
        if (isHeldBySet || userRelations.isDependent(dof))
        {
            const auto s = static_cast<std::size_t>((component.component - 1) % 3);
            // A held rotation is tied below about the directions its edges do not take, whatever components they read.
            if (component.component >= 4 && isHeldBySet)
            {
                isolated[component.gridRow].held[s] = true;
                continue;
            }
            if (isCarried[static_cast<std::size_t>(dof)] != 0)
                continue;
            if (component.component >= 4)
                isolated[component.gridRow].dependent[s] = true;
            else
            {
                TiedRow tied{component.gridRow, 1, {}};
                tied.direction[s] = 1.0;
                m_tiedRows.push_back(tied);
            }
            continue;
        }
        if (usedElsewhere.flags[static_cast<std::size_t>(dof)] == 0)
        {
            m_excluded.push_back(dof);
            continue;
        }
        determinedTerms.clear();
        model.determinedRow(kind, component.gridRow, component.component, determinedTerms);
        if (determinedTerms.empty())
        {
            // A component the formulation holds at zero (the rotation of a grid point of solids alone): a load on it
            // acts on nothing (spec section 7: refused), an element on it acts against a support.
            const bool isLoaded =
                !usedElsewhere.loaded.empty() && usedElsewhere.loaded[static_cast<std::size_t>(dof)] != 0;
            if (isLoaded)
                loadedZero.insert(component.gridRow);
            else
                heldZero.insert(component.gridRow);
        }
        row.clear();
        for (const elements::FormulationRelationTerm& term : determinedTerms)
            row.push_back({term.dof, term.coefficient});
        addRelation(m_relations, elements::ElementDof::grid(component.gridRow, component.component), row);
    }
    m_firstTiedRow = m_relations.rowCount();

    // The rotations held or dependent at a grid point that no edge takes (section 5.6): the mean rotation of the shells
    // there is tied to them. A dependent one in each component no edge reads; a held one about the directions of the
    // plane of the shells in its span that its edges do not take.
    // The grid points joined by an edge of shells to a grid point that holds a rotation.
    std::vector<std::uint8_t> hasHeldNeighbour;
    if (!isolated.empty())
    {
        const auto holdsRotation = [&](std::int32_t gridRow)
        {
            const base::DofIndex first = dofMap.gridDof(gridRow, 4);
            return isHeld(spc, first) || isHeld(spc, first + 1) || isHeld(spc, first + 2);
        };
        hasHeldNeighbour.assign(static_cast<std::size_t>(dofMap.gridCount()), 0);
        std::vector<std::array<std::int32_t, 2>> edges;
        model.shellEdges(edges);
        for (const std::array<std::int32_t, 2>& edge : edges)
        {
            if (holdsRotation(edge[0]))
                hasHeldNeighbour[static_cast<std::size_t>(edge[1])] = 1;
            if (holdsRotation(edge[1]))
                hasHeldNeighbour[static_cast<std::size_t>(edge[0])] = 1;
        }
    }
    // The axes about which the edges take the held rotations of their grid points.
    std::map<std::int32_t, std::vector<base::Vec3>> takenAt;
    if (std::any_of(isolated.begin(), isolated.end(), [](const auto& entry)
                    { return entry.second.held[0] || entry.second.held[1] || entry.second.held[2]; }))
    {
        std::vector<elements::GridRotationAxis> axes;
        model.takenRotationAxes(kind, m_followed, axes);
        for (const elements::GridRotationAxis& taken : axes)
            takenAt[taken.gridRow].push_back(taken.axis);
    }
    // The grid points whose held rotation has a value about an axis that neither the edges nor the tie hold.
    std::vector<std::int32_t> valuesNotHeld;
    for (const auto& [gridRow, rotations] : isolated)
    {
        for (std::size_t s = 0; s < 3; ++s)
            if (rotations.dependent[s])
            {
                TiedRow tied{gridRow, 4, {}};
                tied.direction[s] = 1.0;
                m_tiedRows.push_back(tied);
            }
        if (!rotations.held[0] && !rotations.held[1] && !rotations.held[2])
            continue;
        const bool isAlone = hasHeldNeighbour[static_cast<std::size_t>(gridRow)] == 0;
        const auto taken = takenAt.find(gridRow);
        const HeldRotationAxes axes =
            heldRotationAxes(taken != takenAt.end() ? taken->second : std::vector<base::Vec3>{},
                             heldRotationDirections(rotations.held, model.commonShellNormal(gridRow), isAlone));
        for (const std::array<double, 3>& direction : axes.tied)
            m_tiedRows.push_back({gridRow, 4, direction});
        // the part of the value held out of what the edges and the ties hold
        std::array<double, 3> rest{};
        for (std::size_t s = 0; s < 3; ++s)
            if (rotations.held[s])
                rest[s] = enforcedValueOf(spc, dofMap.gridDof(gridRow, 4 + static_cast<int>(s)));
        const double value = std::sqrt(rest[0] * rest[0] + rest[1] * rest[1] + rest[2] * rest[2]);
        for (const std::array<double, 3>& b : axes.basis)
        {
            const double along = rest[0] * b[0] + rest[1] * b[1] + rest[2] * b[2];
            for (std::size_t s = 0; s < 3; ++s)
                rest[s] -= along * b[s];
        }
        if (value > 0.0 && std::sqrt(rest[0] * rest[0] + rest[1] * rest[1] + rest[2] * rest[2]) > TAKEN_RATIO * value)
            valuesNotHeld.push_back(gridRow);
    }
    if (!valuesNotHeld.empty())
    {
        base::Diagnostic diagnostic;
        diagnostic.severity = base::Severity::Warning;
        diagnostic.code = "support-note";
        diagnostic.card = "Node";
        diagnostic.id = dofMap.gridId(valuesNotHeld.front());
        diagnostic.message = base::concatenate(
            {std::to_string(valuesNotHeld.size()),
             " grid points of shells of the mixed hybrid formulation hold a rotation with a value about an axis out "
             "of the surface of their shells (the first is grid point ",
             std::to_string(dofMap.gridId(valuesNotHeld.front())),
             "): a rotation about the normal of a shell turns its membrane in its plane, which the shells do not "
             "resist, and the support holds the rotation there about the axes of its span that lie in the surface "
             "only"});
        sink.report(std::move(diagnostic));
    }
    // The rows eliminated one after the other: what the supports hold along directions that are no component of an
    // edge or a face (section 5.6), then the tied rotations.
    std::set<std::int32_t> notTransmitted;
    std::set<std::int32_t> notHeld;
    std::vector<ConstraintRow> rows = constraintRowsOn(model);
    m_supportRowCount = rows.size() - m_tiedRows.size();
    m_rowPivots.assign(rows.size(), -1);
    if (!rows.empty())
    {
        // An unknown takes a row when nothing else determines it; a row that reaches grid components the model's
        // relations move (a tied rotation, a row of a dependent grid point) also when no relation written so far reads
        // it: an observer relation reached through those components would close a loop. A row that names no dependent
        // DOF reaches no relation, and closes none whatever reads its unknown: on a coarse mesh every unknown around a
        // held rotation may be read by the observer relations of the grid points beside it (a moment on one of them),
        // and the support would be lost without this second choice.
        std::vector<std::uint8_t> isFree(static_cast<std::size_t>(dofMap.gSetSize()), 1);
        std::vector<std::uint8_t> isRead(static_cast<std::size_t>(dofMap.gSetSize()), 0);
        std::vector<std::uint8_t> isDependentHere(static_cast<std::size_t>(dofMap.gSetSize()), 0);
        for (const DerivedSupportDof& derived : spc.derivedSupports())
            isFree[static_cast<std::size_t>(derived.dof)] = 0;
        for (std::size_t i = 0; i < m_relations.rowCount(); ++i)
        {
            isFree[static_cast<std::size_t>(m_relations.dependentDof(i))] = 0;
            isDependentHere[static_cast<std::size_t>(m_relations.dependentDof(i))] = 1;
            for (const ConstraintTerm& term : m_relations.row(i))
                isRead[static_cast<std::size_t>(term.dof)] = 1;
        }
        const PivotChoice choosePivot = [&](const ConstraintRow& row, std::size_t index)
        {
            double largest = 0.0;
            double best = 0.0;
            double bestRead = 0.0;
            base::DofIndex pivot = -1;
            base::DofIndex pivotRead = -1;
            bool reachesRelation = false;
            for (const auto& [dof, coefficient] : row.coefficients)
            {
                if (isGrowthKey(dof))
                    continue;
                const auto d = static_cast<std::size_t>(dof);
                reachesRelation = reachesRelation || isDependentHere[d] != 0;
                if (dofMap.labelOf(dof).kind != input::PointKind::Entity)
                    continue;
                largest = std::max(largest, std::fabs(coefficient));
                if (isFree[d] == 0)
                    continue;
                const bool isUnread = !row.chains || isRead[d] == 0;
                double& found = isUnread ? best : bestRead;
                if (std::fabs(coefficient) > found)
                {
                    found = std::fabs(coefficient);
                    (isUnread ? pivot : pivotRead) = dof;
                }
            }
            if ((pivot < 0 || best < PIVOT_RATIO * largest) && !reachesRelation && bestRead > best)
            {
                best = bestRead;
                pivot = pivotRead;
            }
            if (pivot < 0 || best < PIVOT_RATIO * largest)
            {
                if (index < m_supportRowCount)
                    return base::DofIndex{-1};
                // The rotation of shells that a relation moves, or a support holds, and no unknown of the shells can
                // follow.
                const TiedRow& tied = m_tiedRows[index - m_supportRowCount];
                const base::DofIndex first = dofMap.gridDof(tied.gridRow, tied.firstComponent);
                if (largest > 0.0 && tied.firstComponent == 4)
                {
                    const bool isMoved = userRelations.isDependent(first) || userRelations.isDependent(first + 1) ||
                                         userRelations.isDependent(first + 2);
                    (isMoved ? notTransmitted : notHeld).insert(tied.gridRow);
                }
                return base::DofIndex{-1};
            }
            isFree[static_cast<std::size_t>(pivot)] = 0;
            isDependentHere[static_cast<std::size_t>(pivot)] = 1;
            return pivot;
        };
        eliminateRows(rows, m_rowPivots, m_relations, &choosePivot);
    }
    for (const std::int32_t gridRow : notTransmitted)
    {
        base::Diagnostic diagnostic;
        diagnostic.severity = base::Severity::Warning;
        diagnostic.code = "rotation-not-transmitted";
        diagnostic.card = "Node";
        diagnostic.id = dofMap.gridId(gridRow);
        diagnostic.message = base::concatenate(
            {"grid point ", std::to_string(dofMap.gridId(gridRow)),
             " is a grid point of shells of the mixed hybrid formulation whose rotation a relation of the model makes "
             "dependent: the relation moves that rotation, but no unknown of the shells there is free to follow it "
             "(other relations and supports determine them all), so the shells are not tied to it; tie the relation "
             "to the translations of the shells' grid points instead"});
        sink.report(std::move(diagnostic));
    }
    if (!notHeld.empty())
    {
        base::Diagnostic diagnostic;
        diagnostic.severity = base::Severity::Warning;
        diagnostic.code = "rotation-not-held";
        diagnostic.card = "Node";
        diagnostic.id = dofMap.gridId(*notHeld.begin());
        diagnostic.message = base::concatenate(
            {std::to_string(notHeld.size()),
             " grid points of shells of the mixed hybrid formulation hold a rotation that their edges do not take and "
             "that no unknown of the shells there is free to follow (other supports and relations determine them "
             "all): the shells are not tied to it there (the first is grid point ",
             std::to_string(dofMap.gridId(*notHeld.begin())), ")"});
        sink.report(std::move(diagnostic));
    }
    for (const std::int32_t gridRow : loadedZero)
    {
        base::Diagnostic diagnostic;
        diagnostic.code = "load-unsupported";
        diagnostic.card = "Node";
        diagnostic.id = dofMap.gridId(gridRow);
        diagnostic.message = base::concatenate(
            {"expected no moment at grid point ", std::to_string(dofMap.gridId(gridRow)),
             ", a grid point of solids alone in the mixed hybrid formulation: the solids have no rotation there, so "
             "the moment would act on nothing; apply forces at the grid points of the solids instead"});
        sink.report(std::move(diagnostic));
    }
    for (const std::int32_t gridRow : heldZero)
    {
        base::Diagnostic diagnostic;
        diagnostic.severity = base::Severity::Warning;
        diagnostic.code = "rotation-held";
        diagnostic.card = "Node";
        diagnostic.id = dofMap.gridId(gridRow);
        diagnostic.message = base::concatenate(
            {"grid point ", std::to_string(dofMap.gridId(gridRow)),
             " is a grid point of solids alone in the mixed hybrid formulation, which have no rotation there: an "
             "element or a relation that uses its rotation acts against a rotation held at zero"});
        sink.report(std::move(diagnostic));
    }
    std::sort(m_excluded.begin(), m_excluded.end());
}

std::span<const ConstraintTerm> FormulationConstraints::userRowOf(base::DofIndex dof) const noexcept
{
    const auto found = std::lower_bound(m_userDofs.begin(), m_userDofs.end(), dof);
    if (found == m_userDofs.end() || *found != dof)
        return {};
    const auto i = static_cast<std::size_t>(found - m_userDofs.begin());
    return {m_userTerms.data() + m_userOffsets[i], m_userOffsets[i + 1] - m_userOffsets[i]};
}

bool FormulationConstraints::isUserDependent(base::DofIndex dof) const noexcept
{
    return std::binary_search(m_userDofs.begin(), m_userDofs.end(), dof);
}

double FormulationConstraints::growthAt(base::DofIndex dof, std::span<const double> displacementsG) const noexcept
{
    double growth = displacementsG[static_cast<std::size_t>(dof)];
    for (const ConstraintTerm& term : userRowOf(dof))
        growth -= term.coefficient * displacementsG[static_cast<std::size_t>(term.dof)];
    return growth;
}

void FormulationConstraints::substituteUserRows(SparseRow& coefficients) const
{
    // The rows are resolved: one pass replaces every dependent DOF.
    std::vector<std::pair<base::DofIndex, double>> dependents; // bounded by one row
    for (const auto& [dof, coefficient] : coefficients)
        if (!isGrowthKey(dof) && isUserDependent(dof))
            dependents.emplace_back(dof, coefficient);
    for (const auto& [dof, coefficient] : dependents)
    {
        coefficients.erase(dof);
        coefficients[growthKeyOf(dof)] += coefficient;
        for (const ConstraintTerm& term : userRowOf(dof))
            coefficients[term.dof] += coefficient * term.coefficient;
    }
}

void FormulationConstraints::addRelation(FormulationRelations& relations, const elements::ElementDof& dependent,
                                         std::span<const FormulationTerm> row) const
{
    const bool chains = std::any_of(row.begin(), row.end(), [&](const FormulationTerm& term)
                                    { return isUserDependent(m_dofMap->dofOf(term.dof)); });
    if (!chains)
    {
        relations.add(dependent, row);
        return;
    }
    SparseRow coefficients;
    for (const FormulationTerm& term : row)
        coefficients[m_dofMap->dofOf(term.dof)] += term.coefficient;
    substituteUserRows(coefficients);
    std::vector<FormulationTerm> resolved; // bounded by one relation
    std::vector<ConstraintTerm> growth;
    resolved.reserve(coefficients.size());
    for (const auto& [dof, coefficient] : coefficients)
        if (isGrowthKey(dof))
            growth.push_back({dofOfGrowthKey(dof), coefficient});
        else
            resolved.push_back({elementDofOf(m_dofMap->labelOf(dof)), coefficient});
    relations.add(dependent, resolved, growth);
}

std::vector<FormulationConstraints::ConstraintRow> FormulationConstraints::constraintRowsOn(
    const elements::FormulationModel& model) const
{
    std::vector<ConstraintRow> rows; // bounded by the edges of the held directions and the tied rotations
    // What the supports hold along directions that are no component of an edge or a face.
    std::vector<std::vector<elements::FormulationRelationTerm>> supportRows;
    model.supportRows(m_kind, m_followed, supportRows);
    for (const std::vector<elements::FormulationRelationTerm>& terms : supportRows)
    {
        ConstraintRow row;
        for (const elements::FormulationRelationTerm& term : terms)
        {
            const base::DofIndex dof = m_dofMap->dofOf(term.dof);
            row.coefficients[dof] += term.coefficient;
            row.chains = row.chains || isUserDependent(dof);
        }
        substituteUserRows(row.coefficients);
        rows.push_back(std::move(row));
    }
    // The tied rows: Σ_s d_s·(W_s·u − u_g,s) = 0 with W_s the row of the determined component s of the grid point.
    std::vector<elements::FormulationRelationTerm> terms;
    for (const TiedRow& tied : m_tiedRows)
    {
        ConstraintRow row;
        row.chains = true;
        for (int s = 0; s < 3; ++s)
        {
            const double d = tied.direction[static_cast<std::size_t>(s)];
            if (d == 0.0)
                continue;
            terms.clear();
            model.determinedRow(m_kind, tied.gridRow, tied.firstComponent + s, terms);
            for (const elements::FormulationRelationTerm& term : terms)
                row.coefficients[m_dofMap->dofOf(term.dof)] += d * term.coefficient;
            row.coefficients[m_dofMap->gridDof(tied.gridRow, tied.firstComponent + s)] -= d;
        }
        substituteUserRows(row.coefficients);
        rows.push_back(std::move(row));
    }
    return rows;
}

void FormulationConstraints::eliminateRows(std::vector<ConstraintRow>& rows, std::vector<base::DofIndex>& pivots,
                                           FormulationRelations& relations, const PivotChoice* choosePivot) const
{
    // Each row Σ_j a_j·u_j = 0 is written on one unknown p: u_p = −Σ_{j≠p} (a_j / a_p)·u_j. The unknowns of the earlier
    // rows are replaced in it first (an elimination row by row), so that no row names the unknown of another before
    // it. A row without an unknown (pivot −1) is left out.
    std::vector<std::pair<base::DofIndex, SparseRow>> eliminated; // bounded by the rows
    std::vector<FormulationTerm> relation;
    std::vector<ConstraintTerm> growth;
    for (std::size_t index = 0; index < rows.size(); ++index)
    {
        SparseRow& coefficients = rows[index].coefficients;
        for (const auto& [pivot, substitute] : eliminated)
        {
            const auto found = coefficients.find(pivot);
            if (found == coefficients.end())
                continue;
            const double factor = found->second;
            coefficients.erase(found);
            for (const auto& [dof, coefficient] : substitute)
                coefficients[dof] += factor * coefficient;
        }
        if (choosePivot != nullptr)
            pivots[index] = (*choosePivot)(rows[index], index);
        if (pivots[index] < 0)
            continue;
        const auto own = coefficients.find(pivots[index]);
        if (own == coefficients.end() || own->second == 0.0)
            throw std::logic_error("FormulationConstraints::eliminateRows: a row without its unknown (another "
                                   "layout)");
        SparseRow substitute;
        relation.clear();
        growth.clear();
        for (const auto& [dof, coefficient] : coefficients)
        {
            if (dof == pivots[index] || coefficient == 0.0)
                continue;
            substitute[dof] = -coefficient / own->second;
            if (isGrowthKey(dof))
                growth.push_back({dofOfGrowthKey(dof), -coefficient / own->second});
            else
                relation.push_back({elementDofOf(m_dofMap->labelOf(dof)), -coefficient / own->second});
        }
        relations.add(elementDofOf(m_dofMap->labelOf(pivots[index])), relation, growth);
        eliminated.emplace_back(pivots[index], std::move(substitute));
    }
}

void FormulationConstraints::fillExcluded(std::span<double> displacementsG) const
{
    fillExcludedOn(*m_model, displacementsG);
}

FormulationRelations FormulationConstraints::relationsOn(const elements::FormulationModel& model,
                                                         base::DiagnosticSink& sink) const
{
    FormulationRelations relations(*m_dofMap);
    std::vector<elements::ElementDof> dependents;
    std::vector<std::size_t> offsets{0};
    std::vector<elements::FormulationRelationTerm> terms;
    model.ties(m_kind, m_followed, dependents, offsets, terms, sink);
    if (dependents.size() != m_tieCount)
        throw std::logic_error(base::concatenate({"FormulationConstraints::relationsOn: expected ",
                                                  std::to_string(m_tieCount), " ties, found ",
                                                  std::to_string(dependents.size()), " (another layout)"}));
    std::vector<FormulationTerm> row; // bounded by one relation
    for (std::size_t i = 0; i < dependents.size(); ++i)
    {
        if (m_dofMap->dofOf(dependents[i]) != m_relations.dependentDof(i))
            throw std::logic_error("FormulationConstraints::relationsOn: a tie of another dependent DOF (another "
                                   "layout)");
        row.clear();
        for (std::size_t t = offsets[i]; t < offsets[i + 1]; ++t)
            row.push_back({terms[t].dof, terms[t].coefficient});
        addRelation(relations, dependents[i], row);
    }
    // The edges and faces that follow a relation of the model, in this set's order.
    if (!m_followedDofs.empty())
    {
        base::DiagnosticSink quiet;
        std::vector<elements::DerivedSupport> supports;
        model.deriveSupports(m_kind, m_followed, supports, quiet);
        std::map<base::DofIndex, const elements::DerivedSupport*> byDof;
        for (const elements::DerivedSupport& support : supports)
            byDof.emplace(m_dofMap->dofOf(support.dof), &support);
        for (const base::DofIndex dof : m_followedDofs)
        {
            const auto found = byDof.find(dof);
            if (found == byDof.end())
                throw std::logic_error("FormulationConstraints::relationsOn: an edge that follows a relation here and "
                                       "not on the other model (another layout)");
            row.clear();
            for (const elements::FormulationRelationTerm& term : found->second->carriedTo)
                row.push_back({term.dof, term.coefficient});
            addRelation(relations, found->second->dof, row);
        }
    }
    // The edges and faces a glued contact ties: the rows of the glue.
    addGluedBoundaries(relations);
    // The observer relations.
    std::vector<elements::FormulationRelationTerm> determinedTerms;
    const std::size_t firstObserver = m_tieCount + m_followedDofs.size() + m_gluedBoundaryDofs.size();
    for (std::size_t i = firstObserver; i < m_firstTiedRow; ++i)
    {
        const linalg::NodeDof nodeDof = m_dofMap->nodeDofOf(m_relations.dependentDof(i));
        determinedTerms.clear();
        model.determinedRow(m_kind, nodeDof.node, nodeDof.component + 1, determinedTerms);
        row.clear();
        for (const elements::FormulationRelationTerm& term : determinedTerms)
            row.push_back({term.dof, term.coefficient});
        addRelation(relations, elements::ElementDof::grid(nodeDof.node, nodeDof.component + 1), row);
    }
    // The rows of the supports' directions and the tied rows, on this set's unknowns.
    std::vector<ConstraintRow> rows = constraintRowsOn(model);
    if (rows.size() != m_rowPivots.size())
        throw std::logic_error("FormulationConstraints::relationsOn: other rows to eliminate (another layout)");
    std::vector<base::DofIndex> pivots = m_rowPivots;
    eliminateRows(rows, pivots, relations, nullptr);
    return relations;
}

void FormulationConstraints::addGluedBoundaries(FormulationRelations& relations) const
{
    std::vector<FormulationTerm> row; // bounded by one relation
    for (std::size_t i = 0; i < m_gluedBoundaryDofs.size(); ++i)
    {
        row.clear();
        for (std::size_t t = m_gluedBoundaryOffsets[i]; t < m_gluedBoundaryOffsets[i + 1]; ++t)
        {
            const ConstraintTerm& term = m_gluedBoundaryTerms[t];
            row.push_back({elementDofOf(m_dofMap->labelOf(term.dof)), term.coefficient});
        }
        addRelation(relations, elementDofOf(m_dofMap->labelOf(m_gluedBoundaryDofs[i])), row);
    }
}

FormulationConstraints FormulationConstraints::withGlue(const RigidElimination& gm, const GlueConstraints& glue) const
{
    const auto missing = [](const char* what)
    {
        return std::logic_error(base::concatenate(
            {"FormulationConstraints::withGlue: ", what, " is not tied by the other glue (another layout)"}));
    };
    FormulationConstraints result = *this;

    // The rows of the model's relations again, each on its independent DOFs: the own terms of the relations (those of
    // the other glue for its grid points), the DOFs they make dependent replaced by their rows.
    std::map<base::DofIndex, std::size_t> glueRowOf;
    for (std::size_t i = 0; i < glue.rowCount(); ++i)
        glueRowOf.emplace(glue.dependentDof(i), i);
    const auto ownTerms = [&](base::DofIndex dof) -> std::span<const ConstraintTerm>
    {
        const std::optional<std::size_t> row = gm.findRow(dof);
        if (!row)
            throw missing("a grid component of the set");
        const ConstraintSource source = gm.sourceOf(*row);
        if (source != ConstraintSource::ContactTable && source != ConstraintSource::ContactPair)
            return gm.relationTerms(*row);
        const auto glued = glueRowOf.find(dof);
        if (glued == glueRowOf.end())
            throw missing("a glued grid point");
        return glue.row(glued->second);
    };
    std::map<base::DofIndex, SparseRow> resolved; // bounded by the DOFs the model's relations make dependent
    const std::function<const SparseRow&(base::DofIndex)> rowOf = [&](base::DofIndex dof) -> const SparseRow&
    {
        if (const auto found = resolved.find(dof); found != resolved.end())
            return found->second;
        SparseRow row;
        for (const ConstraintTerm& term : ownTerms(dof))
        {
            if (!isUserDependent(term.dof))
            {
                row[term.dof] += term.coefficient;
                continue;
            }
            for (const auto& [independent, coefficient] : rowOf(term.dof))
                row[independent] += term.coefficient * coefficient;
        }
        return resolved.emplace(dof, std::move(row)).first->second;
    };
    result.m_userTerms.clear();
    result.m_userOffsets.assign(1, 0);
    for (const base::DofIndex dof : m_userDofs)
    {
        for (const auto& [independent, coefficient] : rowOf(dof))
            result.m_userTerms.push_back({independent, coefficient});
        result.m_userOffsets.push_back(result.m_userTerms.size());
    }

    // The rows of the edges and faces.
    std::map<base::DofIndex, std::size_t> boundaryRowOf;
    for (std::size_t i = 0; i < glue.boundaryRowCount(); ++i)
        boundaryRowOf.emplace(glue.boundaryDependentDof(i), i);
    result.m_gluedBoundaryTerms.clear();
    result.m_gluedBoundaryOffsets.assign(1, 0);
    for (const base::DofIndex dof : m_gluedBoundaryDofs)
    {
        const auto found = boundaryRowOf.find(dof);
        if (found == boundaryRowOf.end())
            throw missing("an edge or a face");
        const std::span<const ConstraintTerm> terms = glue.boundaryRow(found->second);
        result.m_gluedBoundaryTerms.insert(result.m_gluedBoundaryTerms.end(), terms.begin(), terms.end());
        result.m_gluedBoundaryOffsets.push_back(result.m_gluedBoundaryTerms.size());
    }
    return result;
}

void FormulationConstraints::fillExcludedOn(const elements::FormulationModel& model,
                                            std::span<double> displacementsG) const
{
    if (m_excluded.empty())
        return;
    const elements::NodalDisplacements displacements =
        elements::NodalDisplacements::ofGSet(displacementsG, static_cast<std::size_t>(m_dofMap->gridCount()),
                                             static_cast<std::size_t>(m_dofMap->scalarCount()), &m_dofMap->entities());
    // The values are gathered first: the formulation reads the vector while they are computed.
    std::vector<std::pair<base::DofIndex, double>> values; // bounded by the determined components
    model.fillDeterminedComponents(m_kind, displacements,
                                      [&](std::int32_t gridRow, int component, double value)
                                      {
                                          const base::DofIndex dof = m_dofMap->gridDof(gridRow, component);
                                          if (std::binary_search(m_excluded.begin(), m_excluded.end(), dof))
                                              values.emplace_back(dof, value);
                                      });
    for (const auto& [dof, value] : values)
        displacementsG[static_cast<std::size_t>(dof)] = value;
}

void FormulationConstraints::moveExcludedWeights(std::span<double> weightsG) const
{
    std::vector<elements::FormulationRelationTerm> terms; // bounded by one row
    for (const base::DofIndex dof : m_excluded)
    {
        const double weight = weightsG[static_cast<std::size_t>(dof)];
        if (weight == 0.0)
            continue;
        weightsG[static_cast<std::size_t>(dof)] = 0.0;
        const linalg::NodeDof nodeDof = m_dofMap->nodeDofOf(dof);
        terms.clear();
        m_model->determinedRow(m_kind, nodeDof.node, nodeDof.component + 1, terms);
        for (const elements::FormulationRelationTerm& term : terms)
            weightsG[static_cast<std::size_t>(m_dofMap->dofOf(term.dof))] += weight * term.coefficient;
    }
}

} // namespace oos::assembly
