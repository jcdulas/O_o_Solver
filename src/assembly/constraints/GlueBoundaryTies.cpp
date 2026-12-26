#include "GlueBoundaryTies.hpp"

#include "GlueRoundOff.hpp"
#include "oos/assembly/constraints/GlueConstraints.hpp"
#include "oos/base/math/Mat3.hpp"
#include "oos/base/threading/ParallelFor.hpp"
#include "oos/elements/core/FormulationModel.hpp"
#include "oos/elements/core/MatrixKernels.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <mutex>
#include <optional>
#include <utility>
#include <vector>

namespace oos::assembly
{

namespace
{

using elements::FormulationModel;
using RelationTerms = std::vector<elements::FormulationRelationTerm>;

// The edges and faces of a piece of the parallel loop: a few milliseconds of work each.
constexpr std::size_t BOUNDARIES_PER_PIECE = 8;

// The last rows made for a model, kept by its index (SnapshotIndex::computedOnce).
//
// Thread-safety: under a lock. Two threads that ask for the same rows at once may both make them; the bits are the
// same.
class KeptRows
{
public:
    // The rows of `surfaces`, or null. Those of others are given up: the memory is for the ones about to be made.
    [[nodiscard]] std::shared_ptr<const GlueBoundaryRows> find(const GluedSurfaces& surfaces) const
    {
        const std::lock_guard<std::mutex> lock(m_last->mutex);
        if (!(m_last->surfaces == surfaces))
            m_last->rows = nullptr;
        return m_last->rows;
    }
    void keep(GluedSurfaces surfaces, std::shared_ptr<const GlueBoundaryRows> rows) const
    {
        const std::lock_guard<std::mutex> lock(m_last->mutex);
        m_last->surfaces = std::move(surfaces);
        m_last->rows = std::move(rows);
    }

private:
    struct Last
    {
        std::mutex mutex;
        GluedSurfaces surfaces;
        std::shared_ptr<const GlueBoundaryRows> rows;
    };

    std::unique_ptr<Last> m_last = std::make_unique<Last>();
};

// The sum of a row over the DOFs that the points of one edge or face read: numbered from 0, so that a row is summed on
// a short array and not over the g set.
class RowSum
{
public:
    // One term of a list of relation terms, on the column of its DOF.
    struct Term
    {
        std::size_t column = 0;
        double coefficient = 0.0;
    };
    using Terms = std::vector<Term>;

    explicit RowSum(const DofMap& dofMap) : m_dofMap(&dofMap) {}

    void clear() { m_dofs.clear(); }
    // The DOFs of every list that will be added, then number() once.
    void reach(const RelationTerms& terms)
    {
        for (const elements::FormulationRelationTerm& term : terms)
            m_dofs.push_back(m_dofMap->dofOf(term.dof));
    }
    void number()
    {
        std::sort(m_dofs.begin(), m_dofs.end());
        m_dofs.erase(std::unique(m_dofs.begin(), m_dofs.end()), m_dofs.end());
        m_sums.assign(m_dofs.size(), 0.0);
    }
    [[nodiscard]] Terms numbered(const RelationTerms& terms) const
    {
        Terms result;
        result.reserve(terms.size());
        for (const elements::FormulationRelationTerm& term : terms)
        {
            const auto found = std::lower_bound(m_dofs.begin(), m_dofs.end(), m_dofMap->dofOf(term.dof));
            result.push_back({static_cast<std::size_t>(found - m_dofs.begin()), term.coefficient});
        }
        return result;
    }

    void add(const Terms& terms, double factor)
    {
        if (factor == 0.0)
            return;
        for (const Term& term : terms)
            m_sums[term.column] += factor * term.coefficient;
    }
    // Appends the terms of the row above its rounding errors (ROUND_OFF_SHARE), by increasing DOF, and starts again.
    void take(std::vector<ConstraintTerm>& terms)
    {
        const double smallest = ROUND_OFF_SHARE * largestMagnitude(m_sums, [](double sum) { return sum; });
        for (std::size_t c = 0; c < m_sums.size(); ++c)
        {
            if (std::fabs(m_sums[c]) > smallest) // a zero is not above it either
                terms.push_back({m_dofs[c], m_sums[c]});
            m_sums[c] = 0.0;
        }
    }

private:
    const DofMap* m_dofMap;
    std::vector<base::DofIndex> m_dofs; // increasing once numbered
    std::vector<double> m_sums;
};

// Ties the edges and faces of the glued surfaces, one at a time (GlueConstraints.hpp).
//
// Thread-safety: tie() may run from several threads, each with its own piece.
class BoundaryTies
{
public:
    BoundaryTies(std::span<const PrimarySurface> primaries, const ContactSkins& skins, const DofMap& dofMap,
                 const FormulationModel& formulation, base::MemoryBudget& budget)
        : m_primaries(primaries), m_skins(&skins), m_dofMap(&dofMap), m_formulation(&formulation)
    {
        for (const PrimarySurface& primary : primaries)
            m_searches.emplace_back(primary.faces,
                                    searchRadiusOf(primary.faces, tolerancesOf(primary), skins.atContact()), budget);
    }

    // Appends the edge or face `trace` of the surface of the pair `pairIndex`, and its rows, to `piece`.
    void tie(const FormulationModel::BoundaryTrace& trace, std::size_t pairIndex, GlueBoundaryRows::Piece& piece) const
    {
        const std::optional<std::vector<PointTie>> points = pointsOf(trace, pairIndex);
        if (points)
            appendRows(trace, m_primaries[pairIndex].tiesRotations, *points, piece);
        piece.gridRows.insert(piece.gridRows.end(), trace.gridRows.begin(), trace.gridRows.end());
        GlueBoundaryRows::Boundary boundary;
        boundary.pairIndex = static_cast<std::int32_t>(pairIndex);
        boundary.isOffFaces = points ? 0 : 1;
        boundary.gridEnd = static_cast<std::int64_t>(piece.gridRows.size());
        boundary.rowEnd = static_cast<std::int64_t>(piece.dependents.size());
        piece.boundaries.push_back(boundary);
    }

private:
    // The motion of the primary face under a point of the edge or face, and that of the reference surface of the shell
    // there: u(P) + carry·θ(P) + ownCarry·θ_s, θ_s the rotation of the fibre of the shell (zero ownCarry: its reference
    // point is the one the face holds).
    struct PointTie
    {
        FormulationModel::PointMotion motion;
        base::Mat3 carry;
        base::Mat3 ownCarry;
    };

    [[nodiscard]] GlueTolerances tolerancesOf(const PrimarySurface& primary) const
    {
        return {primary.positionTolerance, primary.inPlaneTolerance, m_skins->atContact().largestHalfThickness};
    }

    // What the points of an edge or face are tied to; nothing when one leaves the primary faces, or lies on a face no
    // element of the formulation has.
    [[nodiscard]] std::optional<std::vector<PointTie>> pointsOf(const FormulationModel::BoundaryTrace& trace,
                                                                std::size_t pairIndex) const
    {
        const PrimarySurface& primary = m_primaries[pairIndex];
        const GlueTolerances tolerances = tolerancesOf(primary);
        // the offset of the shells along the edge or face: the mean of those at its grid points
        const auto meanOffset = [&](const ShellSkins& skins)
        {
            base::Vec3 mean{};
            for (const std::int32_t gridRow : trace.gridRows)
                mean = mean + skins.offsetAt(gridRow) / static_cast<double>(trace.gridRows.size());
            return mean;
        };
        const base::Vec3 offset = meanOffset(m_skins->current());
        const base::Vec3 offsetAtContact = meanOffset(m_skins->atContact());
        std::vector<PointTie> ties; // of the points of one edge or face
        ties.reserve(trace.points.size());
        for (const base::Vec3& point : trace.points)
        {
            const GlueProjection projection =
                projectShellPoint(m_searches[pairIndex], point, offsetAtContact, offset, tolerances);
            if (projection.face < 0)
                return std::nullopt;
            const GlueFace& face = primary.faces[static_cast<std::size_t>(projection.face)];
            const auto count = static_cast<std::size_t>(face.pointCount);
            std::array<std::int32_t, MAX_GLUE_FACE_POINTS> faceRows{};
            for (std::size_t k = 0; k < count; ++k)
                faceRows[k] = face.gridIds[k] == 0 ? -1 : *m_dofMap->points().findGrid(face.gridIds[k]);
            std::optional<FormulationModel::PointMotion> motion =
                m_formulation->facePointMotion({faceRows.data(), count}, {projection.shape.values.data(), count}, point,
                                               rotationToRead(!trace.fibres.empty(), face, offset));
            if (!motion)
                return std::nullopt;
            const base::Vec3 ownArm =
                ownArmOf(*motion, point, offset, GlueConstraints::GLUE_GAP_TOLERANCE * primary.typicalElementSize);
            PointTie tie;
            if (motion->point)
                tie.carry = (-1.0) * elements::crossProductMatrix(point - ownArm - *motion->point);
            tie.ownCarry = (-1.0) * elements::crossProductMatrix(ownArm);
            tie.motion = std::move(*motion);
            ties.push_back(std::move(tie));
        }
        return ties;
    }

    // One row for each unknown of the edge or face, but the rotations when the pair or a face does not tie them.
    void appendRows(const FormulationModel::BoundaryTrace& trace, bool pairTiesRotations,
                    const std::vector<PointTie>& points, GlueBoundaryRows::Piece& piece) const
    {
        // The rows each point reads, on the columns of the sum: those of the motion of its face, then those of the
        // rotation of its fibre and of the surface it follows (ownCarry).
        struct PointRows
        {
            std::array<RowSum::Terms, 6> motion;
            std::array<RowSum::Terms, 3> fibre;
            std::array<RowSum::Terms, 3> surface;
        };
        RowSum sum(*m_dofMap);
        for (std::size_t g = 0; g < points.size(); ++g)
        {
            for (const RelationTerms& row : points[g].motion.rows)
                sum.reach(row);
            if (!points[g].motion.surface)
                continue;
            for (std::size_t e = 0; e < 3; ++e)
            {
                sum.reach(trace.fibres[g].rows[e]);
                sum.reach(points[g].motion.surface->rotation[e]);
            }
        }
        for (const FormulationModel::BoundaryUnknown& unknown : trace.unknowns)
            sum.reach(unknown.terms);
        sum.number();
        std::vector<PointRows> rows(points.size());
        for (std::size_t g = 0; g < points.size(); ++g)
        {
            for (std::size_t r = 0; r < 6; ++r)
                rows[g].motion[r] = sum.numbered(points[g].motion.rows[r]);
            if (!points[g].motion.surface)
                continue;
            for (std::size_t e = 0; e < 3; ++e)
            {
                rows[g].fibre[e] = sum.numbered(trace.fibres[g].rows[e]);
                rows[g].surface[e] = sum.numbered(points[g].motion.surface->rotation[e]);
            }
        }

        const bool tiesRotation = pairTiesRotations && std::all_of(points.begin(), points.end(), [](const PointTie& tie)
                                                                   { return tie.motion.point.has_value(); });
        for (const FormulationModel::BoundaryUnknown& unknown : trace.unknowns)
        {
            if (unknown.isRotation && !tiesRotation)
                continue;
            for (std::size_t g = 0; g < points.size(); ++g)
            {
                const base::Vec3& weight = unknown.weights[g];
                if (unknown.isRotation)
                {
                    for (std::size_t b = 0; b < 3; ++b)
                        sum.add(rows[g].motion[3 + b], weight[b]);
                    continue;
                }
                // w·(u + carry·θ) = w·u + (carryᵀ·w)·θ
                const base::Mat3& carry = points[g].carry;
                for (std::size_t b = 0; b < 3; ++b)
                    sum.add(rows[g].motion[b], weight[b]);
                for (std::size_t e = 0; e < 3; ++e)
                    sum.add(rows[g].motion[3 + e],
                            weight[0] * carry(0, e) + weight[1] * carry(1, e) + weight[2] * carry(2, e));
                // w·ownCarry·θ_s, θ_s = rows + followed·Ω
                if (!points[g].motion.surface)
                    continue;
                const base::Vec3 onFibre = points[g].ownCarry.transposed() * weight;
                const base::Vec3 onSurface = trace.fibres[g].followed.transposed() * onFibre;
                for (std::size_t e = 0; e < 3; ++e)
                {
                    sum.add(rows[g].fibre[e], onFibre[e]);
                    sum.add(rows[g].surface[e], onSurface[e]);
                }
            }
            // what the grid points and the edges of a face of solids carry, taken out
            sum.add(sum.numbered(unknown.terms), 1.0);
            sum.take(piece.terms);
            piece.dependents.push_back(m_dofMap->dofOf(unknown.dof));
            piece.isRotation.push_back(unknown.isRotation ? 1 : 0);
            piece.termEnds.push_back(static_cast<std::int64_t>(piece.terms.size()));
        }
    }

    std::span<const PrimarySurface> m_primaries;
    const ContactSkins* m_skins;
    const DofMap* m_dofMap;
    const FormulationModel* m_formulation;
    std::vector<GlueSearch> m_searches; // one per pair
};

std::shared_ptr<const GlueBoundaryRows> makeRows(const GluedSurfaces& surfaces,
                                                 std::span<const PrimarySurface> primaries, const ContactSkins& skins,
                                                 const DofMap& dofMap, base::ThreadPool* pool,
                                                 base::MemoryBudget& budget)
{
    std::vector<FormulationModel::BoundaryTrace> traces; // as the formulation gives them
    surfaces.formulation->boundaryTraces(surfaces.gridRows, surfaces.readsFibres, traces);
    const auto pairOf = [&](std::int32_t gridRow)
    {
        const auto found = std::lower_bound(surfaces.gridRows.begin(), surfaces.gridRows.end(), gridRow);
        return surfaces.pairs[static_cast<std::size_t>(found - surfaces.gridRows.begin())];
    };
    // The unknowns of these edges and faces, and those of each pair: between grid points of its glued surface (an edge
    // or a face between the points of two pairs keeps its own unknowns).
    std::vector<base::DofIndex> unknowns;
    std::vector<std::vector<const FormulationModel::BoundaryTrace*>> tracesOf(primaries.size());
    for (const FormulationModel::BoundaryTrace& trace : traces)
    {
        for (const FormulationModel::BoundaryUnknown& unknown : trace.unknowns)
            unknowns.push_back(dofMap.dofOf(unknown.dof));
        const std::int32_t first = pairOf(trace.gridRows.front());
        if (std::all_of(trace.gridRows.begin(), trace.gridRows.end(),
                        [&](std::int32_t row) { return pairOf(row) == first; }))
            tracesOf[static_cast<std::size_t>(first)].push_back(&trace);
    }
    std::sort(unknowns.begin(), unknowns.end());
    unknowns.erase(std::unique(unknowns.begin(), unknowns.end()), unknowns.end());

    struct PairTrace
    {
        std::size_t pairIndex = 0;
        const FormulationModel::BoundaryTrace* trace = nullptr;
    };
    std::vector<PairTrace> ordered; // pair by pair
    for (std::size_t p = 0; p < tracesOf.size(); ++p)
        for (const FormulationModel::BoundaryTrace* const trace : tracesOf[p])
            ordered.push_back({p, trace});
    const BoundaryTies ties(primaries, skins, dofMap, *surfaces.formulation, budget);
    std::vector<GlueBoundaryRows::Piece> pieces(base::pieceCount(ordered.size(), BOUNDARIES_PER_PIECE));
    base::parallelFor(pool, ordered.size(), BOUNDARIES_PER_PIECE,
                      [&](std::size_t begin, std::size_t end)
                      {
                          for (std::size_t t = begin; t < end; ++t)
                              ties.tie(*ordered[t].trace, ordered[t].pairIndex, pieces[begin / BOUNDARIES_PER_PIECE]);
                      });
    return std::make_shared<const GlueBoundaryRows>(unknowns, std::move(pieces), budget);
}

} // namespace

std::shared_ptr<const GlueBoundaryRows> glueBoundaryRowsOf(GluedSurfaces surfaces,
                                                           std::span<const PrimarySurface> primaries,
                                                           const ContactSkins& skins, const DofMap& dofMap,
                                                           const elements::SnapshotIndex* index, base::ThreadPool* pool,
                                                           base::MemoryBudget& budget)
{
    // What the index keeps lives as long as it does, in its own budget.
    if (index == nullptr || &index->budget() != &budget)
        return makeRows(surfaces, primaries, skins, dofMap, pool, budget);
    const KeptRows& kept = index->computedOnce<KeptRows>([] { return KeptRows(); });
    if (std::shared_ptr<const GlueBoundaryRows> rows = kept.find(surfaces))
        return rows;
    std::shared_ptr<const GlueBoundaryRows> rows = makeRows(surfaces, primaries, skins, dofMap, pool, budget);
    kept.keep(std::move(surfaces), rows);
    return rows;
}

} // namespace oos::assembly
