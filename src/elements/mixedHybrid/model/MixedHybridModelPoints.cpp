#include "oos/elements/mixedHybrid/geometry/ReferenceShapes.hpp"
#include "oos/elements/mixedHybrid/model/MixedHybridModel.hpp"
#include "oos/elements/mixedHybrid/solid/FaceClosestPoint.hpp"
#include "oos/elements/mixedHybrid/solid/VolumeShape.hpp"

#include <algorithm>
#include <cmath>
#include <tuple>

// The points of the elements of the formulation that the elements of other cards read: a fastener or a weld that
// pierces a shell, a glued contact whose primary face is a face of a shell or of a solid
// (docs/mixed-hybrid-formulation-spec.md section 5.10; not in the reference).

namespace oos::elements::mixedHybrid
{

namespace
{

// The terms of a row on one DOF each, summed, by increasing DOF (kind, row, component), without the zero ones.
// PERFORMANCE: sorted in place, the terms on one DOF kept in their order (a stable sort), so that their sum is the one
// a map of the DOFs gave; the map, a node per term, took a third of the time of the rows of a glued shell (which reads
// the primary shells at tens of thousands of points, six rows of hundreds of terms at each).
void mergeTerms(std::vector<FormulationRelationTerm>& terms)
{
    const auto keyOf = [](const FormulationRelationTerm& term)
    { return std::tuple<int, std::int32_t, int>(static_cast<int>(term.dof.kind), term.dof.row, term.dof.component); };
    std::stable_sort(terms.begin(), terms.end(), [&](const FormulationRelationTerm& a, const FormulationRelationTerm& b)
                     { return keyOf(a) < keyOf(b); });
    std::size_t kept = 0;
    for (std::size_t t = 0; t < terms.size(); ++t)
    {
        if (kept > 0 && keyOf(terms[kept - 1]) == keyOf(terms[t]))
            terms[kept - 1].coefficient += terms[t].coefficient;
        else
            terms[kept++] = terms[t];
    }
    terms.resize(kept);
    std::erase_if(terms, [](const FormulationRelationTerm& term) { return term.coefficient == 0.0; });
}

// The reference point of a shell at the point given by the shape functions `shapeValues` of grid points of its card
// (node table rows `gridRows`): Σ N_j r_j / Σ N_j, r_j the reference corner of a corner grid point, the middle of the
// edge of a mid-side grid point. The shape functions of a card reproduce the linear functions of its parameters,
// those of the reference element of the shell: on a flat element of straight sides it is the point itself. Empty
// when a grid point is not one of the shell's.
std::optional<ReferencePoint> shellReferencePoint(const MixedShell& shell, std::span<const std::int32_t> gridRows,
                                                  std::span<const double> shapeValues)
{
    if (gridRows.empty() || gridRows.size() != shapeValues.size())
        return std::nullopt;
    ReferencePoint point{};
    double total = 0.0;
    for (std::size_t j = 0; j < gridRows.size(); ++j)
    {
        if (gridRows[j] < 0)
            continue; // an absent mid-side point of a face
        std::optional<ReferencePoint> at;
        for (std::size_t k = 0; k < shell.cornerCount && !at; ++k)
        {
            if (shell.gridRows[k] == gridRows[j])
                at = referenceCorner(shell.cornerCount, k);
            else if (shell.midRows[k] >= 0 && shell.midRows[k] == gridRows[j])
                at = referenceEdgePointAndDirection(shell.cornerCount, k, 0.5).first;
        }
        if (!at)
            return std::nullopt;
        point[0] += shapeValues[j] * (*at)[0];
        point[1] += shapeValues[j] * (*at)[1];
        total += shapeValues[j];
    }
    if (!(total > 0.0))
        return std::nullopt;
    return ReferencePoint{point[0] / total, point[1] / total};
}

// The coordinates (faceWeights) of the point of a face of `corners` corners given by the shape functions `shapeValues`
// of its card (`gridRows`, −1 for an absent mid-side point): Σ N_j c_j / Σ N_j, c_j the corner of a corner grid point,
// the middle of its side of a mid-side one.
std::optional<std::array<double, 2>> faceCoordinates(std::size_t corners, std::span<const std::int32_t> gridRows,
                                                     std::span<const double> shapeValues)
{
    constexpr std::array<std::array<double, 2>, 4> QUADRILATERAL{{{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}}};
    constexpr std::array<std::array<double, 2>, 3> TRIANGLE{{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}}};
    const auto cornerOf = [&](std::size_t k) { return corners == 3 ? TRIANGLE[k % 3] : QUADRILATERAL[k % 4]; };
    std::array<double, 2> c{};
    double total = 0.0;
    for (std::size_t j = 0; j < gridRows.size(); ++j)
    {
        if (gridRows[j] < 0)
            continue;
        const std::array<double, 2> first = cornerOf(j < corners ? j : j - corners);
        const std::array<double, 2> last = j < corners ? first : cornerOf(j - corners + 1);
        for (std::size_t a = 0; a < 2; ++a)
            c[a] += shapeValues[j] * 0.5 * (first[a] + last[a]);
        total += shapeValues[j];
    }
    if (!(total > 0.0))
        return std::nullopt;
    return std::array<double, 2>{c[0] / total, c[1] / total};
}

// How far beyond a face its own fields are read, in the coordinates of the face. A point that the facets of the cards
// give to one element may lie across a curved line of its mesh, in the next element: the functions of the first,
// carried on by that sagitta, still give a rigid motion and a uniform strain exactly, where the closest point of its
// edge would move the point.
constexpr double FACE_OVERRUN = 0.25;

// The unit normal of a face of a solid at coordinates of the face.
base::Vec3 faceNormal(const VolumeGeometry& geometry, std::span<const std::size_t> corners,
                      const std::array<double, 2>& c)
{
    constexpr double STEP = 1.0e-6; // of the coordinates: the tangents by central differences
    const auto pointAt = [&](double first, double second)
    {
        const SolidPoint x = geometry.at(facePoint(geometry.shape, corners, std::array<double, 2>{first, second}));
        return base::Vec3{x[0], x[1], x[2]};
    };
    const base::Vec3 along = pointAt(c[0] + STEP, c[1]) - pointAt(c[0] - STEP, c[1]);
    const base::Vec3 across = pointAt(c[0], c[1] + STEP) - pointAt(c[0], c[1] - STEP);
    return base::normalized(base::cross(along, across));
}

// The coordinates of a face kept within FACE_OVERRUN of it.
std::array<double, 2> nearFace(std::size_t corners, std::array<double, 2> c)
{
    c = {std::clamp(c[0], -FACE_OVERRUN, 1.0 + FACE_OVERRUN), std::clamp(c[1], -FACE_OVERRUN, 1.0 + FACE_OVERRUN)};
    if (const double beyond = c[0] + c[1] - (1.0 + FACE_OVERRUN); corners == 3 && beyond > 0.0)
        c = {c[0] - 0.5 * beyond, c[1] - 0.5 * beyond};
    return c;
}

} // namespace

std::optional<FormulationModel::PointMotion> MixedHybridModel::shellPointMotion(
    std::int32_t elementId, const base::Vec3& point, std::span<const ShellSample> samples) const
{
    if (m_shellPart == nullptr || !m_shellPart->usable() || m_shellOfId.find(elementId) == m_shellOfId.end())
        return std::nullopt;

    // The mean over the samples of the motion of the shell carried rigidly to the piercing point P,
    //   u_P = mean(u + θ × (P − X)),   θ_P = mean(θ),
    // X the point of the surface of a sample: exact for a rigid motion whatever the samples.
    PointMotion motion;
    double total = 0.0;
    for (const ShellSample& sample : samples)
    {
        const auto found = m_shellOfId.find(sample.elementId);
        if (found == m_shellOfId.end())
            continue;
        const MixedShell& shell = m_shells[found->second];
        const std::optional<ReferencePoint> at = shellReferencePoint(shell, sample.gridRows, sample.shapeValues);
        if (!at)
            continue;
        const ShellPart::PointRows rows = m_shellPart->pointRows(shell.partIndex, (*at)[0], (*at)[1]);
        for (std::size_t r = 0; r < 6; ++r)
            appendPartTerms(rows.rows[r], sample.weight, motion.rows[r]);
        const std::array<double, 3> d{point[0] - rows.point[0], point[1] - rows.point[1], point[2] - rows.point[2]};
        for (std::size_t c = 0; c < 3; ++c)
        {
            const std::size_t next = (c + 1) % 3;
            const std::size_t last = (c + 2) % 3;
            // (θ × d)_c = θ_next d_last − θ_last d_next
            if (d[last] != 0.0)
                appendPartTerms(rows.rows[3 + next], sample.weight * d[last], motion.rows[c]);
            if (d[next] != 0.0)
                appendPartTerms(rows.rows[3 + last], -sample.weight * d[next], motion.rows[c]);
        }
        total += sample.weight;
    }
    if (!(total > 0.0))
        return std::nullopt;
    for (std::vector<FormulationRelationTerm>& row : motion.rows)
    {
        mergeTerms(row);
        for (FormulationRelationTerm& term : row)
            term.coefficient /= total;
    }
    return motion;
}

std::optional<FormulationModel::PointMotion> MixedHybridModel::facePointMotion(
    std::span<const std::int32_t> faceGridRows, std::span<const double> shapeValues, const base::Vec3& point,
    FaceRotation rotation) const
{
    const std::size_t count = faceGridRows.size();
    if ((count != 3 && count != 4 && count != 6 && count != 8) || shapeValues.size() != count)
        return std::nullopt;
    const std::size_t corners = count == 3 || count == 6 ? 3 : 4;
    const std::optional<FormulationFace> face = faceOf(faceGridRows.first(corners));
    if (!face)
        return std::nullopt;
    PointMotion motion;
    if (const MixedShell* shell = shellOf(face->card, face->batchRow))
    {
        const std::optional<ReferencePoint> at = shellReferencePoint(*shell, faceGridRows, shapeValues);
        if (!at)
            return std::nullopt;
        // the displacement and the rotation of the shell there: a point glued off the surface follows the rotation
        // (on an edge of the shell, the rotation about the edge is that of the edge)
        const ShellPart::PointRows rows = m_shellPart->pointRowsOnEdges(shell->partIndex, (*at)[0], (*at)[1]);
        for (std::size_t r = 0; r < 6; ++r)
            appendPartTerms(rows.rows[r], 1.0, motion.rows[r]);
        motion.point = base::Vec3{rows.point[0], rows.point[1], rows.point[2]};
        if (rotation == FaceRotation::OfShellsAndSurface)
        {
            motion.surface = SurfaceMotion{*motion.point, {}};
            const std::array<std::vector<ShellPartTerm>, 3> turn =
                m_shellPart->surfaceRotationRows(shell->partIndex, (*at)[0], (*at)[1]);
            for (std::size_t r = 0; r < 3; ++r)
                appendPartTerms(turn[r], 1.0, motion.surface->rotation[r]);
        }
    }
    else if (const MixedSolid* solid = solidOf(face->card, face->batchRow))
    {
        // The corners of the face among those of the solid, in the order of the face.
        std::array<std::size_t, 4> vertices{};
        for (std::size_t k = 0; k < corners; ++k)
        {
            const auto grid = static_cast<std::size_t>(gridIndexOfRow(faceGridRows[k])); // one of the solid's (faceOf)
            const auto found = std::find(solid->part.corners.begin(), solid->part.corners.end(), grid);
            if (found == solid->part.corners.end())
                return std::nullopt;
            vertices[k] = static_cast<std::size_t>(found - solid->part.corners.begin());
        }
        const std::span<const std::size_t> onSolid{vertices.data(), corners};
        std::optional<std::array<double, 2>> c = faceCoordinates(corners, faceGridRows, shapeValues);
        if (!c)
            return std::nullopt;
        std::variant<SolidPart::SharedKernel, std::string> kernel =
            m_solidPart->kernelOf(solid->partIndex, EntityLayout::Kind::Static, SolidPart::SolidKernelRequest{});
        if (!std::holds_alternative<SolidPart::SharedKernel>(kernel))
            return std::nullopt; // a refused solid: its family reports it
        const VolumeGeometry& geometry = std::get<SolidPart::SharedKernel>(kernel)->geometry();
        // On a face with a curve the coordinates of the card are not those of the element (its lines bend between the
        // grid points): the point of its own surface closest to `point`, or the coordinates of the card when there is
        // none near the face.
        if (geometry.curved())
            if (const std::optional<ClosestFacePoint> closest =
                    closestFacePoint(geometry, onSolid, {point[0], point[1], point[2]}, *c, 0.0))
                c = nearFace(corners, closest->coordinates);
        const SolidPoint at = facePoint(geometry.shape, onSolid, *c);
        const std::vector<double> functions = geometry.functions(at);
        const std::vector<SolidLocalUnknown> local =
            m_solidPart->localUnknowns(solid->partIndex, EntityLayout::Kind::Static);
        // u_c = Σ_j N_j q_{3j+c} (the interior fields of a modal analysis vanish on the faces)
        for (std::size_t c = 0; c < 3; ++c)
        {
            std::vector<SolidTerm> terms;
            for (std::size_t j = 0; j < functions.size() && 3 * j + c < local.size(); ++j)
                if (functions[j] != 0.0)
                    terms.push_back({local[3 * j + c], functions[j]});
            appendSolidTerms(terms, 1.0, motion.rows[c]);
        }
        if (rotation != FaceRotation::OfShellsOnly)
        {
            SurfaceMotion surface;
            const std::vector<SolidPoint> gradients = std::get<SolidPart::SharedKernel>(kernel)->gradients(at);
            const base::Vec3 n = faceNormal(geometry, onSolid, *c);
            for (std::size_t r = 0; r < 3; ++r)
            {
                std::vector<SolidTerm> terms;
                for (std::size_t j = 0; j < gradients.size() && 3 * j + 2 < local.size(); ++j)
                {
                    const base::Vec3 turn = base::cross(n, {gradients[j][0], gradients[j][1], gradients[j][2]});
                    for (std::size_t axis = 0; axis < 3; ++axis)
                        if (const double value = 0.5 * n[r] * turn[axis] - turn[r] * n[axis]; value != 0.0)
                            terms.push_back({local[3 * j + axis], value});
                }
                appendSolidTerms(terms, 1.0, surface.rotation[r]);
            }
            const SolidPoint x = geometry.at(at);
            surface.point = base::Vec3{x[0], x[1], x[2]};
            if (rotation == FaceRotation::OfSurface)
            {
                for (std::size_t r = 0; r < 3; ++r)
                    motion.rows[3 + r] = std::move(surface.rotation[r]);
                motion.point = surface.point;
            }
            else
                motion.surface = std::move(surface);
        }
    }
    else
    {
        return std::nullopt;
    }
    for (std::vector<FormulationRelationTerm>& row : motion.rows)
        mergeTerms(row);
    if (motion.surface)
        for (std::vector<FormulationRelationTerm>& row : motion.surface->rotation)
            mergeTerms(row);
    return motion;
}

FormulationModel::FibreRotation MixedHybridModel::fibreRotationOf(std::size_t shell, const ReferencePoint& at) const
{
    FibreRotation fibre;
    if (!m_shellPart->carriesMoments(shell))
        return fibre;
    const ShellPart::FibreRotationRows rows = m_shellPart->fibreRotationRows(shell, at[0], at[1]);
    for (std::size_t r = 0; r < 3; ++r)
    {
        appendPartTerms(rows.rows[r], 1.0, fibre.rows[r]);
        mergeTerms(fibre.rows[r]);
        for (std::size_t c = 0; c < 3; ++c)
            fibre.followed(r, c) = rows.followed[r][c];
    }
    return fibre;
}

std::optional<FormulationModel::FibreRotation> MixedHybridModel::fibreRotationAt(std::int32_t gridRow,
                                                                                 const base::Vec3& across) const
{
    const std::int32_t grid = gridIndexOfRow(gridRow);
    const double length = base::norm(across);
    if (m_shellPart == nullptr || !m_shellPart->usable() || grid < 0 || !(length > 0.0))
        return std::nullopt;
    // The shells of the grid point, with where it is on each: a corner, or the middle of an edge.
    struct ShellPoint
    {
        std::size_t shell = 0;
        ReferencePoint at{};
    };
    std::vector<ShellPoint> points;
    for (const auto& [shell, corner] : m_shellPart->shellsAt(static_cast<std::size_t>(grid)))
        points.push_back({shell, referenceCorner(m_shells[shell].cornerCount, corner)});
    if (points.empty())
        for (const MixedShell& shell : m_shells)
            for (std::size_t k = 0; k < shell.cornerCount; ++k)
                if (shell.midRows[k] == gridRow)
                    points.push_back(
                        {shell.partIndex, referenceEdgePointAndDirection(shell.cornerCount, k, 0.5).first});
    if (points.empty())
        return std::nullopt;

    std::vector<double> weights;
    double total = 0.0;
    for (const ShellPoint& point : points)
    {
        const SpaceVector normal = m_shellPart->normalAt(point.shell, point.at);
        const double cosine = (normal[0] * across[0] + normal[1] * across[1] + normal[2] * across[2]) / length;
        weights.push_back(cosine * cosine);
        total += weights.back();
    }
    // A shell that stands on the other surface, by its edge: none is across it, all count alike.
    constexpr double SMALLEST_WEIGHT = 1.0e-6;
    if (total < SMALLEST_WEIGHT)
    {
        std::fill(weights.begin(), weights.end(), 1.0);
        total = static_cast<double>(weights.size());
    }
    FibreRotation mean;
    mean.followed = base::Mat3{};
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        const FibreRotation fibre = fibreRotationOf(points[i].shell, points[i].at);
        const double weight = weights[i] / total;
        if (weight == 0.0)
            continue;
        for (std::size_t r = 0; r < 3; ++r)
        {
            for (FormulationRelationTerm term : fibre.rows[r])
            {
                term.coefficient *= weight;
                mean.rows[r].push_back(term);
            }
            for (std::size_t c = 0; c < 3; ++c)
                mean.followed(r, c) += weight * fibre.followed(r, c);
        }
    }
    for (std::vector<FormulationRelationTerm>& row : mean.rows)
        mergeTerms(row);
    return mean;
}

void MixedHybridModel::boundaryTraces(std::span<const std::int32_t> gridRows, bool withFibres,
                                      std::vector<BoundaryTrace>& traces) const
{
    solidBoundaryTraces(gridRows, traces);
    if (m_shellPart == nullptr || !m_shellPart->usable())
        return;
    const auto isGiven = [&](std::int32_t row) { return std::binary_search(gridRows.begin(), gridRows.end(), row); };
    const auto entityDofOf = [&](std::size_t unknown)
    {
        const ShellPartUnknown described = m_shellPart->describe(unknown);
        return ElementDof::entity(m_shellEntityRow[described.index], static_cast<int>(described.component));
    };
    const std::vector<EdgeKey>& edges = m_shellPart->topology().edges;
    for (std::size_t e = 0; e < edges.size(); ++e)
    {
        const std::vector<std::int32_t> rows{m_gridRows[edges[e].lower], m_gridRows[edges[e].higher]};
        if (!isGiven(rows[0]) || !isGiven(rows[1]))
            continue;
        const ShellPart::EdgeMoments moments = m_shellPart->edgeMoments(e);
        if (moments.points.empty())
            continue; // the edge of a line element that no shell has
        BoundaryTrace trace;
        trace.gridRows = rows;
        for (const SpaceVector& point : moments.points)
            trace.points.push_back(base::Vec3{point[0], point[1], point[2]});
        const std::size_t pointCount = moments.points.size();
        // the displacement unknown (l, c): the moment l of the component c
        for (std::size_t i = 0; i < moments.displacementUnknowns.size(); ++i)
        {
            BoundaryUnknown moment{entityDofOf(moments.displacementUnknowns[i]), false, {}, {}};
            moment.weights.assign(pointCount, base::Vec3{});
            for (std::size_t g = 0; g < pointCount; ++g)
                moment.weights[g][i % 3] = moments.displacementWeights[i / 3][g];
            trace.unknowns.push_back(std::move(moment));
        }
        for (std::size_t l = 0; l < moments.rotationUnknowns.size(); ++l)
        {
            BoundaryUnknown moment{entityDofOf(moments.rotationUnknowns[l]), true, {}, {}};
            for (const SpaceVector& weight : moments.rotationWeights[l])
                moment.weights.push_back(base::Vec3{weight[0], weight[1], weight[2]});
            trace.unknowns.push_back(std::move(moment));
        }
        if (withFibres)
            for (const ReferencePoint& at : moments.referencePoints)
                trace.fibres.push_back(fibreRotationOf(moments.shell, at));
        traces.push_back(std::move(trace));
    }
    // The interiors of the shells whose corners are all given: their displacement unknowns as the projection of the
    // motion of the points of the element (ShellPart::interiorMoments).
    for (const MixedShell& shell : m_shells)
    {
        std::vector<std::int32_t> rows(shell.gridRows.begin(), shell.gridRows.begin() + shell.cornerCount);
        if (!std::all_of(rows.begin(), rows.end(), isGiven))
            continue;
        const ShellPart::InteriorMoments moments = m_shellPart->interiorMoments(shell.partIndex);
        if (moments.unknowns.empty())
            continue;
        BoundaryTrace trace;
        trace.gridRows = std::move(rows);
        for (const SpaceVector& point : moments.points)
            trace.points.push_back(base::Vec3{point[0], point[1], point[2]});
        for (std::size_t i = 0; i < moments.unknowns.size(); ++i)
        {
            BoundaryUnknown unknown{entityDofOf(moments.unknowns[i]), false, {}, {}};
            unknown.weights.assign(moments.points.size(), base::Vec3{});
            for (std::size_t q = 0; q < moments.points.size(); ++q)
                unknown.weights[q][i % 3] = moments.weights[i][q];
            appendPartTerms(moments.terms[i], 1.0, unknown.terms);
            trace.unknowns.push_back(std::move(unknown));
        }
        if (withFibres)
            for (const ReferencePoint& at : moments.referencePoints)
                trace.fibres.push_back(fibreRotationOf(shell.partIndex, at));
        traces.push_back(std::move(trace));
    }
}

void MixedHybridModel::solidBoundaryTraces(std::span<const std::int32_t> gridRows,
                                           std::vector<BoundaryTrace>& traces) const
{
    if (m_solidPart == nullptr)
        return;
    // the grids of the model among the given grid points, increasing (the grids of the solids are those of the model)
    std::vector<std::size_t> grids;
    for (const std::int32_t row : gridRows)
        if (const std::int32_t grid = gridIndexOfRow(row); grid >= 0)
            grids.push_back(static_cast<std::size_t>(grid));
    std::sort(grids.begin(), grids.end());
    for (const SolidSkinTrace& skin : m_solidPart->skinTraces(grids))
    {
        BoundaryTrace trace;
        for (const std::size_t grid : skin.grids)
            trace.gridRows.push_back(m_gridRows[grid]);
        for (const SolidPoint& point : skin.points)
            trace.points.push_back(base::Vec3{point[0], point[1], point[2]});
        // the function m along the basic axis c: the DOF 3 m + c of the entity
        for (std::size_t m = 0; m < skin.weights.rows(); ++m)
            for (std::size_t c = 0; c < 3; ++c)
            {
                BoundaryUnknown unknown{
                    ElementDof::entity(m_solidEntityRow[skin.entity], static_cast<int>(3 * m + c)), false, {}, {}};
                unknown.weights.assign(skin.points.size(), base::Vec3{});
                for (std::size_t p = 0; p < skin.points.size(); ++p)
                    unknown.weights[p][c] = skin.weights(m, p);
                for (const TieTerm& term : skin.terms[m])
                {
                    TieUnknown along = term.unknown;
                    along.dof += c;
                    appendTieTerms(along, term.coefficient, unknown.terms);
                }
                trace.unknowns.push_back(std::move(unknown));
            }
        traces.push_back(std::move(trace));
    }
}

} // namespace oos::elements::mixedHybrid
