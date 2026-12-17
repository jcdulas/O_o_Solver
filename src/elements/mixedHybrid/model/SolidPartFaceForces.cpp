#include "oos/elements/mixedHybrid/core/ConjugateGradients.hpp"
#include "oos/elements/mixedHybrid/core/Quadrature.hpp"
#include "oos/elements/mixedHybrid/model/SolidPart.hpp"
#include "oos/elements/mixedHybrid/solid/VolumeShape.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>
#include <optional>
#include <utility>

// The forces at the grids of the faces of the solids read as the tractions they are the consistent forces of
// (SolidPart::forcesOverFaces; docs/mixed-hybrid-formulation-spec.md sections 7 and 12).

namespace oos::elements::mixedHybrid
{

namespace
{

constexpr std::size_t COMPONENTS = 3;
// The corners and the mid-side grids of a quadrilateral face.
constexpr std::size_t MAX_FACE_NODES = 8;
// Two faces whose normals differ by more at their edge are two sides of the solids (radians, 20 degrees), where the
// skin was not read (traces under degree 4) and the model has no fold angle.
constexpr double SIDE_ANGLE = 0.349;
// The least squares of the uniform tractions stop at this share of their first residual, or after this many steps;
// what they leave is read by the second step of the reading, so that their precision enters no resultant.
constexpr double UNIFORM_TOLERANCE = 1e-13;
constexpr std::size_t UNIFORM_STEP_LIMIT = 200;
// A load under this share of the largest of its case is the round-off of the integrals.
constexpr double NEGLIGIBLE_LOAD = 1e-14;

// A point of the rule of a face that carries a traction.
struct FacePoint
{
    double weight = 0.0;                              // of the area of the face on its corners
    std::array<double, MAX_FACE_NODES> shape{};       // the functions of the traction
    std::array<double, 4> corner{};                   // the functions of the corners
    const std::vector<double>* functions = nullptr;   // all the functions of the face (faceFunctions)
    SolidPoint chord{};                               // the point of the grids: Σ_j shape_j X_j
    SolidPoint position{};                            // the point of the surface
};

// A face that carries a traction: its nodes (the corners, then the mid-side grids that have a force), each by its
// place among the grids given, and the mass matrix of its functions.
struct TractionFace
{
    std::size_t face = 0;
    std::size_t nodeCount = 0;
    std::array<std::size_t, MAX_FACE_NODES> nodes{};
    std::array<double, MAX_FACE_NODES * MAX_FACE_NODES> mass{};
    std::vector<FacePoint> points;
    std::size_t side = 0; // the side of the solids it belongs to
    double area = 0.0;
    SolidPoint centre{}; // the mean of the chord points

    [[nodiscard]] double share(std::size_t a) const
    {
        return std::accumulate(mass.begin() + static_cast<std::ptrdiff_t>(a * MAX_FACE_NODES),
                               mass.begin() + static_cast<std::ptrdiff_t>(a * MAX_FACE_NODES + nodeCount), 0.0);
    }
};

// The functions of the traction on a face: linear (bilinear) at the corners, quadratic along the edges whose mid-side
// grid carries a force (`middles[k]` for the edge from corner k), the corners less half the functions of the middles
// beside them (the serendipity functions, whatever middles are there). `corner`: the linear functions at the point.
std::array<double, MAX_FACE_NODES> tractionShape(std::span<const double> corner,
                                                 std::span<const std::optional<std::size_t>> middles)
{
    const std::size_t n = corner.size();
    std::array<double, MAX_FACE_NODES> out{};
    std::copy(corner.begin(), corner.end(), out.begin());
    std::size_t next = n;
    for (std::size_t k = 0; k < n; ++k)
    {
        if (!middles[k])
            continue;
        const std::size_t after = (k + 1) % n;
        double middle = 4.0 * corner[k] * corner[after];
        if (n == 4)
        {
            // 4 σ (1 − σ) along the edge times the function that is 1 on it and 0 on the opposite edge
            const double along = corner[after] + corner[(k + 2) % n];
            middle = 4.0 * along * (1.0 - along) * (corner[k] + corner[after]);
        }
        out[next++] = middle;
        out[k] -= 0.5 * middle;
        out[after] -= 0.5 * middle;
    }
    return out;
}

// The length of X_s × X_t of the face on its corners at the point c of its rule (faceWeights: a triangle in (L1, L2),
// a quadrilateral in (s, t)).
double cornerMeasure(std::span<const SolidPoint> x, const std::array<double, 2>& c)
{
    if (x.size() == 3)
        return norm3(cross3(sub3(x[1], x[0]), sub3(x[2], x[0])));
    const SolidPoint along = add3(scl3(sub3(x[1], x[0]), 1.0 - c[1]), scl3(sub3(x[2], x[3]), c[1]));
    const SolidPoint across = add3(scl3(sub3(x[3], x[0]), 1.0 - c[0]), scl3(sub3(x[2], x[1]), c[0]));
    return norm3(cross3(along, across));
}

// The values that all the functions of a face take at the points of the rule: they depend on the order of the numbers
// of its corners only (at most 6 orders of a triangle and 24 of a quadrilateral).
using FunctionTable = std::vector<std::vector<double>>;
const FunctionTable& functionsOf(std::map<std::vector<std::size_t>, FunctionTable>& tables,
                                 std::span<const std::size_t> corners, std::span<const SurfaceRulePoint> rule,
                                 std::size_t traceDegree, std::size_t faceDegree)
{
    std::vector<std::size_t> ranks;
    std::vector<base::EntityId> numbers;
    for (const std::size_t g : corners)
    {
        ranks.push_back(static_cast<std::size_t>(
            std::count_if(corners.begin(), corners.end(), [&](std::size_t other) { return other < g; })));
        numbers.push_back(static_cast<base::EntityId>(ranks.back()));
    }
    const auto [entry, added] = tables.try_emplace(std::move(ranks));
    if (added)
        for (const SurfaceRulePoint& point : rule)
            entry->second.push_back(
                faceFunctions(std::span<const base::EntityId>(numbers), traceDegree, faceDegree, point.point));
    return entry->second;
}

// The uniform traction of each side of the solids that fits the forces best: min Σ_i |f_i − Σ_p a_ip t_p|², a_ip the
// force at grid i of a unit traction on side p, of least ∫ |t|² among the fits (conjugate gradients on the normal
// equations from zero). On the faces of one side the traction is one field; where several sides that carry forces
// meet, the force of a shared grid does not say which part belongs to which side, and this says it as a uniform
// traction on each side would: a block pulled by forces at all its corners is pulled on its two ends, and nothing
// acts on its sides.
std::vector<double> uniformTractions(std::span<const TractionFace> faces, std::span<const double> sideAreas,
                                     std::span<const double> forces)
{
    const std::size_t sides = sideAreas.size();
    // y_p = t_p √A_p
    const auto image = [&](std::span<const double> y, std::span<double> out)
    {
        std::fill(out.begin(), out.end(), 0.0);
        for (const TractionFace& face : faces)
            for (std::size_t a = 0; a < face.nodeCount; ++a)
                out[face.nodes[a]] += face.share(a) * y[face.side] / std::sqrt(sideAreas[face.side]);
    };
    const auto transpose = [&](std::span<const double> r, std::span<double> out)
    {
        std::fill(out.begin(), out.end(), 0.0);
        for (const TractionFace& face : faces)
            for (std::size_t a = 0; a < face.nodeCount; ++a)
                out[face.side] += face.share(a) * r[face.nodes[a]] / std::sqrt(sideAreas[face.side]);
    };
    const auto squared = [](std::span<const double> v)
    { return std::inner_product(v.begin(), v.end(), v.begin(), 0.0); };
    std::vector<double> y(sides, 0.0);
    std::vector<double> residual(forces.begin(), forces.end());
    std::vector<double> gradient(sides);
    transpose(residual, gradient);
    std::vector<double> direction = gradient;
    std::vector<double> step(forces.size());
    double norm = squared(gradient);
    const double stop = UNIFORM_TOLERANCE * UNIFORM_TOLERANCE * norm;
    for (std::size_t k = 0; k < UNIFORM_STEP_LIMIT && norm > stop; ++k)
    {
        image(direction, step);
        const double curvature = squared(step);
        if (!(curvature > 0.0))
            break;
        const double alpha = norm / curvature;
        for (std::size_t p = 0; p < sides; ++p)
            y[p] += alpha * direction[p];
        for (std::size_t i = 0; i < residual.size(); ++i)
            residual[i] -= alpha * step[i];
        transpose(residual, gradient);
        const double next = squared(gradient);
        const double beta = next / norm;
        norm = next;
        for (std::size_t p = 0; p < sides; ++p)
            direction[p] = gradient[p] + beta * direction[p];
    }
    for (std::size_t p = 0; p < sides; ++p)
        y[p] /= std::sqrt(sideAreas[p]);
    return y;
}

} // namespace

// The sides of the solids among the faces `faces` (indices): the sets of faces joined across the edges that the skin
// has smooth.
std::vector<std::size_t> SolidPart::sidesOf(std::span<const std::size_t> faces) const
{
    std::map<EdgeKey, std::vector<std::size_t>> facesOfEdge;
    for (std::size_t i = 0; i < faces.size(); ++i)
    {
        const SolidPartFace& face = m_faces[faces[i]];
        for (std::size_t k = 0; k < face.count; ++k)
            facesOfEdge[EdgeKey::of(face.grids[k], face.grids[(k + 1) % face.count])].push_back(i);
    }
    const std::span<const SolidPoint> x = m_input.gridPositions;
    const auto normalOf = [&](std::size_t i)
    {
        const SolidPartFace& face = m_faces[faces[i]];
        const SolidPoint& x0 = x[face.grids[0]];
        return face.count == 3 ? unit3(cross3(sub3(x[face.grids[1]], x0), sub3(x[face.grids[2]], x0)))
                               : unit3(cross3(sub3(x[face.grids[2]], x0), sub3(x[face.grids[3]], x[face.grids[1]])));
    };
    const auto isSmooth = [&](const EdgeKey& edge, std::size_t i, std::size_t j)
    {
        if (const auto state = m_skinStates.find(edge); state != m_skinStates.end())
            return state->second.state == EdgeState::Smooth;
        // The senses of the normals are free: two faces back to back across an edge are no case of the skin.
        const double sine = norm3(cross3(normalOf(i), normalOf(j)));
        return sine <= std::sin(m_input.foldAngle.value_or(SIDE_ANGLE));
    };
    std::vector<std::size_t> side(faces.size());
    std::iota(side.begin(), side.end(), std::size_t{0});
    const auto rootOf = [&](std::size_t i)
    {
        while (side[i] != i)
        {
            side[i] = side[side[i]];
            i = side[i];
        }
        return i;
    };
    for (const auto& [edge, both] : facesOfEdge)
        if (both.size() == 2 && isSmooth(edge, both[0], both[1]))
            side[rootOf(both[0])] = rootOf(both[1]);
    std::map<std::size_t, std::size_t> numberOf;
    std::vector<std::size_t> out;
    for (std::size_t i = 0; i < faces.size(); ++i)
        out.push_back(numberOf.try_emplace(rootOf(i), numberOf.size()).first->second);
    return out;
}

SolidFaceForces SolidPart::forcesOverFaces(std::span<const std::size_t> grids,
                                           std::span<const std::vector<SolidPoint>> cases,
                                           std::span<const SolidPoint> moves) const
{
    SolidFaceForces out;
    out.isTaken.assign(grids.size(), false);
    out.loads.resize(cases.size());
    std::map<std::size_t, std::size_t> placeOf; // of each grid given
    for (std::size_t i = 0; i < grids.size(); ++i)
        placeOf.emplace(grids[i], i);
    const auto positionOf = [&](std::size_t grid)
    {
        const SolidPoint& x = m_input.gridPositions[grid];
        const auto found = moves.empty() ? placeOf.end() : placeOf.find(grid);
        return found == placeOf.end() ? x : add3(x, moves[found->second]);
    };

    // the faces of the skin whose corners are all given
    std::vector<std::size_t> read;
    for (const std::size_t grid : grids)
    {
        const auto around = m_skinFacesOfGrid.find(grid);
        if (around == m_skinFacesOfGrid.end())
            continue;
        for (const std::size_t f : around->second)
        {
            const std::span<const std::size_t> corners = m_faces[f].view();
            if (std::all_of(corners.begin(), corners.end(), [&](std::size_t g) { return placeOf.contains(g); }))
                read.push_back(f);
        }
    }
    std::sort(read.begin(), read.end());
    read.erase(std::unique(read.begin(), read.end()), read.end());
    if (read.empty())
        return out;
    out.faceCount = read.size();

    const std::size_t perEdge = edgeFunctionCount(m_traceDegree);
    std::array<std::vector<SurfaceRulePoint>, 2> rules;
    std::array<std::map<std::vector<std::size_t>, FunctionTable>, 2> tables;
    const std::vector<std::size_t> sides = sidesOf(read);
    std::vector<TractionFace> faces;
    faces.reserve(read.size());
    for (std::size_t r = 0; r < read.size(); ++r)
    {
        const SolidPartFace& face = m_faces[read[r]];
        const std::size_t nf = face.count;
        TractionFace loaded;
        loaded.face = read[r];
        loaded.side = sides[r];
        std::array<SolidPoint, MAX_FACE_NODES> x{};
        std::array<std::optional<std::size_t>, 4> middles;
        std::array<const SolidPartEdge*, 4> edges{};
        for (std::size_t k = 0; k < nf; ++k)
        {
            loaded.nodes[k] = placeOf.at(face.grids[k]);
            x[k] = positionOf(face.grids[k]);
            edges[k] = &m_edges[m_edgeIndex.at(EdgeKey::of(face.grids[k], face.grids[(k + 1) % nf]))];
        }
        loaded.nodeCount = nf;
        for (std::size_t k = 0; k < nf; ++k)
        {
            const std::size_t middle = edges[k]->midSideGrid;
            const auto place = middle == NO_MID_SIDE_GRID ? placeOf.end() : placeOf.find(middle);
            if (place == placeOf.end())
                continue;
            middles[k] = middle;
            loaded.nodes[loaded.nodeCount] = place->second;
            x[loaded.nodeCount++] = positionOf(middle);
        }
        const std::size_t shape = nf == 3 ? 0 : 1;
        if (rules[shape].empty())
            rules[shape] = faceRule(nf, m_traceDegree + FACE_LOAD_EXTRA_POINTS);
        const FunctionTable& functions =
            functionsOf(tables[shape], face.view(), rules[shape], m_traceDegree, m_faceDegree);
        for (std::size_t q = 0; q < rules[shape].size(); ++q)
        {
            FacePoint point;
            point.functions = &functions[q];
            for (std::size_t k = 0; k < nf; ++k)
                point.corner[k] = functions[q][k];
            point.weight =
                rules[shape][q].weight * cornerMeasure(std::span<const SolidPoint>(x).first(nf), rules[shape][q].point);
            point.shape = tractionShape(std::span<const double>(point.corner).first(nf),
                                        std::span<const std::optional<std::size_t>>(middles).first(nf));
            for (std::size_t a = 0; a < loaded.nodeCount; ++a)
            {
                point.chord = add3(point.chord, scl3(x[a], point.shape[a]));
                for (std::size_t b = 0; b < loaded.nodeCount; ++b)
                    loaded.mass[a * MAX_FACE_NODES + b] += point.weight * point.shape[a] * point.shape[b];
            }
            // the surface: its corners, its edges, its own functions
            for (std::size_t k = 0; k < nf; ++k)
            {
                point.position = add3(point.position, scl3(x[k], point.corner[k]));
                for (std::size_t n = 0; n < perEdge && n < edges[k]->geometry.size(); ++n)
                    point.position =
                        add3(point.position, scl3(edges[k]->geometry[n], functions[q][nf + k * perEdge + n]));
            }
            for (std::size_t m = 0; m < face.geometry.size(); ++m)
                point.position = add3(point.position, scl3(face.geometry[m], functions[q][nf + nf * perEdge + m]));
            loaded.area += point.weight;
            loaded.centre = add3(loaded.centre, scl3(point.chord, point.weight));
            loaded.points.push_back(point);
        }
        loaded.centre = scl3(loaded.centre, 1.0 / loaded.area);
        for (std::size_t a = 0; a < loaded.nodeCount; ++a)
            out.isTaken[loaded.nodes[a]] = true;
        faces.push_back(std::move(loaded));
    }

    // The traction values: one per grid, Σ_j M_ij q_j = f_i, with the uniform tractions of the sides taken out first
    // where several sides are loaded.
    std::vector<double> diagonal(grids.size(), 1.0); // 1 where no face is read: the equation q = 0
    for (std::size_t i = 0; i < grids.size(); ++i)
        if (out.isTaken[i])
            diagonal[i] = 0.0;
    std::vector<double> sideAreas(*std::max_element(sides.begin(), sides.end()) + 1, 0.0);
    for (const TractionFace& face : faces)
    {
        sideAreas[face.side] += face.area;
        for (std::size_t a = 0; a < face.nodeCount; ++a)
            diagonal[face.nodes[a]] += face.mass[a * MAX_FACE_NODES + a];
    }
    const auto multiply = [&](std::span<const double> x, std::span<double> y)
    {
        for (std::size_t i = 0; i < y.size(); ++i)
            y[i] = out.isTaken[i] ? 0.0 : x[i];
        for (const TractionFace& face : faces)
            for (std::size_t a = 0; a < face.nodeCount; ++a)
                for (std::size_t b = 0; b < face.nodeCount; ++b)
                    y[face.nodes[a]] += face.mass[a * MAX_FACE_NODES + b] * x[face.nodes[b]];
    };
    // A load by its unknown: 0 for a grid and 1 for an entity, the index, the component (SolidLocalUnknown).
    using LoadKey = std::array<std::size_t, 3>;
    // The loads of the traction of one face. The forces act at the grids, the traction on the surface between them:
    // on a curved face the moment of the two differs by ∫ (x − x_c) × q, x_c the point of the grids (Σ_j N_j X_j) and
    // x that of the surface. The traction α × (x_c − its mean), which has no resultant force, gives it back.
    const auto addTraction = [&](const TractionFace& face, const std::array<std::vector<double>, COMPONENTS>& uniform,
                                 const std::array<std::vector<double>, COMPONENTS>& values,
                                 std::map<LoadKey, double>& sums)
    {
        std::vector<SolidPoint> traction;
        traction.reserve(face.points.size());
        SolidPoint missing{};
        base::Mat3 turning{};
        for (const FacePoint& point : face.points)
        {
            SolidPoint q{};
            for (std::size_t c = 0; c < COMPONENTS; ++c)
            {
                q[c] = uniform[c][face.side];
                for (std::size_t a = 0; a < face.nodeCount; ++a)
                    q[c] += point.shape[a] * values[c][face.nodes[a]];
            }
            traction.push_back(q);
            missing = add3(missing, scl3(cross3(sub3(point.chord, point.position), q), point.weight));
            const SolidPoint arm = sub3(point.position, face.centre);
            const SolidPoint chordArm = sub3(point.chord, face.centre);
            for (std::size_t i = 0; i < COMPONENTS; ++i)
                for (std::size_t j = 0; j < COMPONENTS; ++j)
                    turning(i, j) +=
                        point.weight * ((i == j ? dot3(arm, chordArm) : 0.0) - chordArm[i] * arm[j]);
        }
        const base::Mat3 inverse = base::inverse(turning);
        SolidPoint alpha{};
        for (std::size_t i = 0; i < COMPONENTS; ++i)
            for (std::size_t j = 0; j < COMPONENTS; ++j)
                alpha[i] += inverse(i, j) * missing[j];
        const SolidPartFace& grids = m_faces[face.face];
        const std::size_t nf = grids.count;
        for (std::size_t p = 0; p < face.points.size(); ++p)
        {
            const FacePoint& point = face.points[p];
            const SolidPoint q = scl3(add3(traction[p], cross3(alpha, sub3(point.chord, face.centre))), point.weight);
            const std::vector<double>& f = *point.functions;
            for (std::size_t c = 0; c < COMPONENTS; ++c)
            {
                for (std::size_t k = 0; k < nf; ++k)
                {
                    sums[{0, grids.grids[k], c}] += f[k] * q[c];
                    const std::size_t edge =
                        m_edgeIndex.at(EdgeKey::of(grids.grids[k], grids.grids[(k + 1) % nf]));
                    if (m_edgeEntities[edge])
                        for (std::size_t n = 0; n < perEdge; ++n)
                            sums[{1, *m_edgeEntities[edge], COMPONENTS * n + c}] += f[nf + k * perEdge + n] * q[c];
                }
                if (m_faceEntities[face.face])
                    for (std::size_t m = 0; m < grids.geometry.size(); ++m)
                        sums[{1, *m_faceEntities[face.face], COMPONENTS * m + c}] += f[nf + nf * perEdge + m] * q[c];
            }
        }
    };
    for (std::size_t i = 0; i < cases.size(); ++i)
    {
        std::array<std::vector<double>, COMPONENTS> uniform; // by side
        std::array<std::vector<double>, COMPONENTS> values;  // by grid given
        for (std::size_t c = 0; c < COMPONENTS; ++c)
        {
            std::vector<double> rhs(grids.size(), 0.0);
            for (std::size_t g = 0; g < grids.size(); ++g)
                if (out.isTaken[g])
                    rhs[g] = cases[i][g][c];
            uniform[c].assign(sideAreas.size(), 0.0);
            if (sideAreas.size() > 1)
                uniform[c] = uniformTractions(faces, sideAreas, rhs);
            for (const TractionFace& face : faces)
                for (std::size_t a = 0; a < face.nodeCount; ++a)
                    rhs[face.nodes[a]] -= face.share(a) * uniform[c][face.side];
            values[c] = solveMassSystem(multiply, diagonal, rhs);
        }
        std::map<LoadKey, double> sums;
        for (const TractionFace& face : faces)
            addTraction(face, uniform, values, sums);
        // what is left of the resultants' round-off is no load
        double largest = 0.0;
        for (const auto& [key, value] : sums)
            largest = std::max(largest, std::fabs(value));
        for (const auto& [key, value] : sums)
            if (std::fabs(value) > NEGLIGIBLE_LOAD * largest)
                out.loads[i].push_back({{key[0] == 0, key[1], key[2]}, value});
    }
    return out;
}

} // namespace oos::elements::mixedHybrid
