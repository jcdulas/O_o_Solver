#include "SurfaceReconstruction.hpp"

#include "oos/base/errors/InternalError.hpp"
#include "oos/base/threading/ParallelFor.hpp"
#include "oos/elements/mixedHybrid/core/DenseDecompositions.hpp"
#include "oos/elements/mixedHybrid/core/Matrix.hpp"

#include <algorithm>
#include <cmath>
#include <set>

namespace oos::elements::mixedHybrid::detail
{

namespace
{

// Below this squared sine of the angle of three grids (relative to the product of the squared lengths) they are on a
// straight line: no circle.
constexpr double STRAIGHT_LINE_TOLERANCE = 1e-24;
// Below this sine of the angle of two boundary edges (relative to the product of their lengths) the boundary is
// straight at a grid.
constexpr double STRAIGHT_BOUNDARY_TOLERANCE = 1e-9;
// Below this norm the cross product of the two line tangents of an element at a grid gives no normal.
constexpr double PARALLEL_TANGENTS = 1e-12;
// The elements, or the sites, one task of the agreement of the normals reads (tens of microseconds each).
constexpr std::size_t AGREEMENT_PIECE = 16;
// Gauss-Newton iterations of a fan normal on the unit sphere.
constexpr int FAN_NORMAL_ITERATIONS = 12;
// The highest level of the conditions of a fan normal (see fanNormalAt).
constexpr std::size_t LAST_FAN_LEVEL = 4;
// The agreement of the normals of the triangles (relaxTriangleNormals). The variance (a squared angle) added to that
// of every condition: under 0.1 milliradian a condition is held exact.
constexpr double AGREEMENT_CONDITION_VARIANCE = 1e-8;
// The variance given to the tangent of a mesh line too short to measure its own (normalAgreement): 0.1 radian.
constexpr double AGREEMENT_UNMEASURED_LINE_VARIANCE = 1e-2;
// Below what a condition leaves (radians), the first normals meet it to the round-off: when all do, they are kept.
constexpr double AGREEMENT_MET = 1e-12;
// A first normal is replaced when the agreement moves it by more than this many times the lower quartile of the
// moves of the sites around it, those within this many chords (usualMoves), and by more than AGREEMENT_MOVED
// (radians), under which a normal has not moved. The quartile, not the median: around a moved grid most normals of a
// small mesh are spoiled, and a quarter that do not move at all is enough to say that the chords are exact there.
// Measured on meshes of 4 x 4 to 32 x 32 cells without a moved grid, where nothing is to be replaced: the largest
// move is 7 times that quartile on a doubly sinusoidal surface and 16 to 17 on a torus (30 with elements that
// turn by 22.5 degrees), at the grids of the outline, whose chords are all on one side. Around a grid moved so that
// a triangle takes an angle of 152 degrees it is 90 to 500 times on that torus, and the quartile is zero on a
// cylinder and on a sphere.
constexpr double AGREEMENT_OUTLIER = 40.0;
constexpr std::size_t AGREEMENT_NEIGHBOURHOOD = 5;
constexpr double AGREEMENT_MOVED = 1e-9;
// The Gauss-Newton steps: the conditions are linear in the normals but for their unit length, and a step that moves
// no normal by more than the tolerance (radians) ends them.
constexpr int AGREEMENT_STEPS = 8;
constexpr double AGREEMENT_STEP_TOLERANCE = 1e-13;
// The conjugate gradients of a step: the reduction asked of the preconditioned gradient, and a bound of the
// iterations.
constexpr double AGREEMENT_SOLVE_TOLERANCE = 1e-12;
constexpr int AGREEMENT_SOLVE_ITERATIONS = 2000;
// The coefficients of the quadric fitted at a grid, and the least number of other grids it needs.
constexpr std::size_t QUADRIC_COEFFICIENTS = 8;
constexpr std::size_t QUADRIC_LEAST_GRIDS = 9;
// The relative norm below which a column of the fit is left out (a plane), and the ridge of its normal equations.
constexpr double QUADRIC_COLUMN_TOLERANCE = 1e-14;
constexpr double QUADRIC_RIDGE = 1e-12;
// The variance added to the residual of the fit: a perfect fit is still known to the round-off.
constexpr double QUADRIC_VARIANCE_FLOOR = 1e-20;
// Above this share of a slope of the fit in a combination of its coefficients that its grids do not determine, the
// fit says nothing of the normal (fitAt): the ridge times the variance of the slope in the scaled normal equations,
// which is the ridge over the smallest eigenvalue of those equations for a slope along its vector. Measured on meshes
// of a cylinder along its lines: the smallest pivot of the scaled normal equations is 1e-2 or more inside the mesh
// (a share of 1e-10 at most) and 2e-12 to 7e-12, the ridge itself, at the grids next to a corner of the outline (a
// share of the order of 0.1): the limit is far from both.
constexpr double QUADRIC_UNDETERMINED_SHARE = 1e-6;
// Guards of divisions whose terms may all vanish.
constexpr double TINY = 1e-300;
// An open fan of three quadrilaterals at a grid is a mesh transition on a boundary that goes straight on when the
// corners of its elements there add up to less than this angle (half a turn, against three quarters of a turn at a
// re-entrant corner): the middle of the two.
constexpr double STRAIGHT_FAN_LIMIT = 1.25 * 3.14159265358979323846;
// The quadrilaterals of the fan of a mesh transition on a boundary.
constexpr std::size_t TRANSITION_FAN_SIZE = 3;

// A seed direction not along n: x, unless n is near x.
Vector3 seedAcross(const Vector3& n)
{
    return std::abs(n[0]) < 0.6 ? Vector3{1.0, 0.0, 0.0} : Vector3{0.0, 1.0, 0.0};
}

// The position of grid g among the grids of a shell.
std::size_t cornerOf(const ShellCorners& shell, std::size_t g)
{
    for (std::size_t k = 0; k < shell.count; ++k)
        if (shell.grids[k] == g)
            return k;
    throw base::InternalError("mesh reading: grid not in the element");
}

// The grids next to grid g in a shell: the next one, then the previous one.
std::array<std::size_t, 2> neighboursIn(const ShellCorners& shell, std::size_t g)
{
    const std::size_t nv = shell.count;
    const std::size_t p = cornerOf(shell, g);
    return {shell.grids[(p + 1) % nv], shell.grids[(p + nv - 1) % nv]};
}

void pushUnique(std::vector<std::size_t>& list, std::size_t value)
{
    if (std::find(list.begin(), list.end(), value) == list.end())
        list.push_back(value);
}

Vector3 negated(const Vector3& v)
{
    return scl3(v, -1.0);
}

} // namespace

SurfaceReconstruction::SurfaceReconstruction(const MeshReadingInput& input, const Topology& topology,
                                             base::ThreadPool* pool)
    : m_input(input), m_topology(topology), m_pool(pool != nullptr && pool->threadCount() > 1 ? pool : nullptr)
{
    for (std::size_t e = 0; e < topology.edges.size(); ++e)
    {
        if (topology.edgeElements[e].empty())
            continue;
        m_nodeEdges[topology.edges[e].lower].push_back(e);
        m_nodeEdges[topology.edges[e].higher].push_back(e);
    }
    for (const ShellCorners& corners : input.shells)
        m_hasTriangles = m_hasTriangles || corners.count == 3;
    const bool isShared = m_pool != nullptr;
    m_candidates.share(isShared);
    m_continuation.share(isShared);
    m_tangent.share(isShared);
    m_lineTangent.share(isShared);
    m_branch.share(isShared);
    m_tangentUncertainty.share(isShared);
    m_fits.share(isShared);
    m_reversesTurn.share(isShared);
    m_tangentVariance.share(isShared);
    m_section.share(isShared);
    m_fitGrids.share(isShared);
    m_fans.share(isShared);
    m_fanNormals.share(isShared);
}

void SurfaceReconstruction::releaseCaches()
{
    using Slices = ByGridPair<double>;
    base::parallelFor(m_pool, Slices::SLICES, 1,
                      [&](std::size_t begin, std::size_t end)
                      {
                          for (std::size_t slice = begin; slice < end; ++slice)
                          {
                              m_candidates.releaseSlice(slice);
                              m_continuation.releaseSlice(slice);
                              m_tangent.releaseSlice(slice);
                              m_lineTangent.releaseSlice(slice);
                              m_branch.releaseSlice(slice);
                              m_tangentUncertainty.releaseSlice(slice);
                              m_fits.releaseSlice(slice);
                              m_reversesTurn.releaseSlice(slice);
                              m_tangentVariance.releaseSlice(slice);
                              m_section.releaseSlice(slice);
                              m_fitGrids.releaseSlice(slice);
                              m_fans.releaseSlice(slice);
                              m_fanNormals.releaseSlice(slice);
                          }
                      });
}

const std::vector<std::size_t>& SurfaceReconstruction::elementsOf(std::size_t a, std::size_t b) const
{
    return m_topology.edgeElements[m_topology.indexOf(a, b)];
}

const Vector3* SurfaceReconstruction::sectionNormal(std::size_t a, std::size_t b) const
{
    return m_section.find({a, b});
}

// The grid d of element e such that a − d is its other edge at grid a.
// Reference: Reconstruction::other.
std::size_t SurfaceReconstruction::other(std::size_t e, std::size_t a, std::size_t b) const
{
    const std::array<std::size_t, 2> next = neighboursIn(shell(e), a);
    return next[0] == b ? next[1] : next[0];
}

// The element that element e is smooth with across its edge a − d (Topology::partners): the other element of a
// smooth edge of two; at a junction of more, the element that faces it; none across a sharp edge, where each side
// ends. Across a raw edge the two elements keep each other, and the callers ask isRaw.
// Reference: Reconstruction::facing (which has no sharp edge).
std::optional<std::size_t> SurfaceReconstruction::facing(std::size_t e, std::size_t a, std::size_t d) const
{
    const std::map<std::size_t, std::size_t>& partners = m_topology.partners[m_topology.indexOf(a, d)];
    const auto it = partners.find(e);
    if (it == partners.end())
        return std::nullopt;
    return it->second;
}

// Reference: Reconstruction::has_triangle.
bool SurfaceReconstruction::hasTriangle(std::size_t a) const
{
    const auto it = m_nodeEdges.find(a);
    if (it == m_nodeEdges.end())
        return false;
    for (const std::size_t e : it->second)
        for (const std::size_t el : m_topology.edgeElements[e])
            if (shell(el).count == 3)
                return true;
    return false;
}

// Reference: Reconstruction::triangle_edge.
bool SurfaceReconstruction::triangleEdge(std::size_t a, std::size_t b) const
{
    for (const std::size_t el : elementsOf(a, b))
        if (shell(el).count == 3)
            return true;
    return false;
}

// The elements around grid a from element e away from its edge a − b, each with the grid of its far edge at a, and
// whether the walk came back to edge a − b (a closed fan) or met the boundary of the mesh.
// Reference: Reconstruction::ring.
std::pair<std::vector<SurfaceReconstruction::RingStep>, bool> SurfaceReconstruction::ring(std::size_t e, std::size_t a,
                                                                                          std::size_t b)
{
    const auto edgesAtA = m_nodeEdges.find(a);
    const std::size_t limit = (edgesAtA == m_nodeEdges.end() ? 0 : edgesAtA->second.size()) + 1;
    std::vector<RingStep> out{{e, other(e, a, b)}};
    while (true)
    {
        const auto [el, far] = out.back();
        if (far == b)
            return {out, true};
        const std::optional<std::size_t> f = facing(el, a, far);
        if (!f || out.size() >= limit)
            return {out, false};
        out.emplace_back(*f, other(*f, a, far));
    }
}

// The grids c such that edge a − c continues edge a → b at a, each with "the continuation is smooth".
//
// Between quadrilaterals the edge that continues a → b is the one across one quadrilateral on each side: a
// quadrilateral is a quarter of a turn.
//
// At a grid that a triangle has, nothing says what part of a turn a triangle is. Inside the mesh the edge that
// continues a → b is then the one that faces it: the edge at a whose chord is the most opposite to that of a → b,
// when a → b is the most opposite to it too (no threshold). An edge that no edge faces back ends there. On the
// boundary of the mesh only the boundary goes on, from one boundary edge to the other, unless the grid has a single
// element, or two triangles and nothing else: nothing tells a corner cut by a diagonal from a straight boundary with
// two triangles, and a corner is the safe reading. The other lines end on the boundary.
// A side of a junction or of the outline that has quadrilaterals only at a is read as between quadrilaterals, whatever
// the other sides have (not in the reference, which took the boundary rule there and rounded a re-entrant corner of
// three quadrilaterals beside a triangle of another surface).
// Reference: Reconstruction::candidates (cached: a function of the mesh alone).
const std::map<std::size_t, bool>& SurfaceReconstruction::candidates(std::size_t a, std::size_t b)
{
    if (const std::map<std::size_t, bool>* kept = m_candidates.find({a, b}))
        return *kept;
    return m_candidates.keep({a, b}, candidatesAt(a, b));
}

// The corner angle of element e at its grid a.
double SurfaceReconstruction::cornerAngle(std::size_t e, std::size_t a) const
{
    const std::array<std::size_t, 2> next = neighboursIn(shell(e), a);
    const Vector3 u = unit3(sub3(position(next[0]), position(a)));
    const Vector3 v = unit3(sub3(position(next[1]), position(a)));
    return std::acos(std::clamp(dot3(u, v), -1.0, 1.0));
}

// Edge a − b of quadrilateral e at a mesh transition on a boundary that goes straight on, or nothing.
//
// A quadrilateral is a quarter of a turn where the mesh is regular. Three quadrilaterals between two edges that no
// element faces across (the outline of the mesh, or a junction seen from one of its sides) are then three quarters of
// a turn, a re-entrant corner: each of the two edges goes on into the mesh. The same three quadrilaterals are also
// what a mesh transition leaves on a straight boundary (two elements becoming one), where the boundary goes on and
// the two lines inside end. The mesh alone does not tell them apart; the corners of the three elements do: half a
// turn there, three quarters at the corner (STRAIGHT_FAN_LIMIT). Read as a corner, a transition on a junction line
// bends the straight junction towards the mesh line inside (found on a rib under a skin: seven times too stiff).
// This rule is not in the reference.
//
// `goesOnTo`: the grid of the other end edge of the fan when a − b is one of them; nothing for a line inside the
// fan, which ends at a. `smooth`: no raw edge is crossed on the way.
std::optional<SurfaceReconstruction::TransitionEdge> SurfaceReconstruction::transitionEdge(std::size_t e,
                                                                                           std::size_t a,
                                                                                           std::size_t b)
{
    // the fan: from e away from a − b, and from the element that faces e across a − b the other way
    const std::pair<std::vector<RingStep>, bool> forward = ring(e, a, b);
    if (forward.second)
        return std::nullopt;
    std::vector<RingStep> backward;
    if (const std::optional<std::size_t> f = facing(e, a, b))
    {
        std::pair<std::vector<RingStep>, bool> walk = ring(*f, a, b);
        if (walk.second)
            return std::nullopt;
        backward = std::move(walk.first);
    }
    if (forward.first.size() + backward.size() != TRANSITION_FAN_SIZE)
        return std::nullopt;
    std::vector<RingStep> fan = forward.first;
    fan.insert(fan.end(), backward.begin(), backward.end());
    double angle = 0.0;
    for (const RingStep& step : fan)
    {
        if (shell(step.first).count != 4)
            return std::nullopt;
        angle += cornerAngle(step.first, a);
    }
    if (angle >= STRAIGHT_FAN_LIMIT)
        return std::nullopt;
    TransitionEdge out;
    if (!backward.empty())
        return out; // a line inside the fan
    out.goesOnTo = forward.first.back().second;
    out.smooth = true;
    for (std::size_t m = 0; m + 1 < forward.first.size(); ++m)
        out.smooth = out.smooth && !isRaw(a, forward.first[m].second);
    return out;
}

std::map<std::size_t, bool> SurfaceReconstruction::candidatesAt(std::size_t a, std::size_t b)
{
    std::map<std::size_t, bool> found;
    // a declared line replaces the rules below for this edge at this grid: it goes on into the edges named, smoothly
    if (const auto declared = m_input.declaredLines.find({a, b}); declared != m_input.declaredLines.end())
    {
        for (const std::size_t c : declared->second)
            found.emplace(c, true);
        return found;
    }
    const std::vector<std::size_t>& es = elementsOf(a, b);
    if (!hasTriangle(a))
    {
        for (const std::size_t e : es)
        {
            if (const std::optional<TransitionEdge> transition = transitionEdge(e, a, b))
            {
                if (transition->goesOnTo)
                {
                    bool& entry = found.try_emplace(*transition->goesOnTo, false).first->second;
                    entry = entry || transition->smooth;
                }
                continue;
            }
            const std::size_t dd = other(e, a, b);
            if (const std::optional<std::size_t> f = facing(e, a, dd))
            {
                const std::size_t c = other(*f, a, dd);
                // the line goes on through a only if the edge it crosses there is smooth
                const bool smooth = !isRaw(a, dd);
                bool& entry = found.try_emplace(c, false).first->second;
                entry = entry || smooth;
            }
        }
        // The skin of solids says at which grids its boundary lines turn a corner (throughGrids): a boundary line does
        // not go on into the next one there, whatever the count of quadrilaterals between them. It may still go on
        // inside the skin (a re-entrant corner). Not in the reference, which reads the declared grids where the grid
        // has a triangle only: the facets of a faceted skin kept curved edges.
        if (m_input.throughGrids && es.size() == 1 && !m_input.throughGrids->contains(a))
            std::erase_if(found, [&](const auto& entry) { return elementsOf(a, entry.first).size() == 1; });
        return found;
    }
    for (const std::size_t e : es)
    {
        // the edge bounds the surface on the side of e: the outline, a sharp edge, or a junction where no element
        // faces e
        const bool boundary = !facing(e, a, b);
        const std::pair<std::vector<RingStep>, bool> walk = ring(e, a, b);
        const std::vector<RingStep>& steps = walk.first;
        const bool closed = walk.second;
        std::size_t quadrilaterals = 0;
        for (const RingStep& r : steps)
            if (shell(r.first).count == 4)
                ++quadrilaterals;
        const std::size_t triangles = steps.size() - quadrilaterals;
        // the edges crossed before reaching the far edge of element i are all smooth
        const auto smoothUpTo = [&](std::size_t i)
        {
            for (std::size_t m = 0; m < i; ++m)
                if (isRaw(a, steps[m].second))
                    return false;
            return true;
        };
        std::optional<std::size_t> step;
        // Quadrilaterals only on this side of a junction or of the outline (the triangle of the grid is elsewhere):
        // as at a grid without triangle, across two of them, a re-entrant corner of three quadrilaterals included
        // (the boundary rule below would round it), a mesh transition on a straight boundary apart. The skin of
        // solids keeps its declared grids on its boundary.
        if (triangles == 0 && (closed || !m_input.throughGrids))
        {
            if (const std::optional<TransitionEdge> transition = transitionEdge(e, a, b))
            {
                if (transition->goesOnTo)
                {
                    bool& entry = found.try_emplace(*transition->goesOnTo, false).first->second;
                    entry = entry || transition->smooth;
                }
                continue;
            }
            if (steps.size() >= 2)
                step = 1;
        }
        else if (closed)
        {
            const auto direction = [&](std::size_t h) { return unit3(sub3(position(h), position(a))); };
            // the most opposite edge at a (the lowest grid number of two equal ones)
            const auto opposite = [&](std::size_t h) -> std::optional<std::size_t>
            {
                const Vector3 dh = direction(h);
                std::optional<std::size_t> best;
                double bestDot = 0.0;
                for (const RingStep& r : steps)
                {
                    const std::size_t c = r.second;
                    if (c == h)
                        continue;
                    const double dc = dot3(dh, direction(c));
                    if (!best || dc < bestDot || (dc == bestDot && c < *best))
                    {
                        best = c;
                        bestDot = dc;
                    }
                }
                return best;
            };
            const std::optional<std::size_t> c = opposite(b);
            if (c && opposite(*c) == b)
                for (std::size_t i = 0; i < steps.size(); ++i)
                    if (steps[i].second == *c)
                    {
                        step = i;
                        break;
                    }
        }
        else if (boundary)
        {
            // the boundary goes on through a when the declared through grids say so, else when the elements at a
            // make more than a corner (3 per quadrilateral, 2 per triangle: at least 5)
            const bool goesOn =
                m_input.throughGrids ? m_input.throughGrids->contains(a) : 3 * quadrilaterals + 2 * triangles >= 5;
            if (goesOn)
                step = steps.size() - 1;
        }
        if (step && steps[*step].second != b)
        {
            const bool smooth = smoothUpTo(*step);
            bool& entry = found.try_emplace(steps[*step].second, false).first->second;
            entry = entry || smooth;
        }
    }
    return found;
}

// The mesh line of edge a − b says something of its tangent at a: the line goes on at a, or ends there and goes on
// at b.
// Reference: Reconstruction::informed.
bool SurfaceReconstruction::informed(std::size_t a, std::size_t b)
{
    const Continuation c = continuation(a, b);
    return c.smooth || (c.openEnd && continuation(b, a).smooth);
}

// The grid before a on the mesh line of edge a → b, when the line continues there smoothly and without branching.
// Reference: Reconstruction::previous.
std::optional<std::size_t> SurfaceReconstruction::previous(std::size_t a, std::size_t b)
{
    const std::map<std::size_t, bool>& found = candidates(a, b);
    std::vector<std::size_t> smooth;
    for (const auto& [c, s] : found)
        if (s && c != b)
            smooth.push_back(c);
    if (smooth.size() == 1 && found.size() == 1)
        return smooth[0];
    return std::nullopt;
}

// The circle through three consecutive grids of a mesh line (in that order): its curvature, its centre and its
// binormal T × N, from the circumcentre
//   o = [(q·q) (n × p) + (p·p) (q × n)] / (2 |n|²),   p = x0 − x1, q = x2 − x1, n = p × q,
// relative to x1. None on a straight line.
// Reference: Reconstruction::circle.
std::optional<SurfaceReconstruction::Circle> SurfaceReconstruction::circle(const Vector3& x0, const Vector3& x1,
                                                                           const Vector3& x2)
{
    const Vector3 p = sub3(x0, x1);
    const Vector3 q = sub3(x2, x1);
    const Vector3 n = cross3(p, q);
    const double n2 = dot3(n, n);
    if (n2 <= STRAIGHT_LINE_TOLERANCE * dot3(p, p) * dot3(q, q))
        return std::nullopt;
    const Vector3 o = scl3(add3(scl3(cross3(n, p), dot3(q, q)), scl3(cross3(q, n), dot3(p, p))), 0.5 / n2);
    const Vector3 t = sub3(x2, x0);
    return Circle{1.0 / norm3(o), add3(x1, o), unit3(cross3(t, o))};
}

// The correction of the tangent at a grid for the variation of the curvature along the mesh line. The tangent of the
// circle through three grids of parameters p_j is off by a sixth of the third derivative of the position times the
// product of (p_i − p_j), and the part of that derivative normal to the tangent is dκ/ds N + κ τ B (the Frenet
// formulas). dκ/ds and τ come from the circles through the neighbouring triples: both vanish on a circle whatever the
// spacing, so a circle keeps its exact tangent. `line`: the grids along the line in the direction of the tangent;
// `it`: the index of the grid of the tangent in it; `base`: the three grids of its circle; `product`: that product.
// The derivatives are those, at the grid of the tangent, of the polynomial through the circles of the line: three
// inside a line (centred), two next to a boundary and at an open end.
// Reference: Reconstruction::curvature_variation.
Vector3 SurfaceReconstruction::curvatureVariation(const std::vector<Vector3>& line, std::size_t it,
                                                  const std::array<Vector3, 3>& base, double product)
{
    const std::optional<Circle> own = circle(base[0], base[1], base[2]);
    if (!own)
        return {};
    // the abscissae of the grids, then the circles through the consecutive triples
    std::vector<double> s(line.size(), 0.0);
    for (std::size_t k = 1; k < line.size(); ++k)
        s[k] = s[k - 1] + norm3(sub3(line[k], line[k - 1]));
    struct Sample
    {
        double abscissa;
        double curvature;
        Vector3 binormal;
    };
    std::vector<Sample> samples;
    for (std::size_t m = 1; m + 1 < line.size(); ++m)
    {
        const std::optional<Circle> c = circle(line[m - 1], line[m], line[m + 1]);
        if (c)
            samples.push_back({s[m] - s[it], c->curvature, c->binormal});
        else
            samples.push_back({s[m] - s[it], 0.0, own->binormal});
    }
    // the three samples nearest to the grid of the tangent
    while (samples.size() > 3)
    {
        if (std::abs(samples.front().abscissa) > std::abs(samples.back().abscissa))
            samples.erase(samples.begin());
        else
            samples.pop_back();
    }
    if (samples.size() < 2)
        return {};
    // the weights of the derivative at abscissa 0 of the interpolating polynomial (Lagrange)
    std::vector<double> w;
    if (samples.size() == 2)
    {
        const double h = samples[1].abscissa - samples[0].abscissa;
        w = {-1.0 / h, 1.0 / h};
    }
    else
    {
        const double x0 = samples[0].abscissa;
        const double x1 = samples[1].abscissa;
        const double x2 = samples[2].abscissa;
        w = {(-x1 - x2) / ((x0 - x1) * (x0 - x2)), (-x0 - x2) / ((x1 - x0) * (x1 - x2)),
             (-x0 - x1) / ((x2 - x0) * (x2 - x1))};
    }
    double dk = 0.0;
    Vector3 db{};
    for (std::size_t q = 0; q < samples.size(); ++q)
    {
        dk += w[q] * samples[q].curvature;
        db = add3(db, scl3(samples[q].binormal, w[q]));
    }
    const Vector3 n = unit3(sub3(own->centre, line[it]));
    // dB/ds = −τ N
    const double torsion = -dot3(db, n);
    return scl3(add3(scl3(n, dk), scl3(own->binormal, own->curvature * torsion)), product / 6.0);
}

// How far the circle through the three grids line[mid − 1 .. mid + 1] is from the circles through the neighbouring
// triples of the line, as an angle of the tangent: half the spacing times the difference of the curvatures (and of
// the planes). Zero on a circle; of the second order on a smooth line; of the order of the kink where the line
// zigzags or kinks, including a symmetric kink, where the variation of the curvature read on both sides cancels.
// Reference: Reconstruction::circle_spread.
double SurfaceReconstruction::circleSpread(const std::vector<Vector3>& line, std::size_t mid)
{
    const auto at = [&](std::size_t m) { return circle(line[m - 1], line[m], line[m + 1]); };
    if (mid < 1 || mid + 1 >= line.size())
        return 0.0;
    const std::optional<Circle> base = at(mid);
    const double k0 = base ? base->curvature : 0.0;
    double out = 0.0;
    for (const std::size_t m : {mid - 1, mid + 1})
    {
        if (m < 1 || m + 1 >= line.size())
            continue;
        const std::optional<Circle> neighbour = at(m);
        const double k1 = neighbour ? neighbour->curvature : 0.0;
        const double turn = base && neighbour ? k0 * norm3(sub3(neighbour->binormal, base->binormal)) : 0.0;
        const double h = norm3(sub3(line[m], line[mid]));
        out = std::fmax(out, 0.5 * h * std::sqrt((k1 - k0) * (k1 - k0) + turn * turn));
    }
    return out;
}

// The unit normal of the plane of the boundary of the mesh at grid a, for the mesh line that ends at a along edge
// a → b: the plane through a and its two neighbours on the boundary (through a and the next two grids of the
// boundary at a corner). On a straight boundary every plane through it qualifies: the one whose normal is nearest to
// the tangent t is returned. None when a is not a plain boundary grid.
// Reference: Reconstruction::boundary_plane.
std::optional<Vector3> SurfaceReconstruction::boundaryPlane(std::size_t a, std::size_t b, const Vector3& t)
{
    const auto edgesAtA = m_nodeEdges.find(a);
    if (edgesAtA == m_nodeEdges.end())
        return std::nullopt;
    std::vector<std::size_t> near;
    for (const std::size_t e : edgesAtA->second)
    {
        if (m_topology.edgeElements[e].size() != 1)
            continue;
        const EdgeKey edge = m_topology.edges[e];
        const std::size_t g = edge.lower == a ? edge.higher : edge.lower;
        if (g != b)
            near.push_back(g);
    }
    std::size_t ip = 0;
    std::size_t iq = 0;
    if (near.size() == 2)
    {
        // where the boundary does not go on through a (a corner of the boundary, met by a line that ends there: the
        // diagonal of a triangle), the plane through a and its two neighbours is that of the surface, not one the
        // surface could be symmetric about
        if (!candidates(a, near[0]).contains(near[1]))
            return std::nullopt;
        ip = near[0];
        iq = near[1];
    }
    else if (near.size() == 1)
    {
        const std::optional<std::size_t> before = previous(near[0], a);
        if (!before)
            return std::nullopt;
        ip = near[0];
        iq = *before;
    }
    else
    {
        return std::nullopt;
    }
    const Vector3 d1 = sub3(position(ip), position(a));
    const Vector3 d2 = sub3(position(iq), position(a));
    const Vector3 n = cross3(d1, d2);
    if (norm3(n) > STRAIGHT_BOUNDARY_TOLERANCE * norm3(d1) * norm3(d2))
        return unit3(n);
    const Vector3 l = unit3(sub3(position(iq), position(ip)));
    const Vector3 v = sub3(t, scl3(l, dot3(t, l)));
    if (norm3(v) > 0.0)
        return unit3(v);
    return std::nullopt;
}

// The positions of the grids after b on the mesh line of edge a → b (at most `count`).
// Reference: Reconstruction::chain.
std::vector<Vector3> SurfaceReconstruction::chain(std::size_t a, std::size_t b, std::size_t count)
{
    std::vector<std::size_t> visited{a, b};
    std::vector<Vector3> out;
    while (out.size() < count)
    {
        const std::size_t p = visited[visited.size() - 2];
        const std::size_t q = visited[visited.size() - 1];
        const std::optional<std::size_t> next = previous(q, p);
        if (!next)
            break;
        out.push_back(position(*next));
        visited.push_back(*next);
    }
    return out;
}

// (smooth, tangent, open end) at grid a of edge a → b. The tangent is the mean of the tangents at a of the parabolas
// through c, a, b over the smooth continuations c; where the line branches (a grid shared by three or five elements)
// their spread is its uncertainty.
// Reference: Reconstruction::continuation.
SurfaceReconstruction::Continuation SurfaceReconstruction::continuation(std::size_t a, std::size_t b)
{
    if (const Continuation* kept = m_continuation.find({a, b}))
        return *kept;
    const std::map<std::size_t, bool>& found = candidates(a, b);
    const Vector3 d = sub3(position(b), position(a));
    const double length = norm3(d);
    const Vector3 u = scl3(d, 1.0 / length);
    Vector3 sum{};
    std::vector<Vector3> list;
    for (const auto& [c, smooth] : found)
    {
        if (!smooth || c == b)
            continue;
        const Vector3 dc = sub3(position(c), position(a));
        const double lc = norm3(dc);
        // the tangent of the parabola through c, a, b
        const Vector3 t = unit3(sub3(scl3(u, lc), scl3(dc, length / lc)));
        sum = add3(sum, t);
        list.push_back(t);
    }
    const bool any = !list.empty();
    const Continuation out{any, any ? unit3(sum) : u, found.empty()};
    double spread = 0.0;
    for (const Vector3& t : list)
        spread = std::fmax(spread, norm3(sub3(t, out.tangent)));
    // the spread first: whoever finds the continuation finds its spread
    m_branch.keep({a, b}, spread);
    return m_continuation.keep({a, b}, out);
}

// The unit tangent at grid a of the mesh line of edge a → b.
// Reference: Reconstruction::line_tangent.
Vector3 SurfaceReconstruction::lineTangent(std::size_t a, std::size_t b)
{
    if (const Vector3* kept = m_lineTangent.find({a, b}))
        return *kept;
    const Continuation own = continuation(a, b);
    Vector3 t = own.tangent;
    bool mirrored = false;
    if (!own.smooth && own.openEnd)
    {
        const Continuation back = continuation(b, a);
        if (back.smooth)
        {
            const Vector3 u = unit3(sub3(position(b), position(a)));
            // the mirror image of the tangent at the other end
            t = sub3(back.tangent, scl3(u, 2.0 * dot3(back.tangent, u)));
            mirrored = true;
        }
    }
    t = unit3(t);
    const Vector3 tCircle = t;
    double spread = 0.0;
    const Vector3 xa = position(a);
    const Vector3 xb = position(b);
    if (own.smooth)
    {
        // inside a mesh line: grids ..., c, a, b, ... in the direction of the tangent
        const std::vector<Vector3> before = chain(b, a, 2);
        const std::vector<Vector3> after = chain(a, b, 1);
        if (!before.empty() && previous(a, b))
        {
            const Vector3 xc = before[0];
            std::vector<Vector3> line(before.rbegin(), before.rend());
            const std::size_t it = line.size();
            line.push_back(xa);
            line.push_back(xb);
            line.insert(line.end(), after.begin(), after.end());
            const double hb = norm3(sub3(xb, xa));
            const double hc = norm3(sub3(xc, xa));
            const Vector3 correction = curvatureVariation(line, it, {xc, xa, xb}, -hb * hc);
            t = unit3(add3(t, correction));
            spread = circleSpread(line, it);
        }
    }
    else if (mirrored)
    {
        // open end of a mesh line: grids a, b, b2, b3
        const std::vector<Vector3> after = chain(a, b, 2);
        if (!after.empty())
        {
            std::vector<Vector3> line{xa, xb};
            line.insert(line.end(), after.begin(), after.end());
            const double h1 = norm3(sub3(xb, xa));
            const double h2 = norm3(sub3(after[0], xb));
            const Vector3 correction = curvatureVariation(line, 0, {xa, xb, after[0]}, h1 * (h1 + h2));
            const Vector3 t0 = t;
            t = unit3(add3(t, correction));
            spread = circleSpread(line, 1);
            // Symmetry or cut? A surface symmetric about the plane of its boundary meets that plane at a right
            // angle: the line would end along the normal np of the plane. delta: how far the prolonged tangent is
            // from np; sigma: how uncertain that tangent is, measured by the correction it has just received. The
            // tangent moves towards np by sigma² / (sigma² + delta²): all the way when np is within the uncertainty
            // (symmetry), not at all when it is far outside (cut).
            if (std::optional<Vector3> plane = boundaryPlane(a, b, t))
            {
                const Vector3 np = dot3(*plane, t) < 0.0 ? negated(*plane) : *plane;
                const double sigma2 = dot3(sub3(t, t0), sub3(t, t0));
                const double delta2 = dot3(sub3(np, t), sub3(np, t));
                const double w = sigma2 / (sigma2 + delta2 + TINY);
                t = unit3(add3(t, scl3(sub3(np, t), w)));
            }
        }
    }
    const double* branch = m_branch.find({a, b});
    const double branchSpread = branch == nullptr ? 0.0 : *branch;
    // the uncertainty first: whoever finds the tangent finds its uncertainty
    m_tangentUncertainty.keep({a, b}, norm3(sub3(t, tCircle)) + spread + branchSpread);
    return m_lineTangent.keep({a, b}, t);
}

// The square of the uncertainty of the line tangent of edge a → b at a (zero when it was not computed).
double SurfaceReconstruction::tangentUncertaintySquared(std::size_t a, std::size_t b) const
{
    const double* kept = m_tangentUncertainty.find({a, b});
    return kept == nullptr ? 0.0 : *kept * *kept;
}

// The elements around grid g that continue element e without crossing a raw edge (e included).
// PERFORMANCE: kept once walked. The fit at a grid asks the fans of every element of three rings at each of their
// grids, about 240 fans for one fit where the mesh has three fans a triangle: the walk, with its edge lookups, was
// most of the reading (60 % of 124 ms for 512 triangles of a cylinder).
// Reference: Reconstruction::fan.
const std::vector<std::size_t>& SurfaceReconstruction::fan(std::size_t e, std::size_t g)
{
    if (const std::vector<std::size_t>* kept = m_fans.find({e, g}))
        return *kept;
    return m_fans.keep({e, g}, fanAt(e, g));
}

std::vector<std::size_t> SurfaceReconstruction::fanAt(std::size_t e, std::size_t g) const
{
    std::vector<std::size_t> out{e};
    for (std::size_t k = 0; k < out.size(); ++k)
    {
        const std::size_t el = out[k];
        for (const std::size_t d : neighboursIn(shell(el), g))
        {
            if (isRaw(g, d))
                continue;
            if (const std::optional<std::size_t> f = facing(el, g, d))
                pushUnique(out, *f);
        }
    }
    return out;
}

// The other grids of the edges at grid a of the elements of the fan of e there, in the order they are met.
std::vector<std::size_t> SurfaceReconstruction::fanEnds(std::size_t e, std::size_t a)
{
    std::vector<std::size_t> ends;
    for (const std::size_t f : fan(e, a))
        for (const std::size_t h : neighboursIn(shell(f), a))
            pushUnique(ends, h);
    return ends;
}

// The unit vector n that best meets the conditions n · direction = value, by least squares: Gauss-Newton on
// the unit sphere from `start`, in a tangent basis (p, q) at the iterate. None when the conditions do not fix it
// (their directions are along one line of the tangent plane). The conditions are quadratic in the components of a
// unit vector: where they leave two roots, the one nearest to `start` is found.
std::optional<Vector3> SurfaceReconstruction::normalMeeting(const std::vector<NormalCondition>& conditions,
                                                            const Vector3& start)
{
    Vector3 n = start;
    for (int iteration = 0; iteration < FAN_NORMAL_ITERATIONS; ++iteration)
    {
        const Vector3 seed = seedAcross(n);
        const Vector3 p = unit3(sub3(seed, scl3(n, dot3(seed, n))));
        const Vector3 q = cross3(n, p);
        double a11 = 0.0;
        double a12 = 0.0;
        double a22 = 0.0;
        double b1 = 0.0;
        double b2 = 0.0;
        for (const NormalCondition& c : conditions)
        {
            const double r = dot3(c.direction, n) - c.value;
            const double dp = dot3(c.direction, p);
            const double dq = dot3(c.direction, q);
            a11 += dp * dp;
            a12 += dp * dq;
            a22 += dq * dq;
            b1 -= dp * r;
            b2 -= dq * r;
        }
        const double det = a11 * a22 - a12 * a12;
        if (!(det > 0.0))
            return std::nullopt;
        const double x = (a22 * b1 - a12 * b2) / det;
        const double y = (a11 * b2 - a12 * b1) / det;
        n = unit3(add3(n, add3(scl3(p, x), scl3(q, y))));
    }
    if (!(std::isfinite(n[0]) && std::isfinite(n[1]) && std::isfinite(n[2])))
        return std::nullopt;
    return n;
}

// The mean square of what the conditions leave at n.
double SurfaceReconstruction::conditionsLeft(const std::vector<NormalCondition>& conditions, const Vector3& n)
{
    double left = 0.0;
    for (const NormalCondition& c : conditions)
    {
        const double r = dot3(c.direction, n) - c.value;
        left += r * r;
    }
    return left / static_cast<double>(conditions.size());
}

// Reference: Reconstruction::fan_normal (cached fanNormalAt).
std::optional<SurfaceReconstruction::FanNormal> SurfaceReconstruction::fanNormal(std::size_t e, std::size_t a,
                                                                                 std::size_t level)
{
    const auto key = std::make_tuple(e, a, level);
    if (const std::optional<FanNormal>* kept = m_fanNormals.find(key))
        return *kept;
    return m_fanNormals.keep(key, fanNormalAt(e, a, level));
}

// The normal at grid a, on the side of element e, from the edges at a in the fan of e: the unit vector that best
// meets, by least squares, one condition per edge. None unless two of the edges at least are different lines. The
// conditions, by level:
// 1. for a line that goes on through a: the normal is at a right angle to its tangent. The circle through three
//    grids of a line of the surface is tangent to the surface at the middle one on a sphere, and on a cylinder when
//    the grids are evenly spaced, whatever the line;
// 2. also, for a line that ends at a: on the boundary of the mesh, the same condition with its tangent prolonged
//    from its other grid; inside, the chord condition with the normal of level 1 at its other grid b: the chord
//    makes opposite angles with the two normals, n_a · (b − a) = −n_b · (b − a). That is exact on a sphere and on a
//    cylinder for every chord, and of the second order on a smooth surface;
// 3. also the chord condition with a normal of level 2, and the tangents prolonged from the other grid wherever they
//    are (corners of the boundary);
// 4. also, for an edge whose line ends at both grids and whose other grid has no normal of the levels above, the
//    chord condition with the normal of the facets there (facetNormal): a strip one element wide is read as straight
//    across the strip, as one row of quadrilaterals is.
// With the normal comes its uncertainty, a squared angle: the mean square of what the conditions leave (lines that do
// not agree on a tangent plane). Two lines always agree: the uncertainty is then that of their tangents, twice the
// mean of their squares. With three lines or more that quantity is left out: it measures how far a line is from a
// circle, in its own plane too, and a helix on a cylinder is far from a circle while its tangent is exactly in the
// tangent plane.
// Reference: Reconstruction::fan_normal_at.
std::optional<SurfaceReconstruction::FanNormal> SurfaceReconstruction::fanNormalAt(std::size_t e, std::size_t a,
                                                                                   std::size_t level)
{
    const std::vector<std::size_t> ends = fanEnds(e, a);
    // conditions n · direction = value, one per edge; squared uncertainties of the tangents among them
    std::vector<NormalCondition> conditions;
    std::vector<double> uncertainties;
    const auto addLineTangent = [&](std::size_t h)
    {
        conditions.push_back({h, lineTangent(a, h), 0.0});
        uncertainties.push_back(tangentUncertaintySquared(a, h));
    };
    for (const std::size_t h : ends)
    {
        if (continuation(a, h).smooth)
        {
            addLineTangent(h);
            continue;
        }
        if (level < 2)
            continue;
        const bool external = elementsOf(a, h).size() == 1;
        if (external && informed(a, h))
        {
            addLineTangent(h);
            continue;
        }
        std::optional<Vector3> far = farNormal(e, a, h, 1);
        if (!far && level >= 3)
            far = farNormal(e, a, h, 2);
        if (far)
        {
            const Vector3 u = unit3(sub3(position(h), position(a)));
            conditions.push_back({h, u, -dot3(*far, u)});
        }
        else if (level >= 3 && informed(a, h))
        {
            addLineTangent(h);
        }
        else if (level >= 4)
        {
            const Vector3 nb = facetNormal(e, a, h);
            const Vector3 u = unit3(sub3(position(h), position(a)));
            conditions.push_back({h, u, -dot3(nb, u)});
        }
    }
    // the number of different lines among the edges of the conditions
    std::vector<std::size_t> group(conditions.size());
    for (std::size_t i = 0; i < conditions.size(); ++i)
        group[i] = i;
    for (std::size_t i = 0; i < conditions.size(); ++i)
    {
        const std::map<std::size_t, bool>& ci = candidates(a, conditions[i].grid);
        for (std::size_t j = i + 1; j < conditions.size(); ++j)
        {
            if (ci.contains(conditions[j].grid) || candidates(a, conditions[j].grid).contains(conditions[i].grid))
            {
                const std::size_t gi = group[i];
                const std::size_t gj = group[j];
                for (std::size_t& g : group)
                    if (g == gj)
                        g = gi;
            }
        }
    }
    std::size_t lines = 0;
    for (std::size_t i = 0; i < conditions.size(); ++i)
        if (group[i] == i)
            ++lines;
    if (lines < 2)
        return std::nullopt;
    // from the normal of the element
    const std::optional<Vector3> met = normalMeeting(conditions, m_topology.normals[e]);
    if (!met)
        return std::nullopt;
    const Vector3 n = *met;
    const double left = conditionsLeft(conditions, n);
    double tangentsTerm = 0.0;
    if (!uncertainties.empty() && lines < 3)
    {
        double sum = 0.0;
        for (const double v : uncertainties)
            sum += v;
        tangentsTerm = 2.0 * sum / static_cast<double>(uncertainties.size());
    }
    return FanNormal{n, left + tangentsTerm};
}

// The normal of the facets at grid b of edge a − b, on the side of element e: the mean of the normals of the elements
// around b, less its part along the line that goes on through b, or that ends at b on the boundary and goes on at its
// other grid, when there is one.
// Reference: Reconstruction::facet_normal.
Vector3 SurfaceReconstruction::facetNormal(std::size_t e, std::size_t a, std::size_t b)
{
    const Vector3 n0 = m_topology.normals[e];
    Vector3 sum{};
    std::vector<std::size_t> ends;
    for (const std::size_t f : elementsOf(a, b))
        for (const std::size_t g : fan(f, b))
        {
            const Vector3& v = m_topology.normals[g];
            sum = add3(sum, dot3(v, n0) < 0.0 ? negated(v) : v);
            for (const std::size_t h : neighboursIn(shell(g), b))
                pushUnique(ends, h);
        }
    Vector3 n = unit3(sum);
    for (const std::size_t h : ends)
    {
        const bool external = elementsOf(b, h).size() == 1;
        if (continuation(b, h).smooth || (external && informed(b, h)))
        {
            const Vector3 t = lineTangent(b, h);
            n = unit3(sub3(n, scl3(t, dot3(n, t))));
            break;
        }
    }
    return n;
}

// The normal of fanNormal at grid b of edge a − b, over the elements of the edge, on the side of element e.
// Reference: Reconstruction::far_normal.
std::optional<Vector3> SurfaceReconstruction::farNormal(std::size_t e, std::size_t a, std::size_t b, std::size_t level)
{
    const Vector3 n0 = m_topology.normals[e];
    Vector3 sum{};
    bool any = false;
    for (const std::size_t f : elementsOf(a, b))
        if (const std::optional<FanNormal> v = fanNormal(f, b, level))
        {
            sum = add3(sum, dot3(v->normal, n0) < 0.0 ? negated(v->normal) : v->normal);
            any = true;
        }
    if (!any)
        return std::nullopt;
    return unit3(sum);
}

// The normal of a triangle e at its grid a from fanNormal, at the first level that gives one, with its uncertainty.
// Reference: Reconstruction::triangle_normal.
std::optional<SurfaceReconstruction::FanNormal> SurfaceReconstruction::firstFanNormal(std::size_t e, std::size_t a)
{
    if (shell(e).count != 3)
        return std::nullopt;
    for (std::size_t level = 1; level <= LAST_FAN_LEVEL; ++level)
        if (const std::optional<FanNormal> n = fanNormal(e, a, level))
            return n;
    return std::nullopt;
}

// The least squares of relaxTriangleNormals: its sites, every triangle at each of its grids where its fan gives a
// normal (firstFanNormal), and its rows, the chords first weighed as certain (see chordVariance).
SurfaceReconstruction::NormalAgreement SurfaceReconstruction::normalAgreement()
{
    // PERFORMANCE: the first normals of the elements, then the rows of each site, are found on the pool: each is a
    // function of the mesh alone, kept by element and by site and gathered in their order, so that the agreement is
    // the same whatever the threads. They were half of the reading of a mesh of triangles.
    NormalAgreement out;
    std::vector<std::array<std::optional<FanNormal>, 4>> firstNormals(m_input.shells.size());
    base::parallelFor(m_pool, m_input.shells.size(), AGREEMENT_PIECE,
                      [&](std::size_t begin, std::size_t end)
                      {
                          for (std::size_t e = begin; e < end; ++e)
                              for (std::size_t k = 0; k < shell(e).count; ++k)
                                  firstNormals[e][k] = firstFanNormal(e, shell(e).view()[k]);
                      });
    std::map<GridPair, std::size_t> siteOf;
    for (std::size_t e = 0; e < m_input.shells.size(); ++e)
        for (std::size_t k = 0; k < shell(e).count; ++k)
            if (const std::optional<FanNormal>& first = firstNormals[e][k])
            {
                const std::size_t a = shell(e).view()[k];
                siteOf.emplace(GridPair{e, a}, out.sites.size());
                out.sites.push_back({e, a, first->normal});
            }
    std::vector<std::vector<AgreementRow>> rowsOfSite(out.sites.size());
    const auto addRows = [&](std::size_t s)
    {
        std::vector<AgreementRow>& rows = rowsOfSite[s];
        const std::size_t a = out.sites[s].grid;
        const Vector3& own = out.sites[s].normal;
        const std::vector<std::size_t> sheet = fan(out.sites[s].element, a);
        for (const std::size_t h : fanEnds(out.sites[s].element, a))
        {
            const std::vector<std::size_t>& owners = elementsOf(a, h);
            // the tangent of a mesh line that goes on through a, or of the outline, by how certain it is
            if (continuation(a, h).smooth || (owners.size() == 1 && informed(a, h)))
            {
                const Vector3 t = lineTangent(a, h);
                // A line inside the mesh that has no other triple of grids to compare its circle with (it ends at
                // both neighbours of a) cannot tell how certain its tangent is: tangentUncertaintySquared is zero
                // there whatever the line.
                const bool measured = owners.size() == 1 || chain(h, a, 2).size() >= 2 || !chain(a, h, 1).empty();
                const double variance =
                    measured ? tangentUncertaintySquared(a, h) : AGREEMENT_UNMEASURED_LINE_VARIANCE;
                rows.push_back({t, 0.0, 1.0 / (variance + AGREEMENT_CONDITION_VARIANCE), false, {{s, 1.0}}});
            }
            // the chord to h, with the mean of the normals there of the elements of the edge that are on the sheet of
            // the site, each turned to the side of the normal of the site: those of the sites, sought with it, and
            // those of the quadrilaterals, given
            AgreementRow chord{
                unit3(sub3(position(h), position(a))), 0.0, 1.0 / AGREEMENT_CONDITION_VARIANCE, true, {}};
            std::vector<Vector3> given;
            for (const std::size_t f : owners)
            {
                if (std::find(sheet.begin(), sheet.end(), f) == sheet.end())
                    continue;
                if (const auto found = siteOf.find({f, h}); found != siteOf.end())
                    chord.terms.emplace_back(found->second,
                                             dot3(out.sites[found->second].normal, own) < 0.0 ? -1.0 : 1.0);
                else if (shell(f).count == 4)
                    given.push_back(lineNormal(f, h));
            }
            const double shared = static_cast<double>(chord.terms.size() + given.size());
            if (shared == 0.0)
                continue;
            for (std::pair<std::size_t, double>& term : chord.terms)
                term.second /= shared;
            for (const Vector3& v : given)
                chord.value -= (dot3(v, own) < 0.0 ? -1.0 : 1.0) * dot3(v, chord.direction) / shared;
            chord.terms.emplace_back(s, 1.0);
            rows.push_back(std::move(chord));
        }
    };
    base::parallelFor(m_pool, out.sites.size(), AGREEMENT_PIECE,
                      [&](std::size_t begin, std::size_t end)
                      {
                          for (std::size_t s = begin; s < end; ++s)
                              addRows(s);
                      });
    for (std::vector<AgreementRow>& rows : rowsOfSite)
        for (AgreementRow& row : rows)
            out.rows.push_back(std::move(row));
    return out;
}

// The variance of the chord conditions of a mesh: the square of the median of what they leave with the first
// normals. The chord condition is exact on a sphere and on a cylinder and of the second order elsewhere, by an amount
// that depends on the surface and that nothing says beforehand; where the mesh lines are regular the first normals
// are closer to the surface than that, and what the chords leave with them is that amount. The median keeps it apart
// from the grids where the lines are broken and the first normals wrong, as long as they are not half of the mesh
// (where they are, the chords are weighed down to the level of the lines, which is then what is known).
double SurfaceReconstruction::chordVariance(const NormalAgreement& agreement, const std::vector<double>& residuals)
{
    std::vector<double> left;
    for (std::size_t i = 0; i < agreement.rows.size(); ++i)
        if (agreement.rows[i].chord)
            left.push_back(std::abs(residuals[i]));
    if (left.empty())
        return 0.0;
    const auto middle = left.begin() + static_cast<std::ptrdiff_t>(left.size() / 2);
    std::nth_element(left.begin(), middle, left.end());
    return *middle * *middle;
}

// What the rows leave with the normals the sites have: Σ_k c_k (n_k · direction) − value, per row.
std::vector<double> SurfaceReconstruction::agreementResiduals(const NormalAgreement& agreement)
{
    std::vector<double> residuals;
    residuals.reserve(agreement.rows.size());
    for (const AgreementRow& row : agreement.rows)
    {
        double r = -row.value;
        for (const auto& [site, coefficient] : row.terms)
            r += coefficient * dot3(agreement.sites[site].normal, row.direction);
        residuals.push_back(r);
    }
    return residuals;
}

// The step of the normals that best brings the rows to zero, two components per site in the tangent basis
// `bases[site]` at its normal: the least squares min Σ w (J x + r)² solved by conjugate gradients on its normal
// equations Jᵀ W J x = −Jᵀ W r, preconditioned by their diagonal (M. R. Hestenes, E. Stiefel, Methods of conjugate
// gradients for solving linear systems, J. Res. Nat. Bur. Standards 49, 1952). The matrix is never formed: a product
// by J is a pass over the rows. A site that no row fixes in a direction keeps a zero component there (the iterate
// starts from zero and stays in the range of the matrix).
std::vector<double> SurfaceReconstruction::agreementStep(const NormalAgreement& agreement,
                                                         const std::vector<std::array<Vector3, 2>>& bases,
                                                         const std::vector<double>& residuals)
{
    const std::size_t unknowns = 2 * agreement.sites.size();
    // J x, per row
    const auto forward = [&](const std::vector<double>& x)
    {
        std::vector<double> y(agreement.rows.size(), 0.0);
        for (std::size_t i = 0; i < agreement.rows.size(); ++i)
            for (const auto& [site, coefficient] : agreement.rows[i].terms)
                for (std::size_t c = 0; c < 2; ++c)
                    y[i] += coefficient * dot3(bases[site][c], agreement.rows[i].direction) * x[2 * site + c];
        return y;
    };
    // Jᵀ W y, per unknown
    const auto backward = [&](const std::vector<double>& y)
    {
        std::vector<double> z(unknowns, 0.0);
        for (std::size_t i = 0; i < agreement.rows.size(); ++i)
            for (const auto& [site, coefficient] : agreement.rows[i].terms)
                for (std::size_t c = 0; c < 2; ++c)
                    z[2 * site + c] += coefficient * dot3(bases[site][c], agreement.rows[i].direction) *
                                       agreement.rows[i].weight * y[i];
        return z;
    };
    // the diagonal of Jᵀ W J
    std::vector<double> diagonal(unknowns, 0.0);
    for (const AgreementRow& row : agreement.rows)
        for (const auto& [site, coefficient] : row.terms)
            for (std::size_t c = 0; c < 2; ++c)
            {
                const double entry = coefficient * dot3(bases[site][c], row.direction);
                diagonal[2 * site + c] += row.weight * entry * entry;
            }
    const auto preconditioned = [&](const std::vector<double>& g)
    {
        std::vector<double> z(unknowns, 0.0);
        for (std::size_t k = 0; k < unknowns; ++k)
            z[k] = diagonal[k] > 0.0 ? g[k] / diagonal[k] : 0.0;
        return z;
    };
    const auto product = [](const std::vector<double>& u, const std::vector<double>& v)
    {
        double sum = 0.0;
        for (std::size_t k = 0; k < u.size(); ++k)
            sum += u[k] * v[k];
        return sum;
    };
    std::vector<double> x(unknowns, 0.0);
    std::vector<double> gradient = backward(residuals);
    for (double& g : gradient)
        g = -g;
    std::vector<double> z = preconditioned(gradient);
    std::vector<double> direction = z;
    double gz = product(gradient, z);
    const double target = AGREEMENT_SOLVE_TOLERANCE * AGREEMENT_SOLVE_TOLERANCE * gz;
    for (int iteration = 0; iteration < AGREEMENT_SOLVE_ITERATIONS && gz > target; ++iteration)
    {
        const std::vector<double> ad = backward(forward(direction));
        const double curvature = product(direction, ad);
        if (!(curvature > 0.0))
            break;
        const double alpha = gz / curvature;
        for (std::size_t k = 0; k < unknowns; ++k)
        {
            x[k] += alpha * direction[k];
            gradient[k] -= alpha * ad[k];
        }
        z = preconditioned(gradient);
        const double next = product(gradient, z);
        for (std::size_t k = 0; k < unknowns; ++k)
            direction[k] = z[k] + next / gz * direction[k];
        gz = next;
    }
    return x;
}

// The lower quartile of `moves` over the sites around each site that moved: those reached from it through at most
// AGREEMENT_NEIGHBOURHOOD chords, itself included. Zero for a site that did not move (it is not asked).
std::vector<double> SurfaceReconstruction::usualMoves(const NormalAgreement& agreement,
                                                      const std::vector<double>& moves)
{
    const std::size_t count = agreement.sites.size();
    // the sites that share a chord condition
    std::vector<std::vector<std::size_t>> linked(count);
    for (const AgreementRow& row : agreement.rows)
        for (const auto& [site, coefficient] : row.terms)
            if (site != row.terms.back().first)
            {
                pushUnique(linked[row.terms.back().first], site);
                pushUnique(linked[site], row.terms.back().first);
            }
    std::vector<double> usual(count, 0.0);
    std::vector<std::size_t> reachedAt(count, count);
    for (std::size_t s = 0; s < count; ++s)
    {
        if (!(moves[s] > AGREEMENT_MOVED))
            continue;
        // breadth first, ring by ring
        std::vector<std::size_t> around{s};
        reachedAt[s] = s;
        std::size_t ringStart = 0;
        for (std::size_t ring = 0; ring < AGREEMENT_NEIGHBOURHOOD; ++ring)
        {
            const std::size_t ringEnd = around.size();
            for (std::size_t k = ringStart; k < ringEnd; ++k)
                for (const std::size_t other : linked[around[k]])
                    if (reachedAt[other] != s)
                    {
                        reachedAt[other] = s;
                        around.push_back(other);
                    }
            ringStart = ringEnd;
        }
        std::vector<double> values;
        values.reserve(around.size());
        for (const std::size_t other : around)
            values.push_back(moves[other]);
        const auto quartile = values.begin() + static_cast<std::ptrdiff_t>(values.size() / 4);
        std::nth_element(values.begin(), quartile, values.end());
        usual[s] = *quartile;
    }
    return usual;
}

// The normals of the triangles made to agree with each other over the mesh.
//
// The normal of a triangle at a grid comes from the tangents of the mesh lines there (fanNormalAt). Around a triangle
// that is far from regular (an angle of 150 degrees, a grid moved by half a cell) the lines of a mesh of triangles
// break: the edge that faces another is no longer the one that continues it, a line ends inside the mesh or goes on
// into a neighbouring one and zigzags, and the tangent of its circle leaves the tangent plane of the surface by a
// degree. Measured on a quarter of a cylinder of 4 × 4 cells cut in triangles, one grid moved so that one triangle has
// an angle of 152 degrees: normals off by 0.1 to 0.6 degrees at nine grids, the tangent planes of the elements apart
// along their edges, and under an internal pressure radial displacements between −1.3 and 3.4 times the exact one
// (R / t = 100: a kink of the surface bends a thin shell under membrane load).
//
// The chord between two grids of a smooth surface makes opposite angles with the normals at its two ends:
// (n_a + n_b) · (b − a) = 0, exactly on a sphere and on a cylinder for every chord, and to the second order of the
// length of the chord on a smooth surface. It asks nothing of the mesh lines.
//
// The normals sought best meet, by weighted least squares over the mesh,
// - this chord condition on every edge of the fan of each triangle, with the weight 1 / (c² + v), c² the variance of
//   the chord conditions on this surface (chordVariance: zero on a sphere and on a cylinder);
// - the tangent of each mesh line that goes on through the grid, and of the outline, with the weight 1 / (u² + v),
//   u the uncertainty of the tangent (tangentUncertaintySquared): zero on a circle of the surface, 0.005 to 0.3 on
//   a line that a moved grid bends. The chords alone leave some combinations of the normals nearly free; the lines
//   hold them;
// with v = AGREEMENT_CONDITION_VARIANCE, the square of the angle under which a condition is held exact.
//
// Where the lines are regular, their circles, corrected for the variation of the curvature, say more than the
// chords: on regular meshes of a torus and of a doubly sinusoidal surface the first normals are 1.4 to 1.9 times
// closer to the surface than those of the least squares (0.032 against 0.055 degree with elements that turn by 5.6
// degrees). So the least squares only replace the first normals that are wrong: those they move by far more than
// they move the normals around (AGREEMENT_OUTLIER, usualMoves). On a sphere or a cylinder the normals around do not
// move at all, and every normal that a bent line spoiled is replaced by the exact one (measured on the cylinder
// above and on a sphere: 0.6 and 5 degrees before, the round-off after). On a surface where the chords are not exact
// only the gross errors are replaced, and a mesh distorted everywhere is left to the local fit (fitAt), as before.
//
// The unknowns are unit vectors: Gauss-Newton steps in the tangent planes of the normals, from those of
// firstFanNormal, each step solved by conjugate gradients (agreementStep). A mesh whose first normals already meet
// every condition to the round-off is left alone: a plane, a cylinder or a sphere meshed along its circles keeps the
// normals of its lines to the last bit.
//
// The normals of the quadrilaterals of a mixed mesh are not sought: they follow their own two lines (lineNormal) and
// enter the chords as given.
// Not in the reference, which takes the first fan normal.
void SurfaceReconstruction::relaxTriangleNormals()
{
    m_relaxed = true;
    NormalAgreement agreement = normalAgreement();
    const std::size_t count = agreement.sites.size();
    // the first normals already agree, or the chords take their weight on this surface
    {
        const std::vector<double> residuals = agreementResiduals(agreement);
        double left = 0.0;
        for (const double r : residuals)
            left = std::fmax(left, std::abs(r));
        if (left <= AGREEMENT_MET)
            return;
        const double variance = chordVariance(agreement, residuals);
        for (AgreementRow& row : agreement.rows)
            if (row.chord)
                row.weight = 1.0 / (variance + AGREEMENT_CONDITION_VARIANCE);
    }
    std::vector<Vector3> first(count);
    for (std::size_t s = 0; s < count; ++s)
        first[s] = agreement.sites[s].normal;
    for (int step = 0; step < AGREEMENT_STEPS; ++step)
    {
        const std::vector<double> residuals = agreementResiduals(agreement);
        std::vector<std::array<Vector3, 2>> bases(count);
        for (std::size_t s = 0; s < count; ++s)
        {
            const Vector3& n = agreement.sites[s].normal;
            const Vector3 seed = seedAcross(n);
            bases[s][0] = unit3(sub3(seed, scl3(n, dot3(seed, n))));
            bases[s][1] = cross3(n, bases[s][0]);
        }
        const std::vector<double> x = agreementStep(agreement, bases, residuals);
        double largest = 0.0;
        for (std::size_t s = 0; s < count; ++s)
        {
            Vector3& n = agreement.sites[s].normal;
            n = unit3(add3(n, add3(scl3(bases[s][0], x[2 * s]), scl3(bases[s][1], x[2 * s + 1]))));
            largest = std::fmax(largest, std::hypot(x[2 * s], x[2 * s + 1]));
        }
        if (largest <= AGREEMENT_STEP_TOLERANCE)
            break;
    }
    // A normal replaced keeps the uncertainty of its first normal, which says how far the mesh lines are from
    // agreeing at the grid: that is what the local fit is weighed against (fitAt), and what the conditions leave here
    // is small wherever the chords agree, whatever the lines do.
    std::vector<double> moves(count);
    for (std::size_t s = 0; s < count; ++s)
        moves[s] = norm3(sub3(agreement.sites[s].normal, first[s]));
    const std::vector<double> usual = usualMoves(agreement, moves);
    for (std::size_t s = 0; s < count; ++s)
        if (moves[s] > AGREEMENT_OUTLIER * usual[s] + AGREEMENT_MOVED)
            m_relaxedNormals[{agreement.sites[s].element, agreement.sites[s].grid}] = FanNormal{
                agreement.sites[s].normal,
                firstFanNormal(agreement.sites[s].element, agreement.sites[s].grid)->uncertainty};
}

// The normal of a triangle e at its grid a, with its uncertainty: that of its fan (firstFanNormal), made to agree
// with those of the triangles around it (relaxTriangleNormals).
std::optional<SurfaceReconstruction::FanNormal> SurfaceReconstruction::triangleNormal(std::size_t e, std::size_t a)
{
    if (shell(e).count != 3)
        return std::nullopt;
    if (!m_relaxed)
        relaxTriangleNormals();
    if (const auto relaxed = m_relaxedNormals.find({e, a}); relaxed != m_relaxedNormals.end())
        return relaxed->second;
    return firstFanNormal(e, a);
}

// The unit normal of element e at its grid a according to the mesh lines: normal to the tangents of the lines of its
// two edges there. A triangle takes the normal of fanNormal instead, at the first level that gives one: its own two
// edges are often a line that ends at the grid (near every boundary) or says nothing (an edge whose line goes on at
// neither end), and the triangles around a grid then have one tangent plane.
// Reference: Reconstruction::line_normal.
Vector3 SurfaceReconstruction::lineNormal(std::size_t e, std::size_t a)
{
    const std::array<std::size_t, 2> own = neighboursIn(shell(e), a);
    const Vector3 n0 = m_topology.normals[e];
    if (const std::optional<FanNormal> fanned = triangleNormal(e, a))
        return fanned->normal;
    const Vector3 v = cross3(lineTangent(a, own[0]), lineTangent(a, own[1]));
    const double length = norm3(v);
    if (length < PARALLEL_TANGENTS)
        return n0;
    const Vector3 unit = scl3(v, 1.0 / length);
    return dot3(unit, n0) < 0.0 ? negated(unit) : unit;
}

// Reference: Reconstruction::fit (cached fitAt).
std::optional<SurfaceReconstruction::QuadricFit> SurfaceReconstruction::fit(std::size_t e, std::size_t g)
{
    if (const std::optional<QuadricFit>* kept = m_fits.find({e, g}))
        return *kept;
    return m_fits.keep({e, g}, fitAt(e, g));
}

bool SurfaceReconstruction::reversesTurn(std::size_t a, std::size_t b)
{
    const EdgeKey edge = EdgeKey::of(a, b);
    if (const bool* kept = m_reversesTurn.find(edge))
        return *kept;
    bool reverses = false;
    const auto& owners = elementsOf(a, b);
    if (owners.size() == 2 && shell(owners[0]).count == 3 && shell(owners[1]).count == 3 && facing(owners[0], a, b) &&
        !isRaw(a, b))
    {
        const auto before = previous(a, b);
        const auto after = previous(b, a);
        if (before && after)
        {
            const auto first = circle(position(*before), position(a), position(b));
            const auto second = circle(position(a), position(b), position(*after));
            reverses = first && second && dot3(first->binormal, second->binormal) < 0.0;
        }
    }
    return m_reversesTurn.keep(edge, reverses);
}

// The normal of the surface at grid g, on the side of element e, from a quadric fitted on the neighbourhood of the
// grid, with the weight in [0, 1] it is given against the mesh lines.
//
// The tangent of a mesh line at a grid is that of the circle through three grids of the line. When the line is a
// smooth curve of the surface it lies in the tangent plane; when the line zigzags, or kinks from one block of the
// mesh to the next, it does not. Where the lines cannot be trusted the tangent plane is read from the surface.
//
// The grids are those of the elements around g and around its neighbours (two rings, without crossing a raw edge).
// In axes (x, y, z) at g, z along the normal of the element, lengths over the size of the neighbourhood, the quadric
// through g is written with a unit coefficient on the height,
//   z = a x + b y + c x² + d x y + e y² + f z² + g x z + h y z,
// and its eight coefficients are a linear least-squares problem (columns scaled, ridge of 1e-12). A plane, a sphere,
// a cylinder, an ellipsoid, a paraboloid are found exactly; the normal at g is along (−a, −b, 1). The covariance of
// (a, b) is that of the regression, (residual variance + 1e-20)(XᵀX + ridge)⁻¹: the squared angle by which the normal
// is uncertain.
//
// The weight compares two uncertainties, both angles: d_l, that of the mesh lines of the element at the grid, and
// d_f, that of the fit (the uncertainty of its normal, and what the distance between the fitted normal and that of
// the lines has beyond d_l). The weight of the fit is d_l⁴ / (d_l⁴ + d_f⁴): the more certain of the two is taken, and
// they share only when their uncertainties are alike. Mesh lines that are circles of the surface keep their own
// tangents: a cylinder or a sphere meshed along its circles is unchanged.
// Reference: Reconstruction::fit.
// The grids of the fit at grid g on the side of element e (fitAt), and whether the mesh lines are irregular there.
// PERFORMANCE: they depend on the fan of e at g and on whether e is a triangle, not on e itself: they are gathered
// once for the elements of a fan (six triangles around a grid asked the same three rings six times, about 1 500
// insertions each: most of what the reading still took once the fans were kept).
const SurfaceReconstruction::FitGrids& SurfaceReconstruction::fitGrids(std::size_t e, std::size_t g)
{
    std::vector<std::size_t> sheet = fan(e, g);
    std::sort(sheet.begin(), sheet.end());
    const FitKey key{g, shell(e).count == 3, std::move(sheet)};
    if (const FitGrids* kept = m_fitGrids.find(key))
        return *kept;
    return m_fitGrids.keep(key, fitGridsAt(e, g));
}

SurfaceReconstruction::FitGrids SurfaceReconstruction::fitGridsAt(std::size_t e, std::size_t g)
{
    const auto nextRing = [&](const auto& elements)
    {
        std::set<std::size_t> neighbours;
        for (const std::size_t f : elements)
            for (const std::size_t h : shell(f).view())
                for (const std::size_t other : fan(f, h))
                    neighbours.insert(other);
        return neighbours;
    };
    std::set<std::size_t> nodes;
    const auto collectNodes = [&](const auto& elements)
    {
        for (const std::size_t f : elements)
            for (const std::size_t h : shell(f).view())
                if (h != g)
                    nodes.insert(h);
    };
    const auto hasReversal = [&](const auto& elements)
    {
        return std::any_of(elements.begin(), elements.end(),
                           [&](std::size_t f)
                           {
                               const ShellCorners& corners = shell(f);
                               for (std::size_t k = 0; k < corners.count; ++k)
                                   if (reversesTurn(corners.at(k), corners.at(k + 1)))
                                       return true;
                               return false;
                           });
    };
    const auto secondRing = nextRing(fan(e, g));
    collectNodes(secondRing);
    bool irregular = shell(e).count == 3 && hasReversal(secondRing);
    if (shell(e).count == 3 && (!irregular || nodes.size() < 2 * QUADRIC_COEFFICIENTS))
    {
        // At the outline the mesh lines can end before either turn is observable. Follow their
        // neighbouring lines one ring farther on the same sheet. Extend the fit only where it needs data.
        const auto thirdRing = nextRing(secondRing);
        irregular = irregular || hasReversal(thirdRing);
        if (irregular && nodes.size() < 2 * QUADRIC_COEFFICIENTS)
            collectNodes(thirdRing);
    }
    return FitGrids{std::move(nodes), irregular};
}

std::optional<SurfaceReconstruction::QuadricFit> SurfaceReconstruction::fitAt(std::size_t e, std::size_t g)
{
    const FitGrids& grids = fitGrids(e, g);
    const std::set<std::size_t>& nodes = grids.nodes;
    const bool irregular = grids.irregular;
    // eight coefficients: the fit must be over-determined to say anything
    if (nodes.size() < QUADRIC_LEAST_GRIDS)
        return std::nullopt;
    const Vector3 x0 = position(g);
    double size = 0.0;
    for (const std::size_t h : nodes)
        size = std::fmax(size, norm3(sub3(position(h), x0)));
    // the axes at g: z along the normal of the element
    const Vector3 ez = m_topology.normals[e];
    const Vector3 seed = seedAcross(ez);
    const Vector3 ex = unit3(sub3(seed, scl3(ez, dot3(seed, ez))));
    const Vector3 ey = cross3(ez, ex);
    const std::size_t np = nodes.size();
    Matrix xm(np, QUADRIC_COEFFICIENTS);
    Vector zv(np, 0.0);
    std::size_t r = 0;
    for (const std::size_t h : nodes)
    {
        const Vector3 d = scl3(sub3(position(h), x0), 1.0 / size);
        const double x = dot3(d, ex);
        const double y = dot3(d, ey);
        const double z = dot3(d, ez);
        const std::array<double, QUADRIC_COEFFICIENTS> row{x, y, x * x, x * y, y * y, z * z, x * z, y * z};
        for (std::size_t c = 0; c < QUADRIC_COEFFICIENTS; ++c)
            xm(r, c) = row[c];
        zv[r] = z;
        ++r;
    }
    // the columns scaled to unit norm (a column that vanishes, on a plane, stays out)
    std::array<double, QUADRIC_COEFFICIENTS> columnNorm{};
    double largestNorm = 0.0;
    for (std::size_t c = 0; c < QUADRIC_COEFFICIENTS; ++c)
    {
        columnNorm[c] = euclideanNorm(xm.column(c));
        largestNorm = std::fmax(largestNorm, columnNorm[c]);
    }
    std::array<double, QUADRIC_COEFFICIENTS> inverse{};
    for (std::size_t c = 0; c < QUADRIC_COEFFICIENTS; ++c)
    {
        inverse[c] = columnNorm[c] > QUADRIC_COLUMN_TOLERANCE * largestNorm ? 1.0 / columnNorm[c] : 0.0;
        xm.scaleColumn(c, inverse[c]);
    }
    Matrix ata = transposeTimes(xm, xm);
    // When the data determine all coefficients, avoid biasing small slope components with a ridge.
    // Those components determine whether the tangent of a symmetry boundary lies in its plane.
    std::optional<Cholesky> factor;
    if (irregular)
    {
        factor = Cholesky::factor(ata);
        if (factor)
            for (std::size_t c = 0; c < QUADRIC_COEFFICIENTS; ++c)
                if (factor->lower()(c, c) < std::sqrt(QUADRIC_RIDGE))
                {
                    factor.reset();
                    break;
                }
    }
    if (!factor)
    {
        for (std::size_t c = 0; c < QUADRIC_COEFFICIENTS; ++c)
            ata(c, c) += QUADRIC_RIDGE + (inverse[c] == 0.0 ? 1.0 : 0.0);
        factor = Cholesky::factor(ata);
    }
    if (!factor)
        return std::nullopt;
    const Vector beta = factor->solve(transposeTimes(xm, zv));
    Vector residual = xm * beta;
    for (std::size_t i = 0; i < np; ++i)
        residual[i] -= zv[i];
    const double sigma2 = dot(residual, residual) / static_cast<double>(np) + QUADRIC_VARIANCE_FLOOR;
    const Matrix covariance = factor->inverse();
    const double slopeX = beta[0] * inverse[0];
    const double slopeY = beta[1] * inverse[1];
    const Vector3 n = unit3(add3(ez, add3(scl3(ex, -slopeX), scl3(ey, -slopeY))));
    const double dq2 =
        sigma2 * (covariance(0, 0) * inverse[0] * inverse[0] + covariance(1, 1) * inverse[1] * inverse[1]);
    // The grids may leave a combination of the coefficients undetermined: on a mesh along the lines of a cylinder,
    // the grids next to a corner of the outline take three values of each coordinate, on which y z ~ y³ and
    // z² ~ y⁴ are combinations of y and y². Many quadrics then go through the grids, each with its own slope at g,
    // and the ridge picks one of them: the residual vanishes and the regression calls certain a normal that is the
    // surface's by chance only (0.2 to 5 degrees off on the cylinder). Such a fit takes no weight. Where the mesh
    // lines are circles their uncertainty vanishes and the fit had none already; where a thin triangle three
    // elements away makes them uncertain, the fit took the whole weight and bent a cylinder under pressure
    // (radius over thickness 1000: radial displacements from -0.7 to 3.4 times the exact one, exact without it).
    const bool isDetermined =
        QUADRIC_RIDGE * std::fmax(covariance(0, 0), covariance(1, 1)) <= QUADRIC_UNDETERMINED_SHARE;
    // the uncertainty of the mesh lines at g: the two edges of e there
    double dl2 = 0.0;
    for (const std::size_t h : neighboursIn(shell(e), g))
    {
        static_cast<void>(lineTangent(g, h));
        dl2 += tangentUncertaintySquared(g, h);
    }
    // a triangle: the uncertainty of the normal it takes from its fan
    if (const std::optional<FanNormal> fanned = triangleNormal(e, g))
        dl2 = fanned->uncertainty;
    // A fit that is farther from the normal of the mesh lines than the lines are uncertain is wrong by the difference
    // (a surface that is not a quadric, read on a narrow strip). Lines that zigzag or kink have a large uncertainty
    // and do not constrain it.
    const Vector3 dn = sub3(n, lineNormal(e, g));
    // On triangles a pair of zigzagging mesh lines can agree on a tangent plane which misses the surrounding
    // points. Count the part of that disagreement outside the fitted normal's three-sigma uncertainty against
    // the lines. An underdetermined fit has large slope variance and leaves the line estimate in control.
    if (irregular)
        dl2 = std::fmax(dl2, dot3(dn, dn) - 9.0 * dq2);
    const double df2 = dq2 + std::fmax(dot3(dn, dn) - dl2, 0.0);
    // the more certain of the two is taken; they share only when their uncertainties are alike
    const double weight = isDetermined ? dl2 * dl2 / (dl2 * dl2 + df2 * df2 + TINY) : 0.0;
    return QuadricFit{n, weight, dq2, sigma2 * size * size, irregular};
}

// The unit normal of the surface at grid a on the side of element e as the mesh gives it: that of the mesh lines and
// that of the local fit, each by its weight.
// Reference: Reconstruction::normal.
Vector3 SurfaceReconstruction::normalFromMesh(std::size_t e, std::size_t a)
{
    const Vector3 nl = lineNormal(e, a);
    if (const std::optional<QuadricFit> f = fit(e, a))
        return unit3(add3(scl3(nl, 1.0 - f->weight), scl3(f->normal, f->weight)));
    return nl;
}

// The normal declared for element e at its grid a (Topology::declaredNormals), or null.
const Vector3* SurfaceReconstruction::declaredNormal(std::size_t e, std::size_t a) const
{
    if (m_topology.declaredNormals.empty())
        return nullptr;
    const auto found = m_topology.declaredNormals.find({e, a});
    return found == m_topology.declaredNormals.end() ? nullptr : &found->second.normal;
}

// The unit normal of the surface at grid a on the side of element e: the one declared there, else the one the mesh
// gives. A declared normal is that of the surface the mesh was made on, which no reading of the grids reaches on a
// surface that is not a quadric: on patches of a torus and of a doubly sinusoidal surface clamped under pressure
// (16 x 16 cells, radius over thickness about 100), declaring the normals took the error of the displacements from
// 0.05 - 0.93 % to 0.002 - 0.03 % (quadrilaterals and triangles, regular and irregular), and changed nothing on a
// sphere, which the reading has exactly.
// Not in the reference, which has no declared normal.
Vector3 SurfaceReconstruction::normal(std::size_t e, std::size_t a)
{
    if (const Vector3* declared = declaredNormal(e, a))
        return *declared;
    return normalFromMesh(e, a);
}

// The normal, the weight and the variances of the fit at grid g of an edge, over the elements of the edge (their
// normals turned to the side of the normal of the frame of the edge).
// Reference: the closure `at` of Reconstruction::tangent.
SurfaceReconstruction::EdgeGridNormal SurfaceReconstruction::edgeGridNormal(const std::vector<std::size_t>& owners,
                                                                            const Vector3& frameNormal, std::size_t g)
{
    Vector3 n{};
    EdgeGridNormal out;
    const double count = static_cast<double>(owners.size());
    for (const std::size_t e : owners)
    {
        const Vector3 v = normal(e, g);
        n = add3(n, dot3(v, frameNormal) < 0.0 ? negated(v) : v);
        if (const std::optional<QuadricFit> f = fit(e, g))
        {
            out.weight += f->weight / count;
            out.normalVariance += f->normalVariance / count;
            out.positionVariance += f->positionVariance / count;
        }
    }
    out.normal = unit3(n);
    return out;
}

// The unit tangent at grid a of the curve of edge a → b: that of its mesh line where the line agrees with the
// surface, that of a plane section where it does not (see fitAt).
// Reference: Reconstruction::tangent.
Vector3 SurfaceReconstruction::tangent(std::size_t a, std::size_t b)
{
    if (const Vector3* kept = m_tangent.find({a, b}))
        return *kept;
    const Vector3 line = lineTangent(a, b);
    const std::size_t idx = m_topology.indexOf(a, b);
    const std::vector<std::size_t>& owners = m_topology.edgeElements[idx];
    const Vector3 frameNormal = m_topology.frames[idx][2];
    // the variance of the tangent of the line
    const double lineVariance = tangentUncertaintySquared(a, b);
    double variance = lineVariance;
    Vector3 t{};
    if (owners.size() > 2 || m_topology.states[idx].state == EdgeState::Sharp)
    {
        // a junction of more than two elements, or a sharp edge: the line is geometry for all of them
        t = line;
    }
    else
    {
        const EdgeGridNormal atA = edgeGridNormal(owners, frameNormal, a);
        // that of the estimate taken, the line or the fit, and that of the direction of the chord between two grids
        // known to within the residual of the fit
        const Vector3 chord = sub3(position(b), position(a));
        const double chord2 = dot3(chord, chord);
        variance =
            (1.0 - atA.weight) * lineVariance + atA.weight * atA.normalVariance + 2.0 * atA.positionVariance / chord2;
        // the mesh line, in the tangent plane at a
        const Vector3 inPlane = unit3(sub3(line, scl3(atA.normal, dot3(line, atA.normal))));
        // An edge of a triangle is a plane section of the surface between its two grids (below), unless it is on the
        // boundary and its line says something: the lines of a mesh of triangles are short near every boundary and
        // zigzag on any mesh that is not regular, and a short line cannot tell how certain it is.
        const bool sectionOnly = triangleEdge(a, b) && (owners.size() == 2 || !(informed(a, b) || informed(b, a)));
        const double weight = sectionOnly ? 1.0 : atA.weight;
        if (sectionOnly)
            m_section.keep({a, b}, atA.normal);
        if (owners.size() == 1 && !sectionOnly)
        {
            // An informed outline supplies its own tangent. Projecting it onto a plane inferred from
            // irregular interior triangles can take a planar boundary out of its symmetry plane. A declared plane
            // is not inferred: the tangent is taken in it.
            const auto local = fit(owners.front(), a);
            const bool isInferred = declaredNormal(owners.front(), a) == nullptr;
            t = local && local->irregularLines && isInferred ? line : inPlane;
        }
        else
        {
            // Between two elements the line is geometry only as far as it agrees with the surface: where it does not
            // (weight of the fit), the edge is a plane section. The plane holds the chord and the mean of the normals
            // at the two grids; the tangent at a is its line in the tangent plane at a, so that the two end tangents
            // and the chord are in one plane whatever the twist of the normals along the edge.
            const EdgeGridNormal atB = edgeGridNormal(owners, frameNormal, b);
            const Vector3 u = unit3(chord);
            const Vector3 m = cross3(u, add3(atA.normal, atB.normal));
            const Vector3 s = cross3(m, atA.normal);
            const Vector3 section = unit3(dot3(s, u) < 0.0 ? negated(s) : s);
            t = unit3(add3(scl3(inPlane, 1.0 - weight), scl3(section, weight)));
        }
    }
    // the variance first: whoever finds the tangent finds its variance
    m_tangentVariance.keep({a, b}, variance);
    return m_tangent.keep({a, b}, t);
}

Vector3 SurfaceReconstruction::bulge(std::size_t a, std::size_t b)
{
    if (isRaw(a, b))
        return {};
    const Vector3 d = sub3(position(b), position(a));
    const double length = norm3(d);
    const Vector3 u = scl3(d, 1.0 / length);
    const Vector3 ta = tangent(a, b);
    const Vector3 tb = tangent(b, a);
    // the tangents scaled to a unit component along the chord, less the chord
    const Vector3 sigmaA = sub3(scl3(ta, 1.0 / dot3(ta, u)), u);
    const Vector3 sigmaB = add3(scl3(tb, -1.0 / dot3(tb, u)), u);
    const Vector3 sum = add3(sigmaA, sigmaB);
    if (norm3(sum) == 0.0)
        return {};
    const Vector3 direction = unit3(sum);
    const auto varianceOf = [&](std::size_t p, std::size_t q)
    {
        const double* kept = m_tangentVariance.find({p, q});
        return kept == nullptr ? 0.0 : *kept;
    };
    const double variance = varianceOf(a, b) + varianceOf(b, a);
    return endSlopeBulge(u, length, direction, dot3(sigmaA, direction), dot3(sigmaB, direction), variance);
}

// The control point of the conic is at the intersection of the two end tangents: x = L sb / (sa + sb) along the
// chord, at the height sa x. Written with ρ = (|sb| − |sa|) / (|sa| + |sb|): x = L (1 + ρ)/2 and
// height = (sa + sb) x (L − x) / L, which keeps the mean slope when the slopes have opposite signs (no conic then) and
// vanishes smoothly on a flat edge. The bulge is half the offset of the control point from the middle of the chord.
//
// `variance`: the variance of the two end slopes. Where the slopes are not well above their own uncertainty (an edge
// that is straight but for the noise of the coordinates), their difference means nothing and the control point stays
// over the middle of the chord: ρ is shrunk by s² / (s² + 200 var), s = |sa| + |sb|, the estimate of a quantity
// expected of the order of 0.1 and measured with the variance 2 var / s².
//
// ρ is a function of the ratio of the slopes alone: it does not tend to 0 as the edge straightens, and the control
// point of a straight edge (over the middle of the chord) is not the limit of that of the same edge bent by any amount,
// however small. A shape that bends a straight line of the mesh (a grid point of a straight free edge moved across
// it) moved the control points of its edges by up to a quarter of the chord at once: the same edge read with another
// parametrisation, and a derivative of the matrices along the shape wrong by orders of magnitude at the straight line.
// Below a turn of the edge of STRAIGHT_EDGE_TURN, ρ is multiplied by the smooth step ψ(s / STRAIGHT_EDGE_TURN),
// ψ(x) = e^(−1/x) / (e^(−1/x) + e^(−1/(1−x))) on (0, 1), which vanishes with all its derivatives at s = 0 and is 1,
// with all its derivatives 0, from STRAIGHT_EDGE_TURN on: the reading is smooth through the straight edge along every
// shape, and an edge that turns by more than 0.02 rad keeps its reading.
Vector3 endSlopeBulge(const Vector3& u, double length, const Vector3& direction, double sa, double sb, double variance)
{
    // the shrinkage of ρ: 2 var / s² against (0.1)², and a guard of a vanishing s
    constexpr double SHRINK = 200.0;
    constexpr double GUARD = 1e-18;
    // the turn s = |sa| + |sb| of an edge below which the asymmetry of its control point fades (1.1 degrees)
    constexpr double STRAIGHT_EDGE_TURN = 0.02;
    const double s = std::abs(sa) + std::abs(sb);
    double rho = (std::abs(sb) - std::abs(sa)) * s / (s * s + SHRINK * variance + GUARD);
    // A conic tangent to its chord at one end is the chord: when one slope vanishes the control point would come on
    // the other grid and the curve would stop there. It is kept within the middle half of the chord (ρ within ±1/2);
    // equal slopes, and slopes that differ little, are unchanged to the second order.
    rho = rho / (1.0 + rho * rho);
    const double x = s / STRAIGHT_EDGE_TURN;
    if (x <= 0.0)
        rho = 0.0;
    else if (x < 1.0)
    {
        const double rise = std::exp(-1.0 / x);
        rho *= rise / (rise + std::exp(-1.0 / (1.0 - x)));
    }
    const double xc = 0.5 * length * (1.0 + rho);
    const double height = (sa + sb) * xc * (length - xc) / length;
    return add3(scl3(u, 0.5 * (xc - 0.5 * length)), scl3(direction, 0.5 * height));
}

} // namespace oos::elements::mixedHybrid::detail
