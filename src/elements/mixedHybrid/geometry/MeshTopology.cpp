#include "oos/elements/mixedHybrid/geometry/MeshTopology.hpp"

#include "SurfaceReconstruction.hpp"
#include "oos/base/errors/InternalError.hpp"
#include "oos/base/threading/ParallelFor.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <vector>

namespace oos::elements::mixedHybrid
{

namespace
{

// The edges one task of the reading of the curves reads (tens of microseconds each).
constexpr std::size_t READING_PIECE_EDGES = 16;
// Below this component the edge is at a right angle to a held axis.
constexpr double HELD_AXIS_TOLERANCE = 1e-8;
// The angle (radians) by which the normals of two shells may pass the fold angle and the edge still be smooth: the
// round-off of an angle computed from the coordinates (18 elements round a circle turn by 20 degrees each, the default
// angle, to the last bits).
constexpr double FOLD_ANGLE_ROUND_OFF = 1e-9;

Vector3 basisVector(int component)
{
    Vector3 e{};
    e[static_cast<std::size_t>(component)] = 1.0;
    return e;
}

double signOf(double v)
{
    return v < 0.0 ? -1.0 : 1.0;
}

// The direction, normal to the edge a − b of unit direction ev, of a translation held at both its grids: the held
// axis when one is held and the edge is across it, the direction across the edge in the plane of the two held axes
// when two are held. None otherwise.
// Reference: src/model.rs::fixed_normal_direction.
std::optional<Vector3> fixedNormalDirection(const MeshReadingInput& input, std::size_t a, std::size_t b,
                                            const Vector3& ev)
{
    std::vector<int> fixed;
    for (int c = 0; c < 3; ++c)
        if (input.heldTranslations.contains({a, c}) && input.heldTranslations.contains({b, c}))
            fixed.push_back(c);
    if (fixed.size() == 1)
    {
        if (std::abs(ev[static_cast<std::size_t>(fixed[0])]) < HELD_AXIS_TOLERANCE)
            return basisVector(fixed[0]);
        return std::nullopt;
    }
    if (fixed.size() == 2)
    {
        const std::size_t c0 = static_cast<std::size_t>(fixed[0]);
        const std::size_t c1 = static_cast<std::size_t>(fixed[1]);
        const std::array<double, 2> se{ev[c0], ev[c1]};
        if (std::sqrt(se[0] * se[0] + se[1] * se[1]) > HELD_AXIS_TOLERANCE)
        {
            Vector3 d{};
            d[c0] = -se[1];
            d[c1] = se[0];
            return unit3(d);
        }
    }
    return std::nullopt;
}

// The common frame (e, b, n) of each edge: e from the lower to the higher grid; n the mean of the normals of its
// elements (each turned to the side of the first), less its part along e; b = n × e. On an external edge whose two
// grids hold a translation across it, the frame turns about e to put b or n (the nearer) along the held direction. On
// the edge of a line element alone, n is the orientation vector of the element across the edge (any direction across
// it for a rod, which has none).
// Reference: src/model.rs::Topology::edge_frames.
std::vector<std::array<Vector3, 3>> edgeFrames(const MeshReadingInput& input, const Topology& topology)
{
    const std::size_t edgeCount = topology.edges.size();
    std::vector<Vector3> sum(edgeCount, Vector3{});
    std::vector<std::size_t> count(edgeCount, 0);
    for (std::size_t ie = 0; ie < input.shells.size(); ++ie)
    {
        const Vector3& n = topology.normals[ie];
        const ShellCorners& shell = input.shells[ie];
        for (std::size_t k = 0; k < shell.count; ++k)
        {
            const std::size_t idx = topology.indexOf(shell.at(k), shell.at(k + 1));
            const double s = count[idx] > 0 && dot3(sum[idx], n) < 0.0 ? -1.0 : 1.0;
            sum[idx] = add3(sum[idx], scl3(n, s));
            ++count[idx];
        }
    }
    // the orientation of the first line element of each edge
    std::map<EdgeKey, std::optional<Vector3>> lineOrientation;
    for (const LineGrids& line : input.lines)
        lineOrientation.try_emplace(EdgeKey::of(line.grids[0], line.grids[1]), line.orientation);
    std::vector<std::array<Vector3, 3>> frames;
    frames.reserve(edgeCount);
    for (std::size_t idx = 0; idx < edgeCount; ++idx)
    {
        const EdgeKey edge = topology.edges[idx];
        const Vector3 ev = unit3(sub3(input.grids[edge.higher], input.grids[edge.lower]));
        if (count[idx] == 0)
        {
            const auto line = lineOrientation.find(edge);
            const std::optional<Vector3> orientation =
                line == lineOrientation.end() ? std::optional<Vector3>{} : line->second;
            const auto acrossEdge = [&](const Vector3& v) { return sub3(v, scl3(ev, dot3(v, ev))); };
            const Vector3 seed = std::abs(ev[0]) < 0.6 ? Vector3{1.0, 0.0, 0.0} : Vector3{0.0, 1.0, 0.0};
            Vector3 nv{};
            if (orientation && norm3(acrossEdge(*orientation)) > 0.0)
                nv = unit3(acrossEdge(*orientation));
            else
                nv = unit3(acrossEdge(seed));
            frames.push_back({ev, cross3(nv, ev), nv});
            continue;
        }
        Vector3 nv = unit3(sub3(sum[idx], scl3(ev, dot3(sum[idx], ev))));
        Vector3 bv = cross3(nv, ev);
        if (count[idx] == 1)
        {
            if (const std::optional<Vector3> d = fixedNormalDirection(input, edge.lower, edge.higher, ev))
            {
                if (std::abs(dot3(*d, bv)) >= std::abs(dot3(*d, nv)))
                {
                    bv = scl3(*d, signOf(dot3(*d, bv)));
                    nv = cross3(ev, bv);
                }
                else
                {
                    nv = scl3(*d, signOf(dot3(*d, nv)));
                    bv = cross3(nv, ev);
                }
            }
        }
        frames.push_back({ev, bv, nv});
    }
    return frames;
}

// The unit normal of a shell: the cross product of two sides of a triangle, of the two diagonals of a quadrilateral.
Vector3 shellNormal(std::span<const Vector3> grids, const ShellCorners& shell)
{
    const auto x = [&](std::size_t k) { return grids[shell.grids[k]]; };
    return shell.count == 3 ? unit3(cross3(sub3(x(1), x(0)), sub3(x(2), x(0))))
                            : unit3(cross3(sub3(x(2), x(0)), sub3(x(3), x(1))));
}

// The position of grid `grid` among the grids of a shell.
std::size_t cornerIndex(const ShellCorners& shell, std::size_t grid)
{
    for (std::size_t k = 0; k < shell.count; ++k)
        if (shell.grids[k] == grid)
            return k;
    throw base::InternalError("mesh reading: grid not in the element");
}

// The shell runs along its edge from grid a to grid b (b comes after a in its grids).
bool runsFrom(const ShellCorners& shell, std::size_t a, std::size_t b)
{
    return shell.at(cornerIndex(shell, a) + 1) == b;
}

// Twice the vector area of a shell: the cross product of two sides of a triangle, of the two diagonals of a
// quadrilateral (its length is twice the area of the mean plane, its direction that of shellNormal).
Vector3 twiceVectorArea(std::span<const Vector3> grids, const ShellCorners& shell)
{
    const auto x = [&](std::size_t k) { return grids[shell.grids[k]]; };
    return shell.count == 3 ? cross3(sub3(x(1), x(0)), sub3(x(2), x(0))) : cross3(sub3(x(2), x(0)), sub3(x(3), x(1)));
}

// A shell met by walking round a grid from another one, and its sense against that one: +1 when both turn the same
// way round the surface, −1 when its grids are numbered the other way.
struct ShellAround
{
    std::size_t shell = 0;
    double sense = 1.0;
};

// The shells around grid `grid` on the side of shell `start`, `start` first: those met by walking round the grid
// both ways from it, from a shell to the other shell of an edge at the grid. The walk stops at an edge that is not of
// two shells (the outline, a junction), that is raw, or that is declared sharp. Two shells that run along their
// common edge in opposite senses turn the same way (cornerAngle).
std::vector<ShellAround> shellsAround(const MeshReadingInput& input, const Topology& topology, std::size_t start,
                                      std::size_t grid)
{
    std::vector<ShellAround> around{{start, 1.0}};
    const auto isMet = [&](std::size_t shell)
    { return std::any_of(around.begin(), around.end(), [&](const ShellAround& s) { return s.shell == shell; }); };
    const ShellCorners& first = input.shells[start];
    const std::size_t corner = cornerIndex(first, grid);
    for (const std::size_t firstFar : {first.at(corner + 1), first.at(corner + first.count - 1)})
    {
        std::size_t current = start;
        std::size_t far = firstFar;
        double sense = 1.0;
        while (true)
        {
            const EdgeKey edge = EdgeKey::of(grid, far);
            const std::vector<std::size_t>& owners = topology.edgeElements[topology.indexOf(grid, far)];
            if (owners.size() != 2 || topology.rawEdges.contains(edge) || input.sharpSides.contains(edge))
                break;
            const std::size_t next = owners[0] == current ? owners[1] : owners[0];
            if (isMet(next))
                break; // round the grid
            const ShellCorners& from = input.shells[current];
            const ShellCorners& to = input.shells[next];
            if (runsFrom(from, grid, far) == runsFrom(to, grid, far))
                sense = -sense;
            around.push_back({next, sense});
            // on through the other edge of that shell at the grid
            const std::size_t k = cornerIndex(to, grid);
            far = to.at(k + 1) == far ? to.at(k + to.count - 1) : to.at(k + 1);
            current = next;
        }
    }
    return around;
}

// The normal of a flattened triangle (Topology::normals): the unit sum of the vector areas of the shells around its
// three grids, each turned as the triangle is. A shell counts once for each grid it shares with the triangle, the
// triangle itself three times: on rows of flattened triangles, whose planes lean one way and the other by turns,
// the shells around a grid lean both ways alike and the sum is along the normal of the surface. `own` where the sum
// vanishes.
Vector3 normalAround(const MeshReadingInput& input, const Topology& topology, std::size_t triangle, const Vector3& own)
{
    Vector3 sum{};
    for (const std::size_t grid : input.shells[triangle].view())
        for (const ShellAround& met : shellsAround(input, topology, triangle, grid))
            sum = add3(sum, scl3(twiceVectorArea(input.grids, input.shells[met.shell]), met.sense));
    const double length = norm3(sum);
    return length > 0.0 ? scl3(sum, 1.0 / length) : own;
}

// The unit normal of shell `shell` of the topology at its grid `grid`, as the angles of the reading take it:
// cornerNormal, or the normal of the elements around a flattened triangle (Topology::normals).
Vector3 readingCornerNormal(const MeshReadingInput& input, const Topology& topology, std::size_t shell,
                            std::size_t grid)
{
    if (topology.isFlattened[shell])
        return topology.normals[shell];
    return cornerNormal(input.grids, input.shells[shell], grid, topology.normals[shell]);
}

// The angle (radians, 0 to π) between the surfaces of two shells of the topology at grid `grid` of their common edge
// `grid` − `other`: cornerAngle with the normals of readingCornerNormal.
double readingCornerAngle(const MeshReadingInput& input, const Topology& topology, std::size_t first,
                          std::size_t second, std::size_t grid, std::size_t other)
{
    const Vector3 n1 = readingCornerNormal(input, topology, first, grid);
    const Vector3 n2 = readingCornerNormal(input, topology, second, grid);
    // two shells that run along the edge in the same sense turn opposite ways about it
    const bool sameSense = runsFrom(input.shells[first], grid, other) == runsFrom(input.shells[second], grid, other);
    return std::acos(std::clamp((sameSense ? -1.0 : 1.0) * dot3(n1, n2), -1.0, 1.0));
}

// The unit direction into a shell, normal to its edge a − d: from a to the centroid of its grids, less its part along
// the edge.
// Reference: src/model.rs::Reconstruction::across.
Vector3 directionInto(const MeshReadingInput& input, const ShellCorners& shell, std::size_t a, std::size_t d)
{
    Vector3 centroid{};
    for (std::size_t k = 0; k < shell.count; ++k)
        centroid = add3(centroid, scl3(input.grids[shell.grids[k]], 1.0 / static_cast<double>(shell.count)));
    const Vector3 ed = unit3(sub3(input.grids[d], input.grids[a]));
    const Vector3 v = sub3(centroid, input.grids[a]);
    return unit3(sub3(v, scl3(ed, dot3(v, ed))));
}

// The pairs of shells of an edge that face each other across it (positions in `shells`): the two shells of an edge
// of two; at a junction of more, each shell and the one whose direction into it is the most opposite, when the choice
// is mutual and the two directions are opposite at all.
// Reference: src/model.rs::Reconstruction::facing.
std::vector<std::pair<std::size_t, std::size_t>> facingPairs(const MeshReadingInput& input,
                                                             const std::vector<std::size_t>& shells,
                                                             const EdgeKey& edge)
{
    if (shells.size() < 2)
        return {};
    if (shells.size() == 2)
        return {{0, 1}};
    std::vector<Vector3> directions;
    for (const std::size_t shell : shells)
        directions.push_back(directionInto(input, input.shells[shell], edge.lower, edge.higher));
    std::vector<std::size_t> best(shells.size());
    for (std::size_t i = 0; i < shells.size(); ++i)
    {
        // the first of the most opposite directions
        std::optional<std::size_t> bestOther;
        double bestDot = 0.0;
        for (std::size_t o = 0; o < shells.size(); ++o)
        {
            const double d = dot3(directions[i], directions[o]);
            if (o != i && (!bestOther || d < bestDot))
            {
                bestOther = o;
                bestDot = d;
            }
        }
        best[i] = *bestOther;
    }
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    for (std::size_t i = 0; i < shells.size(); ++i)
        if (best[best[i]] == i && i < best[i] && dot3(directions[i], directions[best[i]]) < 0.0)
            pairs.emplace_back(i, best[i]);
    return pairs;
}

// A declaration names the edge whole, or the side of one of the two shells.
bool namesSide(const std::map<EdgeKey, std::set<std::size_t>>& sides, const EdgeKey& edge, std::size_t first,
               std::size_t second)
{
    const auto found = sides.find(edge);
    if (found == sides.end())
        return false;
    return found->second.contains(MeshReadingInput::WHOLE_EDGE) || found->second.contains(first) ||
           found->second.contains(second);
}

// The normal declared at grid `grid` for the whole grid (the surface has one tangent plane there), or null.
const Vector3* normalOfWholeGrid(const MeshReadingInput& input, std::size_t grid)
{
    const auto found = input.declaredNormals.find(grid);
    if (found == input.declaredNormals.end())
        return nullptr;
    for (const DeclaredNormal& normal : found->second)
        if (normal.shell == MeshReadingInput::WHOLE_GRID)
            return &normal.normal;
    return nullptr;
}

// Whether the normals declared for whole grids say that the surface does not fold between shells `first` and
// `second` along `edge`: one of the two grids of the edge at least has such a normal, and at each grid that has one
// both shells can take it (within DECLARED_NORMAL_LARGEST_ANGLE of their normals there). One normal given at a grid
// of a true fold is far from one side at least: the edge is then left to the angle, and the normal is refused for a
// grid of several sides as before.
bool isSmoothByDeclaredNormals(const MeshReadingInput& input, const Topology& topology, std::size_t first,
                               std::size_t second, const EdgeKey& edge)
{
    bool hasNormal = false;
    for (const std::size_t grid : {edge.lower, edge.higher})
    {
        const Vector3* declared = normalOfWholeGrid(input, grid);
        if (declared == nullptr)
            continue;
        hasNormal = true;
        for (const std::size_t shell : {first, second})
        {
            const Vector3 own = readingCornerNormal(input, topology, shell, grid);
            // the angle of the two directions whatever their senses
            const double angle = std::atan2(norm3(cross3(own, *declared)), std::abs(dot3(own, *declared)));
            if (angle > DECLARED_NORMAL_LARGEST_ANGLE)
                return false;
        }
    }
    return hasNormal;
}

// What decided the pairs of shells of one edge.
struct PairReasons
{
    bool isDeclared = false;     // a sharp or smooth declaration decided a pair
    bool isSharpByAngle = false; // the angle made a pair sharp
    bool isSmoothByAngle = false;
};

// The state of one edge and the smooth partners of its shells (Topology::states, Topology::partners).
std::pair<EdgeReading, std::map<std::size_t, std::size_t>> readEdgeState(const MeshReadingInput& input,
                                                                        const Topology& topology, std::size_t index)
{
    const EdgeKey edge = topology.edges[index];
    const std::vector<std::size_t>& shells = topology.edgeElements[index];
    const bool isRaw = topology.rawEdges.contains(edge);
    EdgeReading reading;
    std::map<std::size_t, std::size_t> partners;
    PairReasons reasons;
    for (const auto& [i, j] : facingPairs(input, shells, edge))
    {
        const double angle =
            std::fmax(readingCornerAngle(input, topology, shells[i], shells[j], edge.lower, edge.higher),
                      readingCornerAngle(input, topology, shells[i], shells[j], edge.higher, edge.lower));
        reading.angle = std::fmax(reading.angle, angle);
        bool isSmooth = true;
        if (isRaw)
        {
            // the two shells keep each other: the reading asks the raw edges apart
        }
        else if (namesSide(input.sharpSides, edge, shells[i], shells[j]))
        {
            isSmooth = false;
            reasons.isDeclared = true;
        }
        else if (namesSide(input.smoothSides, edge, shells[i], shells[j]))
        {
            reasons.isDeclared = true;
        }
        else if (isSmoothByDeclaredNormals(input, topology, shells[i], shells[j], edge))
        {
            // One normal declared for a whole grid says that the surface does not fold there: it comes before the
            // angle, which a mesh coarse for its curvature passes without a fold (4 elements over a quarter of a
            // circle turn by 22.5 degrees each), and the normal would otherwise be refused for a grid of several
            // sides. A fold through such a grid is declared: a sharp edge, and one normal for each of its sides.
            reasons.isDeclared = true;
        }
        else if (input.foldAngle)
        {
            isSmooth = *input.foldAngle > 0.0 && angle <= *input.foldAngle + FOLD_ANGLE_ROUND_OFF;
            (isSmooth ? reasons.isSmoothByAngle : reasons.isSharpByAngle) = true;
        }
        if (isSmooth)
        {
            partners[shells[i]] = shells[j];
            partners[shells[j]] = shells[i];
        }
    }
    if (isRaw)
    {
        reading.state = EdgeState::Raw;
        reading.origin = input.rawEdges.contains(edge) ? EdgeStateOrigin::Declared : EdgeStateOrigin::RawElement;
        return {reading, partners};
    }
    if (shells.size() < 2)
        return {reading, partners};
    const bool isSharp = partners.size() < shells.size();
    reading.state = isSharp ? EdgeState::Sharp : EdgeState::Smooth;
    if (reasons.isDeclared)
        reading.origin = EdgeStateOrigin::Declared;
    else if (reasons.isSharpByAngle)
        reading.origin = EdgeStateOrigin::Angle;
    else if (isSharp)
        reading.origin = EdgeStateOrigin::Junction;
    else
        reading.origin = reasons.isSmoothByAngle ? EdgeStateOrigin::Angle : EdgeStateOrigin::Unmeasured;
    return {reading, partners};
}

std::size_t addEdge(Topology& topology, const EdgeKey& key)
{
    const auto [it, added] = topology.edgeIndex.try_emplace(key, topology.edges.size());
    if (added)
    {
        topology.edges.push_back(key);
        topology.edgeElements.emplace_back();
    }
    return it->second;
}

// ---- the declared normals (MeshReadingInput::declaredNormals) ---------------------------------------------------

// Below this sine of their angle two normals declared for one sheet are the same normal (a preprocessor may write
// one per element of the sheet, each from its own evaluation of the surface); the first is kept.
constexpr double SAME_DECLARED_NORMAL_SINE = 1e-6;

// The angle (radians, 0 to π/2) between two unit normals whatever their senses.
double angleOfDirections(const Vector3& first, const Vector3& second)
{
    return std::atan2(norm3(cross3(first, second)), std::abs(dot3(first, second)));
}

// The shells at each grid that has a declared normal, in the order of the shells.
std::map<std::size_t, std::vector<std::size_t>> shellsAtDeclaredGrids(const MeshReadingInput& input)
{
    std::map<std::size_t, std::vector<std::size_t>> shellsAt;
    for (std::size_t ie = 0; ie < input.shells.size(); ++ie)
        for (const std::size_t grid : input.shells[ie].view())
            if (input.declaredNormals.contains(grid))
                shellsAt[grid].push_back(ie);
    return shellsAt;
}

// The sheets of the surface at a grid: the shells there (`shells`) in groups that the walk around the grid joins,
// from a shell to the shell it is smooth with across an edge at the grid that is not raw. Returns, for each shell
// (by its place in `shells`), the place of the first shell of its sheet.
std::vector<std::size_t> sheetsAt(const MeshReadingInput& input, const Topology& topology, std::size_t grid,
                                  const std::vector<std::size_t>& shells)
{
    std::vector<std::size_t> sheet(shells.size());
    for (std::size_t i = 0; i < shells.size(); ++i)
        sheet[i] = i;
    const auto placeOf = [&](std::size_t shell)
    { return static_cast<std::size_t>(std::find(shells.begin(), shells.end(), shell) - shells.begin()); };
    const auto join = [&](std::size_t i, std::size_t j)
    {
        const std::size_t from = std::max(sheet[i], sheet[j]);
        const std::size_t to = std::min(sheet[i], sheet[j]);
        for (std::size_t& s : sheet)
            if (s == from)
                s = to;
    };
    for (std::size_t i = 0; i < shells.size(); ++i)
    {
        const ShellCorners& shell = input.shells[shells[i]];
        const std::size_t k = cornerIndex(shell, grid);
        for (const std::size_t far : {shell.at(k + 1), shell.at(k + shell.count - 1)})
        {
            if (topology.isRaw(grid, far))
                continue;
            const std::map<std::size_t, std::size_t>& partners = topology.partners[topology.indexOf(grid, far)];
            if (const auto partner = partners.find(shells[i]); partner != partners.end())
                join(i, placeOf(partner->second));
        }
    }
    return sheet;
}

// Gives the shells of the mesh the normals declared at their grids (Topology::declaredNormals), sheet by sheet, and
// lists those that cannot be applied (Topology::declaredNormalProblems): one normal for a grid of several sheets, two
// different normals for one sheet, a normal far from that of a shell of its sheet at the grid.
void resolveDeclaredNormals(const MeshReadingInput& input, Topology& topology)
{
    const std::map<std::size_t, std::vector<std::size_t>> shellsAt = shellsAtDeclaredGrids(input);
    for (const auto& [grid, declared] : input.declaredNormals)
    {
        const auto found = shellsAt.find(grid);
        if (found == shellsAt.end())
            continue; // no shell at the grid: nothing takes the normal
        const std::vector<std::size_t>& shells = found->second;
        const std::vector<std::size_t> sheet = sheetsAt(input, topology, grid, shells);
        const bool hasOneSheet = std::all_of(sheet.begin(), sheet.end(), [](std::size_t s) { return s == 0; });
        // the normal of each sheet, by the place of its first shell
        std::map<std::size_t, Vector3> normalOfSheet;
        for (const DeclaredNormal& normal : declared)
        {
            const bool isWhole = normal.shell == MeshReadingInput::WHOLE_GRID;
            if (isWhole && !hasOneSheet)
            {
                topology.declaredNormalProblems.push_back(
                    {DeclaredNormalProblem::Kind::SeveralSheets, grid, normal.shell, 0.0});
                continue;
            }
            const auto place = isWhole ? shells.begin() : std::find(shells.begin(), shells.end(), normal.shell);
            if (place == shells.end())
                continue; // a shell that is not at the grid: the integrator reports it
            const std::size_t first = sheet[static_cast<std::size_t>(place - shells.begin())];
            const auto [kept, added] = normalOfSheet.try_emplace(first, normal.normal);
            if (!added && norm3(cross3(kept->second, normal.normal)) > SAME_DECLARED_NORMAL_SINE)
                topology.declaredNormalProblems.push_back({DeclaredNormalProblem::Kind::TwoNormals, grid,
                                                           isWhole ? shells.front() : normal.shell,
                                                           angleOfDirections(kept->second, normal.normal)});
        }
        for (std::size_t i = 0; i < shells.size(); ++i)
        {
            const auto normal = normalOfSheet.find(sheet[i]);
            if (normal == normalOfSheet.end())
                continue;
            const Vector3 own = readingCornerNormal(input, topology, shells[i], grid);
            const double angle = angleOfDirections(own, normal->second);
            if (angle > DECLARED_NORMAL_LARGEST_ANGLE)
            {
                topology.declaredNormalProblems.push_back(
                    {DeclaredNormalProblem::Kind::AgainstShell, grid, shells[i], angle});
                continue;
            }
            // on the side of the shell
            const Vector3 turned = dot3(normal->second, own) < 0.0 ? scl3(normal->second, -1.0) : normal->second;
            topology.declaredNormals[{shells[i], grid}] = DeclaredNormalReading{turned, angle};
        }
    }
}

} // namespace

std::set<EdgeKey> rawEdgeSet(const MeshReadingInput& input)
{
    std::set<EdgeKey> raw = input.rawEdges;
    for (const std::size_t ie : input.rawElements)
    {
        const ShellCorners& shell = input.shells.at(ie);
        for (std::size_t k = 0; k < shell.count; ++k)
        {
            // an edge declared smooth or sharp keeps that state: the declaration of an edge comes before that of an
            // element
            const EdgeKey edge = EdgeKey::of(shell.at(k), shell.at(k + 1));
            if (!input.smoothSides.contains(edge) && !input.sharpSides.contains(edge))
                raw.insert(edge);
        }
    }
    return raw;
}

bool isFlattenedTriangle(std::span<const Vector3> grids, const ShellCorners& shell, const Vector3& normal)
{
    if (shell.count != 3)
        return false;
    // the sides of the triangle as seen along the normal: from grid k to the next, less their part along it
    const auto side = [&](std::size_t k)
    {
        const Vector3 d = sub3(grids[shell.at(k + 1)], grids[shell.at(k)]);
        return sub3(d, scl3(normal, dot3(d, normal)));
    };
    // the longest side a − b and the grid p that faces it
    std::size_t longest = 0;
    double longestSquared = -1.0;
    for (std::size_t k = 0; k < 3; ++k)
    {
        const Vector3 d = side(k);
        if (dot3(d, d) > longestSquared)
        {
            longest = k;
            longestSquared = dot3(d, d);
        }
    }
    const Vector3 ab = side(longest);
    const Vector3 bp = side(longest + 1);
    const Vector3 ap = add3(ab, bp);
    // With L the length of a − b, h the height of p on it, d_α and d_β the distances of the foot of p from a and b
    // (both positive: the foot is inside the longest edge): tan α + tan β = h / d_α + h / d_β = h L / (d_α d_β), with
    // h L = |ab × ap| and d_α d_β = (ap · ab)(pb · ab) / L².
    const double twiceArea = norm3(cross3(ab, ap));
    const double feet = dot3(ap, ab) * -dot3(bp, ab);
    return twiceArea * longestSquared < FLATTENED_TRIANGLE_TANGENTS * feet;
}

Vector3 cornerNormal(std::span<const Vector3> grids, const ShellCorners& shell, std::size_t grid,
                     const Vector3& fallback)
{
    const std::size_t k = cornerIndex(shell, grid);
    const Vector3& x = grids[grid];
    const Vector3 normal =
        cross3(sub3(grids[shell.at(k + 1)], x), sub3(grids[shell.at(k + shell.count - 1)], x));
    return norm3(normal) > 0.0 ? unit3(normal) : fallback;
}

double cornerAngle(std::span<const Vector3> grids, const ShellCorners& first, const ShellCorners& second,
                   std::size_t grid, std::size_t other)
{
    const Vector3 n1 = cornerNormal(grids, first, grid, shellNormal(grids, first));
    const Vector3 n2 = cornerNormal(grids, second, grid, shellNormal(grids, second));
    // two shells that run along the edge in the same sense turn opposite ways about it
    const double sense = runsFrom(first, grid, other) == runsFrom(second, grid, other) ? -1.0 : 1.0;
    return std::acos(std::clamp(sense * dot3(n1, n2), -1.0, 1.0));
}

std::size_t Topology::indexOf(std::size_t a, std::size_t b) const
{
    const auto it = edgeIndex.find(EdgeKey::of(a, b));
    if (it == edgeIndex.end())
        throw base::InternalError("mesh reading: no edge between the two grids");
    return it->second;
}

Topology Topology::fromMesh(const MeshReadingInput& input, base::ThreadPool* pool)
{
    Topology topology;
    topology.rawEdges = rawEdgeSet(input);
    topology.normals.reserve(input.shells.size());
    for (std::size_t ie = 0; ie < input.shells.size(); ++ie)
    {
        const ShellCorners& shell = input.shells[ie];
        topology.normals.push_back(shellNormal(input.grids, shell));
        for (std::size_t k = 0; k < shell.count; ++k)
        {
            const std::size_t idx = addEdge(topology, EdgeKey::of(shell.at(k), shell.at(k + 1)));
            topology.edgeElements[idx].push_back(ie);
        }
    }
    // the edges of the line elements that no shell has: straight, read from nothing
    for (const LineGrids& line : input.lines)
        static_cast<void>(addEdge(topology, EdgeKey::of(line.grids[0], line.grids[1])));
    // A flattened triangle takes the normal of the shells around it. The normals are replaced together, each from
    // the planes of the shells: the order of the shells plays no part.
    topology.isFlattened.resize(input.shells.size(), false);
    std::vector<Vector3> normals = topology.normals;
    for (std::size_t ie = 0; ie < input.shells.size(); ++ie)
    {
        if (input.shells[ie].count != 3)
            continue;
        const Vector3 around = normalAround(input, topology, ie, topology.normals[ie]);
        topology.isFlattened[ie] = isFlattenedTriangle(input.grids, input.shells[ie], around);
        if (topology.isFlattened[ie])
            normals[ie] = around;
    }
    topology.normals = std::move(normals);
    topology.frames = edgeFrames(input, topology);
    const std::size_t edgeCount = topology.edges.size();
    topology.states.reserve(edgeCount);
    topology.partners.reserve(edgeCount);
    for (std::size_t e = 0; e < edgeCount; ++e)
    {
        auto [state, partners] = readEdgeState(input, topology, e);
        topology.states.push_back(state);
        topology.partners.push_back(std::move(partners));
    }
    resolveDeclaredNormals(input, topology);
    // PERFORMANCE: the curves of the edges are read on the pool, by pieces of edges that follow each other in the
    // order of their grids (neighbours on the mesh: the threads seldom ask for the same quantity at the same time).
    // The reading was the largest part of the set-up left on one thread (a fifth of it on six threads, 4 608
    // triangles: 242 ms, 96 ms on the pool). On a mesh with triangles the edges are read one after the other until
    // the normals of the triangles have been made to agree, which the first edge that asks for one starts, as on
    // one thread.
    detail::SurfaceReconstruction reading(input, topology, pool);
    std::vector<Vector3> bulges(edgeCount, Vector3{});
    const auto readEdge = [&](std::size_t e)
    {
        if (!topology.edgeElements[e].empty())
            bulges[e] = reading.bulge(topology.edges[e].lower, topology.edges[e].higher);
    };
    std::size_t firstShared = 0;
    while (firstShared < edgeCount && !reading.isShareable())
        readEdge(firstShared++);
    base::parallelFor(pool, edgeCount - firstShared, READING_PIECE_EDGES,
                      [&](std::size_t begin, std::size_t end)
                      {
                          for (std::size_t e = firstShared + begin; e < firstShared + end; ++e)
                              readEdge(e);
                      });
    std::vector<double> weights(edgeCount, std::numeric_limits<double>::quiet_NaN());
    for (std::size_t e = 0; e < edgeCount; ++e)
    {
        const Vector3* na = reading.sectionNormal(topology.edges[e].lower, topology.edges[e].higher);
        const Vector3* nb = reading.sectionNormal(topology.edges[e].higher, topology.edges[e].lower);
        // the cosine of half the angle of the normals at the two grids
        if (na != nullptr && nb != nullptr)
            weights[e] = std::sqrt(std::fmax(0.5 * (1.0 + dot3(*na, *nb)), 0.0));
    }
    reading.releaseCaches();
    topology.bulges = std::move(bulges);
    topology.weights = std::move(weights);
    return topology;
}

ElementAxes elementAxes(const std::array<Vector3, 4>& x)
{
    const Vector3 k = unit3(cross3(sub3(x[2], x[0]), sub3(x[3], x[1])));
    const Vector3 v12 = sub3(x[1], x[0]);
    const Vector3 i = unit3(sub3(v12, scl3(k, dot3(v12, k))));
    const Vector3 j = cross3(k, i);
    // coordinates in the mean plane, from grid 1
    const auto planar = [&](const Vector3& p)
    {
        const Vector3 d = sub3(p, x[0]);
        return std::array<double, 2>{dot3(d, i), dot3(d, j)};
    };
    const std::array<double, 2> u0 = planar(x[0]);
    const std::array<double, 2> u1 = planar(x[1]);
    const std::array<double, 2> u2 = planar(x[2]);
    const std::array<double, 2> u3 = planar(x[3]);
    const double x31 = u2[0] - u0[0];
    const double y31 = u2[1] - u0[1];
    const double x42 = u3[0] - u1[0];
    const double y42 = u3[1] - u1[1];
    const double aa = std::hypot(x31, y31);
    const double bb = std::hypot(x42, y42);
    // the bisector of the two diagonals
    const double exi = x31 / aa - x42 / bb;
    const double exj = y31 / aa - y42 / bb;
    const Vector3 xe = unit3(add3(scl3(i, exi), scl3(j, exj)));
    return {{xe, cross3(k, xe), k}, i};
}

ElementAxes elementAxesTriangle(const std::array<Vector3, 3>& x)
{
    const Vector3 k = unit3(cross3(sub3(x[1], x[0]), sub3(x[2], x[0])));
    const Vector3 i = unit3(sub3(x[1], x[0]));
    return {{i, cross3(k, i), k}, i};
}

ElementAxes elementAxesTriangle(const std::array<Vector3, 3>& x, const Vector3& normal)
{
    const Vector3 side = sub3(x[1], x[0]);
    const Vector3 i = unit3(sub3(side, scl3(normal, dot3(side, normal))));
    return {{i, cross3(normal, i), normal}, i};
}

} // namespace oos::elements::mixedHybrid
