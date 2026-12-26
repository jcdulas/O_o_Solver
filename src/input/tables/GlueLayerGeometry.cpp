#include "oos/input/tables/GlueLayerGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <utility>

namespace oos::input
{

namespace
{

// Two faces lie on one another when the angle of their planes is under 60°, and a shell stands on a face when its plane
// makes more than 60° with it: the cosine of both limits.
constexpr double FACING_COSINE = 0.5;
// The points along an edge or a direction of a common part, and through the thickness of an edge.
constexpr std::size_t LOBATTO_POINTS = 4;
constexpr std::size_t SOLID_POINTS = 3;
constexpr std::size_t THICKNESS_POINTS = 2;
// A side of a common part shorter than this share of the size of the face is none, as is a part of an edge.
constexpr double SMALLEST_SIDE = 1.0e-7;

struct RulePoint
{
    double at;
    double weight;
};

// The rules on [−1, 1].
const std::vector<RulePoint>& lobattoRule()
{
    static const std::vector<RulePoint> RULE{
        {-1.0, 1.0 / 6.0}, {-0.4472135954999579, 5.0 / 6.0}, {0.4472135954999579, 5.0 / 6.0}, {1.0, 1.0 / 6.0}};
    static_assert(LOBATTO_POINTS == 4);
    return RULE;
}

const std::vector<RulePoint>& gaussRule(std::size_t count)
{
    static const std::array<std::vector<RulePoint>, 4> RULES{
        std::vector<RulePoint>{{-0.5773502691896257, 1.0}, {0.5773502691896257, 1.0}},
        std::vector<RulePoint>{{-0.7745966692414834, 5.0 / 9.0}, {0.0, 8.0 / 9.0}, {0.7745966692414834, 5.0 / 9.0}},
        std::vector<RulePoint>{{-0.8611363115940526, 0.3478548451374538},
                               {-0.3399810435848563, 0.6521451548625461},
                               {0.3399810435848563, 0.6521451548625461},
                               {0.8611363115940526, 0.3478548451374538}},
        std::vector<RulePoint>{{-0.9061798459386640, 0.2369268850561891},
                               {-0.5384693101056831, 0.4786286704993665},
                               {0.0, 0.5688888888888889},
                               {0.5384693101056831, 0.4786286704993665},
                               {0.9061798459386640, 0.2369268850561891}}};
    return RULES[count - 2];
}

struct PlanePoint
{
    double x = 0.0;
    double y = 0.0;
};
using Polygon = std::vector<PlanePoint>;

PlanePoint operator-(const PlanePoint& a, const PlanePoint& b)
{
    return {a.x - b.x, a.y - b.y};
}
double cross(const PlanePoint& a, const PlanePoint& b)
{
    return a.x * b.y - a.y * b.x;
}
double length(const PlanePoint& a)
{
    return std::hypot(a.x, a.y);
}

// The tangent plane of a face at its centre, with two axes in it.
struct Plane
{
    base::Vec3 origin;
    base::Vec3 along;
    base::Vec3 across;
    base::Vec3 normal;

    [[nodiscard]] PlanePoint of(const base::Vec3& x) const
    {
        return {base::dot(x - origin, along), base::dot(x - origin, across)};
    }
};

std::optional<Plane> planeOf(const GlueLayerFace& face)
{
    Plane plane;
    plane.origin = face.pointAt(face.centre());
    plane.normal = face.normalAt(face.centre());
    if (!(base::dot(plane.normal, plane.normal) > 0.0))
        return std::nullopt;
    const base::Vec3 tangent = face.tangentsAt(face.centre())[0];
    plane.along = base::normalized(tangent - base::dot(tangent, plane.normal) * plane.normal);
    plane.across = base::cross(plane.normal, plane.along);
    return plane;
}

// The polygon of the corners of a face in a plane, counterclockwise.
Polygon polygonOf(const GlueLayerFace& face, const Plane& plane)
{
    Polygon polygon;
    for (std::size_t k = 0; k < face.cornerCount(); ++k)
        polygon.push_back(plane.of(face.positions[k]));
    double area = 0.0;
    for (std::size_t k = 0; k < polygon.size(); ++k)
        area += cross(polygon[k], polygon[(k + 1) % polygon.size()]);
    if (area < 0.0)
        std::reverse(polygon.begin(), polygon.end());
    return polygon;
}

// The part of `polygon` inside the convex polygon `window`, both counterclockwise.
Polygon clipped(Polygon polygon, const Polygon& window)
{
    for (std::size_t k = 0; k < window.size() && !polygon.empty(); ++k)
    {
        const PlanePoint a = window[k];
        const PlanePoint side = window[(k + 1) % window.size()] - a;
        const auto inside = [&](const PlanePoint& p) { return cross(side, p - a); };
        Polygon kept;
        for (std::size_t i = 0; i < polygon.size(); ++i)
        {
            const PlanePoint& p = polygon[(i + polygon.size() - 1) % polygon.size()];
            const PlanePoint& q = polygon[i];
            const double atP = inside(p);
            const double atQ = inside(q);
            if ((atP > 0.0) != (atQ > 0.0))
            {
                const double s = atP / (atP - atQ);
                kept.push_back({p.x + s * (q.x - p.x), p.y + s * (q.y - p.y)});
            }
            if (atQ > 0.0)
                kept.push_back(q);
        }
        polygon = std::move(kept);
    }
    return polygon;
}

// Without the sides shorter than `smallest`, and without the corners that lie on the line of their neighbours: a
// quadrilateral cut by nothing stays one.
Polygon withoutFlatCorners(const Polygon& polygon, double smallest)
{
    Polygon apart;
    for (const PlanePoint& p : polygon)
        if (apart.empty() || length(p - apart.back()) > smallest)
            apart.push_back(p);
    while (apart.size() > 1 && length(apart.front() - apart.back()) <= smallest)
        apart.pop_back();
    Polygon out;
    for (std::size_t k = 0; k < apart.size(); ++k)
    {
        const PlanePoint& previous = apart[(k + apart.size() - 1) % apart.size()];
        const PlanePoint& next = apart[(k + 1) % apart.size()];
        // the height of the corner over the line of its neighbours
        const double base = length(next - previous);
        if (base > 0.0 && std::fabs(cross(apart[k] - previous, next - previous)) / base > smallest)
            out.push_back(apart[k]);
    }
    return out;
}

// The local coordinates of the point of `face` that projects on `target` in `plane`, by Newton's method.
std::optional<FaceCoordinates> coordinatesOver(const GlueLayerFace& face, const Plane& plane, const PlanePoint& target)
{
    constexpr int MAX_ITERATIONS = 30;
    constexpr double CONVERGED_STEP = 1.0e-13;
    FaceCoordinates c = face.centre();
    for (int iteration = 0; iteration < MAX_ITERATIONS; ++iteration)
    {
        const PlanePoint r = target - plane.of(face.pointAt(c));
        const std::array<base::Vec3, 2> tangents = face.tangentsAt(c);
        const PlanePoint a{base::dot(tangents[0], plane.along), base::dot(tangents[0], plane.across)};
        const PlanePoint b{base::dot(tangents[1], plane.along), base::dot(tangents[1], plane.across)};
        const double determinant = cross(a, b);
        if (determinant == 0.0)
            return std::nullopt;
        const double dXi = cross(r, b) / determinant;
        const double dEta = cross(a, r) / determinant;
        c.xi += dXi;
        c.eta += dEta;
        if (!std::isfinite(c.xi) || !std::isfinite(c.eta))
            return std::nullopt;
        if (std::fabs(dXi) + std::fabs(dEta) < CONVERGED_STEP)
            break;
    }
    return c;
}

// The point of the middle surface of a face (its own surface for a solid) at local coordinates.
base::Vec3 middleSurfaceAt(const GlueLayerFace& face, FaceCoordinates at)
{
    const base::Vec3 x = face.pointAt(at);
    return face.offset != 0.0 ? x + face.offset * face.normalAt(at) : x;
}

// The rule of the common part of two faces, for a part of four sides or for the triangles of another.
const std::vector<RulePoint>& partRule(const GlueLayerFace& first, const GlueLayerFace& second, bool isTriangle)
{
    if (first.isShell || second.isShell)
        return lobattoRule();
    const bool isQuadratic = first.pointCount > 4 || second.pointCount > 4;
    return gaussRule(SOLID_POINTS + (isQuadratic ? 1 : 0) + (isTriangle ? 1 : 0));
}

// The shell of an edge at the end of its section: the unit directions along the edge and out of the shell across it.
struct EdgeEnd
{
    base::Vec3 start;
    base::Vec3 along;
    base::Vec3 outward;
    base::Vec3 normal; // of the shell at the middle of the edge
    double length = 0.0;
};

std::optional<EdgeEnd> edgeEndOf(const GlueLayerFace& face, std::size_t edge)
{
    EdgeEnd end;
    end.start = face.positions[edge];
    const base::Vec3 chord = face.positions[(edge + 1) % face.cornerCount()] - end.start;
    end.length = base::norm(chord);
    end.normal = face.normalAt(face.onEdge(edge, 0.5));
    if (!(end.length > 0.0) || !(base::dot(end.normal, end.normal) > 0.0))
        return std::nullopt;
    end.along = chord / end.length;
    // the corners turn counterclockwise about the normal, so the shell is on the left of its edges
    end.outward = base::cross(end.along, end.normal);
    return end;
}

// The point of the section of an edge at the fraction u of its length and the height z over the middle surface.
base::Vec3 sectionPoint(const GlueLayerFace& face, std::size_t edge, double u, double z)
{
    const FaceCoordinates at = face.onEdge(edge, u);
    return face.pointAt(at) + (face.offset + z) * face.normalAt(at);
}

// The side of `face` (in [0, corners)) that the coordinates on the face lie on, when they do.
std::optional<std::size_t> sideAt(const GlueLayerFace& face, FaceCoordinates at)
{
    constexpr double ON_SIDE = 1.0e-6;
    if (face.cornerCount() == 3)
    {
        if (at.eta <= ON_SIDE)
            return 0;
        if (at.xi + at.eta >= 1.0 - ON_SIDE)
            return 1;
        if (at.xi <= ON_SIDE)
            return 2;
        return std::nullopt;
    }
    if (at.eta <= -1.0 + ON_SIDE)
        return 0;
    if (at.xi >= 1.0 - ON_SIDE)
        return 1;
    if (at.eta >= 1.0 - ON_SIDE)
        return 2;
    if (at.xi <= -1.0 + ON_SIDE)
        return 3;
    return std::nullopt;
}

} // namespace

FaceCoordinates GlueLayerFace::centre() const noexcept
{
    return cornerCount() == 3 ? FaceCoordinates{1.0 / 3.0, 1.0 / 3.0} : FaceCoordinates{0.0, 0.0};
}

FaceCoordinates GlueLayerFace::onEdge(std::size_t edge, double u) const noexcept
{
    constexpr std::array<FaceCoordinates, 4> QUADRILATERAL{{{-1.0, -1.0}, {1.0, -1.0}, {1.0, 1.0}, {-1.0, 1.0}}};
    constexpr std::array<FaceCoordinates, 3> TRIANGLE{{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}}};
    const bool isTriangle = cornerCount() == 3;
    const FaceCoordinates a = isTriangle ? TRIANGLE[edge % 3] : QUADRILATERAL[edge % 4];
    const FaceCoordinates b = isTriangle ? TRIANGLE[(edge + 1) % 3] : QUADRILATERAL[(edge + 1) % 4];
    return {a.xi + u * (b.xi - a.xi), a.eta + u * (b.eta - a.eta)};
}

GlueLayerFace GlueLayerFace::asFound() const noexcept
{
    GlueLayerFace face = *this;
    face.halfThickness = halfThicknessFound;
    face.offset = offsetFound;
    return face;
}

base::Vec3 GlueLayerFace::middle() const noexcept
{
    base::Vec3 sum{};
    for (std::size_t k = 0; k < cornerCount(); ++k)
        sum = sum + positions[k];
    return sum / static_cast<double>(cornerCount());
}

double GlueLayerFace::radius() const noexcept
{
    const base::Vec3 centre = middle();
    double largest = 0.0;
    for (std::size_t k = 0; k < cornerCount(); ++k)
        largest = std::max(largest, base::norm(positions[k] - centre));
    return largest;
}

double GlueLayerFace::size() const noexcept
{
    double longest = 0.0;
    for (std::size_t k = 0; k < cornerCount(); ++k)
        longest = std::max(longest, base::norm(positions[(k + 1) % cornerCount()] - positions[k]));
    return longest;
}

void appendFacePoints(const GlueLayerFace& first, const GlueLayerFace& second, const GlueLayerTolerances& tolerances,
                      std::vector<GlueLayerPoint>& points)
{
    const std::optional<Plane> plane = planeOf(first);
    if (!plane)
        return;
    // The outward normals of two solids that touch are opposed; a shell has two skins.
    const bool areSolids = !first.isShell && !second.isShell;
    const auto areFacing = [&](const base::Vec3& a, const base::Vec3& b)
    {
        const double cosine = base::dot(a, b);
        return areSolids ? cosine <= -FACING_COSINE : std::fabs(cosine) >= FACING_COSINE;
    };
    if (!areFacing(plane->normal, second.normalAt(second.centre())))
        return;
    const Polygon part =
        withoutFlatCorners(clipped(polygonOf(second, *plane), polygonOf(first, *plane)), SMALLEST_SIDE * first.size());
    if (part.size() < 3)
        return;
    const double thickness = first.halfThickness + second.halfThickness;
    const GlueLayerFace firstFound = first.asFound();
    const GlueLayerFace secondFound = second.asFound();
    const double thicknessFound = firstFound.halfThickness + secondFound.halfThickness;
    // One cell of the part: q its four corners (the last two the same for a triangle).
    const auto addCell = [&](const std::array<PlanePoint, 4>& q, const std::vector<RulePoint>& rule)
    {
        for (const RulePoint& g : rule)
            for (const RulePoint& h : rule)
            {
                const std::array<double, 4> n{(1.0 - g.at) * (1.0 - h.at) / 4.0, (1.0 + g.at) * (1.0 - h.at) / 4.0,
                                              (1.0 + g.at) * (1.0 + h.at) / 4.0, (1.0 - g.at) * (1.0 + h.at) / 4.0};
                PlanePoint target;
                for (std::size_t k = 0; k < 4; ++k)
                    target = {target.x + n[k] * q[k].x, target.y + n[k] * q[k].y};
                const PlanePoint alongG{((1.0 - h.at) * (q[1].x - q[0].x) + (1.0 + h.at) * (q[2].x - q[3].x)) / 4.0,
                                        ((1.0 - h.at) * (q[1].y - q[0].y) + (1.0 + h.at) * (q[2].y - q[3].y)) / 4.0};
                const PlanePoint alongH{((1.0 - g.at) * (q[3].x - q[0].x) + (1.0 + g.at) * (q[2].x - q[1].x)) / 4.0,
                                        ((1.0 - g.at) * (q[3].y - q[0].y) + (1.0 + g.at) * (q[2].y - q[1].y)) / 4.0};
                const double area = cross(alongG, alongH) * g.weight * h.weight;
                if (!(area > 0.0))
                    continue;
                const std::optional<FaceCoordinates> onFirst = coordinatesOver(first, *plane, target);
                if (!onFirst)
                    continue;
                const base::Vec3 x = first.pointAt(*onFirst);
                const std::optional<FaceCoordinates> onSecond = second.footOf(x);
                if (!onSecond)
                    continue;
                const base::Vec3 firstNormal = first.normalAt(*onFirst);
                const base::Vec3 normal = second.normalAt(*onSecond);
                const double slope = std::fabs(base::dot(firstNormal, plane->normal));
                if (!areFacing(firstNormal, normal) || !(slope > 0.0))
                    continue;
                const double apart =
                    base::norm(middleSurfaceAt(secondFound, *onSecond) - middleSurfaceAt(firstFound, *onFirst));
                if (apart - thicknessFound > tolerances.position)
                    continue;
                const base::Vec3 a = middleSurfaceAt(first, *onFirst);
                const base::Vec3 b = middleSurfaceAt(second, *onSecond);
                GlueLayerPoint point;
                point.at = {*onFirst, *onSecond};
                // Between two shells, where their skins meet; on the face of a solid otherwise (a solid has no normal
                // fibre to carry its motion off its surface).
                point.position = !second.isShell     ? b
                                 : !first.isShell    ? a
                                 : (thickness > 0.0) ? a + (first.halfThickness / thickness) * (b - a)
                                                     : 0.5 * (a + b);
                point.normal = normal;
                point.weight = area / slope;
                points.push_back(point);
            }
    };
    if (part.size() == 4)
    {
        addCell({part[0], part[1], part[2], part[3]}, partRule(first, second, false));
        return;
    }
    for (std::size_t k = 1; k + 1 < part.size(); ++k)
        addCell({part[0], part[k], part[k + 1], part[k + 1]}, partRule(first, second, true));
}

bool edgeStandsOn(const GlueLayerFace& first, std::size_t edge, const GlueLayerFace& second,
                  const GlueLayerTolerances& tolerances)
{
    const std::optional<EdgeEnd> end = edgeEndOf(first, edge);
    if (!end)
        return false;
    const base::Vec3 middle = sectionPoint(first, edge, 0.5, 0.0);
    // the plane of the face near the edge: at the foot of the middle of the edge, or at its centre when that foot is
    // far away (the edge is longer than the face)
    const base::Vec3 normal = second.normalAt(second.centre());
    if (std::fabs(base::dot(end->outward, normal)) < FACING_COSINE ||
        std::fabs(base::dot(end->along, normal)) > FACING_COSINE)
        return false;
    // How far the middle surfaces are apart over the face: an edge that crosses the plane of the face somewhere is
    // near enough (its points are measured one by one).
    const base::Vec3 onSecond = middleSurfaceAt(second, second.centre());
    const double height = std::fabs(base::dot(middle - onSecond, normal));
    const double spread = 0.5 * end->length * std::fabs(base::dot(end->along, normal)) + second.radius();
    return height <= second.halfThickness + tolerances.position + spread;
}

void appendEdgePoints(const GlueLayerFace& first, std::size_t edge, const GlueLayerFace& second,
                      const GlueLayerTolerances& tolerances, bool leavesSharedEnds, std::vector<GlueLayerPoint>& points)
{
    const std::optional<Plane> plane = planeOf(second);
    const std::optional<EdgeEnd> end = edgeEndOf(first, edge);
    if (!plane || !end)
        return;
    const GlueLayerFace firstFound = first.asFound();
    const GlueLayerFace secondFound = second.asFound();
    // The coordinates on the second face of the foot of a point, brought back onto the face.
    const auto footOn = [&](const base::Vec3& x) -> std::optional<FaceCoordinates>
    {
        const std::optional<FaceCoordinates> foot = second.footOf(x);
        return foot ? std::optional(clampToFace(static_cast<std::size_t>(second.pointCount), *foot)) : std::nullopt;
    };
    // The sides of the second face, a free one moved outward by half the thickness of the first shell.
    const std::size_t corners = second.cornerCount();
    struct Side
    {
        PlanePoint inward; // unit
        double at = 0.0;   // the points p inside have inward·p ≥ at
    };
    std::vector<Side> sides;
    const PlanePoint middle = plane->of(second.middle());
    for (std::size_t k = 0; k < corners; ++k)
    {
        const PlanePoint a = plane->of(second.positions[k]);
        const PlanePoint chord = plane->of(second.positions[(k + 1) % corners]) - a;
        const double size = length(chord);
        if (!(size > 0.0))
            continue;
        Side side;
        side.inward = {-chord.y / size, chord.x / size};
        if (side.inward.x * (middle.x - a.x) + side.inward.y * (middle.y - a.y) < 0.0)
            side.inward = {-side.inward.x, -side.inward.y};
        side.at = side.inward.x * a.x + side.inward.y * a.y;
        if (second.isShell && second.isFreeEdge(k))
            side.at -= first.halfThickness + tolerances.inPlane;
        sides.push_back(side);
    }
    for (const RulePoint& depth : gaussRule(THICKNESS_POINTS))
    {
        const double z = depth.at * first.halfThickness;
        const PlanePoint start = plane->of(sectionPoint(first, edge, 0.0, z));
        const PlanePoint chord = plane->of(sectionPoint(first, edge, 1.0, z)) - start;
        double low = 0.0;
        double high = 1.0;
        for (const Side& side : sides)
        {
            const double value = side.inward.x * start.x + side.inward.y * start.y - side.at;
            const double slope = side.inward.x * chord.x + side.inward.y * chord.y;
            if (slope > 0.0)
                low = std::max(low, -value / slope);
            else if (slope < 0.0)
                high = std::min(high, -value / slope);
            else if (value < 0.0)
                high = -1.0;
        }
        if (!(high - low > SMALLEST_SIDE))
            continue;
        for (const RulePoint& g : lobattoRule())
        {
            const double u = low + 0.5 * (1.0 + g.at) * (high - low);
            GlueLayerPoint point;
            point.at[0] = first.onEdge(edge, u);
            point.position = sectionPoint(first, edge, u, z);
            const base::Vec3 found = sectionPoint(firstFound, edge, u, depth.at * firstFound.halfThickness);
            const std::optional<FaceCoordinates> foot = footOn(point.position);
            const std::optional<FaceCoordinates> footFound = footOn(found);
            if (!foot || !footFound)
                continue;
            point.at[1] = *foot;
            point.normal = second.normalAt(point.at[1]);
            const double height =
                std::fabs(base::dot(found - middleSurfaceAt(secondFound, *footFound), second.normalAt(*footFound)));
            if (height > secondFound.halfThickness + tolerances.position)
                continue;
            if (leavesSharedEnds && second.isShell)
            {
                const FaceCoordinates middleFoot = footOn(sectionPoint(firstFound, edge, u, 0.0)).value_or(*footFound);
                const std::optional<std::size_t> side = sideAt(second, middleFoot);
                if (side && second.isFreeEdge(*side) &&
                    std::fabs(
                        base::dot(base::normalized(second.positions[(*side + 1) % corners] - second.positions[*side]),
                                  end->along)) >= FACING_COSINE)
                    continue;
            }
            point.weight = 0.5 * g.weight * (high - low) * end->length * depth.weight * first.halfThickness;
            points.push_back(point);
        }
    }
}

void appendButtPoints(const GlueLayerFace& first, std::size_t edge, const GlueLayerFace& second, std::size_t secondEdge,
                      const GlueLayerTolerances& tolerances, std::vector<GlueLayerPoint>& points)
{
    const std::optional<EdgeEnd> end = edgeEndOf(first, edge);
    const std::optional<EdgeEnd> other = edgeEndOf(second, secondEdge);
    if (!end || !other || std::fabs(base::dot(end->normal, other->normal)) < FACING_COSINE ||
        std::fabs(base::dot(end->along, other->along)) < FACING_COSINE ||
        base::dot(end->outward, other->outward) > -FACING_COSINE)
        return;
    const GlueLayerFace firstFound = first.asFound();
    const GlueLayerFace secondFound = second.asFound();
    // The part of the first edge the second one faces.
    const auto fractionOf = [&](const base::Vec3& x) { return base::dot(x - end->start, end->along) / end->length; };
    const double a = fractionOf(other->start);
    const double b = fractionOf(other->start + other->length * other->along);
    const double low = std::max(0.0, std::min(a, b));
    const double high = std::min(1.0, std::max(a, b));
    if (!(high - low > SMALLEST_SIDE))
        return;
    for (const RulePoint& g : lobattoRule())
    {
        const double u = low + 0.5 * (1.0 + g.at) * (high - low);
        const double v = std::clamp(
            base::dot(first.pointAt(first.onEdge(edge, u)) - other->start, other->along) / other->length, 0.0, 1.0);
        const base::Vec3 gap = sectionPoint(secondFound, secondEdge, v, 0.0) - sectionPoint(firstFound, edge, u, 0.0);
        const double height = base::dot(gap, other->normal);
        // The two sections must overlap (their middles are less than half of the thicker one apart) and touch.
        if (std::fabs(height) > std::max(firstFound.halfThickness, secondFound.halfThickness) ||
            base::norm(gap - height * other->normal) > tolerances.position + tolerances.inPlane)
            continue;
        for (const RulePoint& depth : gaussRule(THICKNESS_POINTS))
        {
            GlueLayerPoint point;
            point.at = {first.onEdge(edge, u), second.onEdge(secondEdge, v)};
            point.position = sectionPoint(first, edge, u, depth.at * first.halfThickness);
            point.normal = other->normal;
            point.weight = 0.5 * g.weight * (high - low) * end->length * depth.weight * first.halfThickness;
            points.push_back(point);
        }
    }
}

} // namespace oos::input
