#include "oos/elements/mixedHybrid/geometry/SolidSkin.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>

namespace oos::elements::mixedHybrid
{

namespace
{

// The representative of the smooth part of face i, with path halving (R. E. Tarjan, J. van Leeuwen, Worst-case
// analysis of set union algorithms, J. ACM 31 (1984) 245-281).
std::size_t findPart(std::vector<std::size_t>& part, std::size_t i)
{
    while (part[i] != i)
    {
        part[i] = part[part[i]];
        i = part[i];
    }
    return i;
}

// The angle (radians) by which the normals of two faces may pass the fold angle and the edge still be smooth (the
// round-off of an angle computed from the coordinates, as for the shells).
constexpr double FOLD_ANGLE_ROUND_OFF = 1e-9;

ShellCorners cornersOf(const SkinFace& face)
{
    ShellCorners corners;
    corners.count = face.count;
    for (std::size_t k = 0; k < face.count; ++k)
        corners.grids[k] = face.grids[k];
    return corners;
}

// The state of the edge that two faces of the skin share: declared, else by the fold angle, else smooth.
EdgeReading readSkinEdge(std::span<const Vector3> grids, const SkinFace& first, const SkinFace& second,
                         const EdgeKey& edge, const SkinDeclarations& declarations)
{
    const ShellCorners a = cornersOf(first);
    const ShellCorners b = cornersOf(second);
    EdgeReading reading;
    reading.angle = std::fmax(cornerAngle(grids, a, b, edge.lower, edge.higher),
                              cornerAngle(grids, a, b, edge.higher, edge.lower));
    const bool isDeclaredSharp = declarations.sharpEdges.contains(edge);
    if (isDeclaredSharp || declarations.smoothEdges.contains(edge))
    {
        reading.state = isDeclaredSharp ? EdgeState::Sharp : EdgeState::Smooth;
        reading.origin = EdgeStateOrigin::Declared;
        return reading;
    }
    if (!declarations.foldAngle)
    {
        reading.origin = EdgeStateOrigin::Unmeasured;
        return reading;
    }
    const double limit = *declarations.foldAngle;
    const bool isSmooth = limit > 0.0 && reading.angle <= limit + FOLD_ANGLE_ROUND_OFF;
    reading.state = isSmooth ? EdgeState::Smooth : EdgeState::Sharp;
    reading.origin = EdgeStateOrigin::Angle;
    return reading;
}

// The declared lines of the model given to the smooth parts: `index` gives the grid of the skin mesh of each grid of
// the model in each part, `partEdges` the edges of each part (the part, then the grids of the model). A line goes to
// the parts that have its edge, with the continuations whose edge the part has too: two grids of a part that no edge
// of it joins (the diagonal of a face, the two ends of an edge inside the solids) are no mesh line of that part, and
// the reading, which walks along the lines edge by edge, would look for an edge that does not exist.
std::map<std::pair<std::size_t, std::size_t>, std::set<std::size_t>> linesOfParts(
    const SkinDeclarations& declarations, const std::map<std::pair<std::size_t, std::size_t>, std::size_t>& index,
    const std::set<std::pair<std::size_t, EdgeKey>>& partEdges)
{
    const auto isEdgeOfPart = [&](std::size_t a, std::size_t b, std::size_t part)
    { return partEdges.contains({part, EdgeKey::of(a, b)}); };
    std::map<std::size_t, std::vector<std::size_t>> partsOf;
    for (const auto& [gridAndPart, skinGrid] : index)
        partsOf[gridAndPart.first].push_back(gridAndPart.second);
    const auto skinGrid = [&](std::size_t grid, std::size_t part) -> std::optional<std::size_t>
    {
        const auto found = index.find({grid, part});
        return found == index.end() ? std::optional<std::size_t>{} : found->second;
    };
    std::map<std::pair<std::size_t, std::size_t>, std::set<std::size_t>> out;
    for (const auto& [edge, next] : declarations.declaredLines)
    {
        const auto parts = partsOf.find(edge.first);
        if (parts == partsOf.end())
            continue;
        for (const std::size_t part : parts->second)
        {
            const std::optional<std::size_t> to = skinGrid(edge.second, part);
            if (!to || !isEdgeOfPart(edge.first, edge.second, part))
                continue;
            std::set<std::size_t> mapped;
            for (const std::size_t c : next)
                if (const std::optional<std::size_t> g = skinGrid(c, part); g && isEdgeOfPart(edge.first, c, part))
                    mapped.insert(*g);
            if (next.empty() || !mapped.empty())
                out[{*skinGrid(edge.first, part), *to}] = std::move(mapped);
        }
    }
    return out;
}

// The normals of the faces of a flat part of the skin are within this angle (radians) of each other: coordinates
// written with seven significant digits turn a face by less.
constexpr double FLAT_PART_ANGLE = 1e-4;

// The unit normal of a face: the cross product of two sides of a triangle, of the diagonals of a quadrilateral.
Vector3 faceNormal(const MeshReadingInput& mesh, const ShellCorners& face)
{
    const Vector3& x0 = mesh.grids[face.grids[0]];
    const Vector3& x1 = mesh.grids[face.grids[1]];
    const Vector3& x2 = mesh.grids[face.grids[2]];
    if (face.count == 3)
        return unit3(cross3(sub3(x1, x0), sub3(x2, x0)));
    return unit3(cross3(sub3(x2, x0), sub3(mesh.grids[face.grids[3]], x1)));
}

// The folds of the skin carried across its flat parts. Where a fold of the skin meets the outline of a flat part (the
// edge between two facets of a faceted tube, at the end of the tube), the outline turns a corner; the mesh line that
// leaves this corner inside the part is the trace of the same fold in the solids, and the lines that cross it turn a
// corner too, as the outline does: each is ended there. Curved beside a straight outline, the lines of thin layers
// would cross it and fold the elements. On a flat part the surface is the same whatever its inner lines do; a curved
// part keeps its lines, which say its curvature. A line the model declares keeps its declaration.
// `parts` gives the part of each face.
void endLinesAtFolds(MeshReadingInput& mesh, const std::vector<std::size_t>& parts)
{
    std::map<std::size_t, Vector3> normals; // of the first face of each part
    std::set<std::size_t> curvedParts;
    std::map<EdgeKey, std::vector<std::size_t>> facesOfEdge;
    std::map<std::size_t, std::vector<std::size_t>> facesOfGrid;
    for (std::size_t i = 0; i < mesh.shells.size(); ++i)
    {
        const ShellCorners& face = mesh.shells[i];
        const Vector3 normal = faceNormal(mesh, face);
        const Vector3& first = normals.try_emplace(parts[i], normal).first->second;
        if (!(norm3(cross3(first, normal)) <= FLAT_PART_ANGLE && dot3(first, normal) > 0.0))
            curvedParts.insert(parts[i]);
        for (std::size_t k = 0; k < face.count; ++k)
        {
            facesOfEdge[EdgeKey::of(face.at(k), face.at(k + 1))].push_back(i);
            facesOfGrid[face.grids[k]].push_back(i);
        }
    }
    // the other ends of the edges at a grid, and whether its faces are all quadrilaterals
    const auto neighboursOf = [&](std::size_t grid)
    {
        std::set<std::size_t> out;
        for (const std::size_t i : facesOfGrid.at(grid))
        {
            const ShellCorners& face = mesh.shells[i];
            for (std::size_t k = 0; k < face.count; ++k)
            {
                if (face.at(k) == grid)
                    out.insert(face.at(k + 1));
                if (face.at(k + 1) == grid)
                    out.insert(face.at(k));
            }
        }
        return out;
    };
    const auto hasQuadrilateralsOnly = [&](std::size_t grid)
    {
        const std::vector<std::size_t>& around = facesOfGrid.at(grid);
        return std::all_of(around.begin(), around.end(), [&](std::size_t i) { return mesh.shells[i].count == 4; });
    };
    const auto isInside = [&](std::size_t a, std::size_t b) { return facesOfEdge.at(EdgeKey::of(a, b)).size() == 2; };
    const auto shareFace = [&](std::size_t grid, std::size_t a, std::size_t b)
    {
        const std::vector<std::size_t>& first = facesOfEdge.at(EdgeKey::of(grid, a));
        const std::vector<std::size_t>& second = facesOfEdge.at(EdgeKey::of(grid, b));
        return std::any_of(first.begin(), first.end(),
                           [&](std::size_t i) { return std::find(second.begin(), second.end(), i) != second.end(); });
    };
    for (const auto& [corner, around] : facesOfGrid)
    {
        if (mesh.throughGrids->contains(corner) || curvedParts.contains(parts[around.front()]) || around.size() != 2 ||
            !hasQuadrilateralsOnly(corner))
            continue;
        const std::set<std::size_t> ends = neighboursOf(corner);
        const auto inner =
            std::find_if(ends.begin(), ends.end(), [&](std::size_t grid) { return isInside(corner, grid); });
        if (inner == ends.end())
            continue;
        // along the line, across the grids of four quadrilaterals
        std::size_t previous = corner;
        std::size_t grid = *inner;
        for (std::size_t step = 0; step < mesh.grids.size(); ++step)
        {
            const std::set<std::size_t> sides = neighboursOf(grid);
            if (facesOfGrid.at(grid).size() != 4 || sides.size() != 4 || !hasQuadrilateralsOnly(grid) ||
                !std::all_of(sides.begin(), sides.end(), [&](std::size_t side) { return isInside(grid, side); }))
                break;
            std::size_t next = previous;
            for (const std::size_t side : sides)
                if (side != previous && !shareFace(grid, previous, side))
                    next = side;
            if (next == previous)
                break;
            for (const std::size_t side : sides)
                if (side != previous && side != next)
                    mesh.declaredLines.try_emplace({grid, side});
            previous = grid;
            grid = next;
        }
    }
}

// The sum of the readings of the conic of one edge of the skin.
struct ConicSum
{
    Vector3 bulge{};
    double weight = 0.0;
    std::size_t count = 0;
};

} // namespace

std::vector<SkinFace> skinFaces(std::span<const Vector3> grids, std::span<const SolidCell> solids)
{
    // the number of solids that have each face, by its sorted grids
    std::map<std::vector<std::size_t>, std::size_t> owners;
    const auto sortedGrids = [&](const SolidCell& solid, const std::vector<std::size_t>& face)
    {
        std::vector<std::size_t> key;
        for (const std::size_t k : face)
            key.push_back(solid.corners[k]);
        std::sort(key.begin(), key.end());
        return key;
    };
    for (const SolidCell& solid : solids)
        for (const std::vector<std::size_t>& face : solid.faces)
            ++owners[sortedGrids(solid, face)];
    std::vector<SkinFace> out;
    for (std::size_t is = 0; is < solids.size(); ++is)
    {
        const SolidCell& solid = solids[is];
        Vector3 sum{};
        for (const std::size_t g : solid.corners)
            sum = add3(sum, grids[g]);
        const Vector3 centre = scl3(sum, 1.0 / static_cast<double>(solid.corners.size()));
        for (std::size_t lf = 0; lf < solid.faces.size(); ++lf)
        {
            const std::vector<std::size_t>& face = solid.faces[lf];
            if (owners[sortedGrids(solid, face)] != 1)
                continue;
            SkinFace skin;
            skin.count = face.size();
            skin.solid = is;
            skin.localFace = lf;
            for (std::size_t k = 0; k < face.size(); ++k)
                skin.grids[k] = solid.corners[face[k]];
            const Vector3& x0 = grids[skin.grids[0]];
            const Vector3& x1 = grids[skin.grids[1]];
            const Vector3& x2 = grids[skin.grids[2]];
            // turned about the outward normal
            if (dot3(cross3(sub3(x1, x0), sub3(x2, x0)), sub3(x0, centre)) < 0.0)
                std::reverse(skin.grids.begin(), skin.grids.begin() + static_cast<std::ptrdiff_t>(skin.count));
            out.push_back(skin);
        }
    }
    return out;
}

SkinReading readSolidSkin(std::span<const Vector3> grids, std::span<const SkinFace> faces,
                          const std::set<EdgeKey>& sharpEdges)
{
    SkinDeclarations declarations;
    declarations.sharpEdges = sharpEdges;
    return readSolidSkin(grids, faces, declarations);
}

SkinReading readSolidSkin(std::span<const Vector3> grids, std::span<const SkinFace> faces,
                          const SkinDeclarations& declarations)
{
    SkinReading reading;
    if (faces.empty())
        return reading;
    // the smooth parts of the skin: faces joined across the edges that two of them share and that are not sharp
    std::map<EdgeKey, std::vector<std::size_t>> sides;
    for (std::size_t it = 0; it < faces.size(); ++it)
    {
        const SkinFace& f = faces[it];
        for (std::size_t k = 0; k < f.count; ++k)
            sides[EdgeKey::of(f.grids[k], f.grids[(k + 1) % f.count])].push_back(it);
    }
    std::vector<std::size_t> part(faces.size());
    std::iota(part.begin(), part.end(), std::size_t{0});
    // the number of edges at each grid that bound a smooth part (sharp, or on the boundary of the skin)
    std::map<std::size_t, std::size_t> sharpAt;
    for (const auto& [edge, list] : sides)
    {
        if (list.size() == 2)
            reading.states[edge] = readSkinEdge(grids, faces[list[0]], faces[list[1]], edge, declarations);
        if (list.size() == 2 && reading.states[edge].state == EdgeState::Smooth)
        {
            const std::size_t p = findPart(part, list[0]);
            const std::size_t q = findPart(part, list[1]);
            part[p] = q;
        }
        else
        {
            ++sharpAt[edge.lower];
            ++sharpAt[edge.higher];
        }
    }
    // the shell mesh of the skin: one grid per grid and part
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> index;
    for (std::size_t it = 0; it < faces.size(); ++it)
    {
        const std::size_t pt = findPart(part, it);
        ShellCorners shell;
        shell.count = faces[it].count;
        for (std::size_t k = 0; k < shell.count; ++k)
        {
            const std::size_t g = faces[it].grids[k];
            const auto [entry, added] = index.try_emplace({g, pt}, reading.modelGrid.size());
            if (added)
            {
                reading.mesh.grids.push_back(grids[g]);
                reading.modelGrid.push_back(g);
            }
            shell.grids[k] = entry->second;
        }
        reading.mesh.shells.push_back(shell);
    }
    std::set<std::size_t> through;
    for (std::size_t i = 0; i < reading.modelGrid.size(); ++i)
    {
        const auto found = sharpAt.find(reading.modelGrid[i]);
        if (found != sharpAt.end() && found->second == 2)
            through.insert(i);
    }
    reading.mesh.throughGrids = std::move(through);
    std::set<std::pair<std::size_t, EdgeKey>> partEdges;
    for (const auto& [edge, list] : sides)
        for (const std::size_t face : list)
            partEdges.emplace(findPart(part, face), edge);
    reading.mesh.declaredLines = linesOfParts(declarations, index, partEdges);
    std::vector<std::size_t> partOfFace;
    for (std::size_t it = 0; it < faces.size(); ++it)
        partOfFace.push_back(findPart(part, it));
    endLinesAtFolds(reading.mesh, partOfFace);
    reading.topology = Topology::fromMesh(reading.mesh);
    // the conic of each edge: the mean of its readings (two on a sharp edge)
    std::map<EdgeKey, ConicSum> sums;
    const Topology& topology = reading.topology;
    for (std::size_t idx = 0; idx < topology.edges.size(); ++idx)
    {
        const EdgeKey edge = topology.edges[idx];
        const EdgeKey key = EdgeKey::of(reading.modelGrid[edge.lower], reading.modelGrid[edge.higher]);
        const Vector3 chord = sub3(grids[key.higher], grids[key.lower]);
        const double w = std::isfinite(topology.weights[idx]) ? topology.weights[idx]
                                                              : controlPolygonWeight(chord, topology.bulges[idx]);
        ConicSum& sum = sums[key];
        sum.bulge = add3(sum.bulge, topology.bulges[idx]);
        sum.weight += w;
        ++sum.count;
    }
    for (const auto& [key, sum] : sums)
    {
        const double n = static_cast<double>(sum.count);
        reading.conics[key] = SkinConic{scl3(sum.bulge, 1.0 / n), sum.weight / n};
    }
    return reading;
}

Patch skinFacePatch(const SkinReading& reading, std::size_t face)
{
    const ShellCorners& shell = reading.mesh.shells[face];
    const Topology& topology = reading.topology;
    std::array<Vector3, 4> bulge{};
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::array<double, 4> weight{nan, nan, nan, nan};
    for (std::size_t k = 0; k < shell.count; ++k)
    {
        const std::size_t idx = topology.indexOf(shell.at(k), shell.at(k + 1));
        bulge[k] = topology.bulges[idx];
        weight[k] = topology.weights[idx];
    }
    const auto x = [&](std::size_t k) { return reading.mesh.grids[shell.grids[k]]; };
    if (shell.count == 3)
    {
        TrianglePatch patch = TrianglePatch::fromEdges({x(0), x(1), x(2)}, {bulge[0], bulge[1], bulge[2]},
                                                       {weight[0], weight[1], weight[2]});
        patch.fitInterior();
        return patch;
    }
    RationalPatch patch = RationalPatch::fromWeightedEdges({x(0), x(1), x(2), x(3)}, bulge, weight);
    patch.fitCentre();
    return patch;
}

} // namespace oos::elements::mixedHybrid
