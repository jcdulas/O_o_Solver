#include "oos/elements/mixedHybrid/model/ShellPart.hpp"

#include "oos/base/errors/InternalError.hpp"
#include "oos/base/threading/ParallelFor.hpp"
#include "oos/elements/mixedHybrid/geometry/ReferenceShapes.hpp"
#include "oos/elements/mixedHybrid/shell/ShellGeometry.hpp"
#include "oos/elements/mixedHybrid/shell/ShellPointLaw.hpp"
#include "oos/elements/mixedHybrid/shell/ShellQuadratureChoice.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <string_view>
#include <utility>

namespace oos::elements::mixedHybrid
{

namespace
{

// Two mid-side grids of one edge given by two shells are the same point when they are closer than this share of the
// chord of the edge.
constexpr double SAME_MIDSIDE_TOLERANCE = 1e-9;
// A declared normal is a unit vector to within this (the integrator scales those of the model).
constexpr double UNIT_NORMAL_TOLERANCE = 1e-9;
// How the refusal of an element for its section begins (elementRefusal); every other refusal of an element is one of
// its geometry.
constexpr std::string_view SINGULAR_SECTION = "singular section";

// The surface of an element as a function of its reference coordinates.
SurfaceAt surfaceOf(const Patch& patch)
{
    return [&patch](double xi, double eta) { return patch.evaluate(xi, eta); };
}

// The number of the functions of a basis whose place is the interior.
std::size_t interiorCount(const std::vector<FunctionKind>& kinds)
{
    return static_cast<std::size_t>(
        std::count_if(kinds.begin(), kinds.end(), [](const FunctionKind& kind) { return kind.isInterior(); }));
}

// The shells one task of the check builds: an element takes a fraction of a millisecond to a few milliseconds, far
// more than the hand-over of a task.
constexpr std::size_t CHECK_PIECE_SHELLS = 4;
// The shells or the edges one task prepares (their map, their unknowns, their rule): tens of microseconds each.
constexpr std::size_t PREPARED_PIECE = 16;

} // namespace

ShellPart::ShellPart(ShellPartInput input, base::ThreadPool* pool) : m_input(std::move(input))
{
    if (m_input.degree < 2)
    {
        addProblem(ShellPartProblem::Subject::Model, 0, "the shells need a displacement of degree 2 at least");
        return;
    }
    if (!checkInput() || !checkDegrees())
        return;
    // The reading of the mesh: the shells alone (the edges of the lines alone are the integrator's; they come after
    // those of the shells in the reference's topology and change nothing of these).
    // Differentiate the rational map in part coordinates to avoid cancellation far from the global origin.
    if (!m_input.shells.empty())
    {
        SpaceVector low = m_input.grids[m_input.shells.front().corners.at(0)].position;
        SpaceVector high = low;
        for (const auto& shell : m_input.shells)
            for (const auto grid : shell.corners.view())
                for (std::size_t c = 0; c < 3; ++c)
                {
                    low[c] = std::min(low[c], m_input.grids[grid].position[c]);
                    high[c] = std::max(high[c], m_input.grids[grid].position[c]);
                }
        // A coordinate already within one part width of zero is well scaled. Preserve its original bits.
        // Else shift to the centre. In either case local coordinates are bounded by 1.5 part widths.
        const auto extent = sub3(high, low);
        const double width = *std::max_element(extent.begin(), extent.end());
        for (std::size_t c = 0; c < 3; ++c)
        {
            const double centre = std::midpoint(low[c], high[c]);
            if (std::abs(centre) > width)
                m_mapOrigin[c] = centre;
        }
    }
    for (const ShellPartGrid& grid : m_input.grids)
        m_reading.grids.push_back(sub3(grid.position, m_mapOrigin));
    for (const ShellPartShell& shell : m_input.shells)
        m_reading.shells.push_back(shell.corners);
    m_reading.rawEdges = m_input.rawEdges;
    m_reading.rawElements = m_input.rawElements;
    m_reading.smoothSides = m_input.smoothSides;
    m_reading.sharpSides = m_input.sharpSides;
    m_reading.foldAngle = m_input.foldAngle;
    m_reading.declaredLines = m_input.declaredLines;
    m_reading.declaredNormals = m_input.declaredNormals;
    m_reading.heldTranslations = m_input.heldTranslations;
    m_topology = Topology::fromMesh(m_reading, pool);
    applyMidsideGrids();
    const std::vector<ElementSurface> surfaces = readSurfaces(pool);
    chooseDegrees(surfaces);
    describeShells();
    buildEntities();
    buildShells(surfaces, pool);
    // meshReading() and the geometry report expose the input coordinates.
    for (std::size_t i = 0; i < m_input.grids.size(); ++i)
        m_reading.grids[i] = m_input.grids[i].position;
    placeLines();
    m_usable = true;
    if (m_input.checkElements)
        checkElements(pool);
    if (pool != nullptr && pool->threadCount() > 1 && m_problems.empty())
        buildRigidFields(pool);
}

void ShellPart::addProblem(ShellPartProblem::Subject subject, std::size_t index, std::string message,
                           bool isGeometry)
{
    m_problems.push_back({subject, index, std::move(message), isGeometry});
}

std::string ShellPart::gridName(std::size_t grid) const
{
    return std::to_string(m_input.grids[grid].id);
}

bool ShellPart::checkInput()
{
    const std::size_t ng = m_input.grids.size();
    bool readable = true;
    for (std::size_t ie = 0; ie < m_input.shells.size(); ++ie)
    {
        const ShellPartShell& shell = m_input.shells[ie];
        const std::size_t nv = shell.corners.count;
        if (nv != 3 && nv != 4)
        {
            addProblem(ShellPartProblem::Subject::Shell, ie,
                       "expected 3 or 4 corner grids, found " + std::to_string(nv));
            readable = false;
            continue;
        }
        bool indices = true;
        for (std::size_t k = 0; k < nv; ++k)
            indices = indices && shell.corners.grids[k] < ng;
        for (std::size_t k = 0; k < nv; ++k)
            indices = indices && (shell.midside[k] < 0 || static_cast<std::size_t>(shell.midside[k]) < ng);
        if (!indices)
        {
            addProblem(ShellPartProblem::Subject::Shell, ie, "a grid of the element is not a grid of the shells");
            readable = false;
            continue;
        }
        // distinct corners that span a plane: the normal of the element, by the cross product of two sides of a
        // triangle or of the two diagonals of a quadrilateral, is defined
        bool distinct = true;
        for (std::size_t a = 0; a < nv; ++a)
            for (std::size_t b = a + 1; b < nv; ++b)
                distinct = distinct && shell.corners.grids[a] != shell.corners.grids[b] &&
                           norm3(sub3(m_input.grids[shell.corners.grids[a]].position,
                                      m_input.grids[shell.corners.grids[b]].position)) > 0.0;
        const auto x = [&](std::size_t k) { return m_input.grids[shell.corners.grids[k]].position; };
        const SpaceVector normal =
            nv == 3 ? cross3(sub3(x(1), x(0)), sub3(x(2), x(0))) : cross3(sub3(x(2), x(0)), sub3(x(3), x(1)));
        if (!distinct || !(norm3(normal) > 0.0))
        {
            addProblem(ShellPartProblem::Subject::Shell, ie,
                       "degenerate element: its corner grids are not distinct points of a surface");
            readable = false;
        }
    }
    // Coincident shells (the same corner grids: two properties laid over one surface) would put two shells on one side
    // of their edges, where the reading of the surface, the supports along the edges and the continuity of the shear
    // across them count one shell per side (spec section 4.1).
    std::map<std::vector<std::size_t>, std::size_t> firstWithCorners;
    for (std::size_t ie = 0; ie < m_input.shells.size(); ++ie)
    {
        const std::span<const std::size_t> corners = m_input.shells[ie].corners.view();
        std::vector<std::size_t> key(corners.begin(), corners.end());
        std::sort(key.begin(), key.end());
        const auto [first, inserted] = firstWithCorners.emplace(std::move(key), ie);
        if (!inserted)
            addProblem(ShellPartProblem::Subject::Shell, ie,
                       "expected shells on distinct corner grids, found the corner grids of element " +
                           std::to_string(m_input.shells[first->second].elementId) +
                           ": coincident shells are not supported; give one shell property with both parts (a "
                           "membrane and a bending material) instead of two shells");
    }
    for (const std::size_t ie : m_input.rawElements)
        if (ie >= m_input.shells.size())
        {
            addProblem(ShellPartProblem::Subject::Model, 0, "a raw element is not a shell");
            readable = false;
        }
    for (const EdgeKey& edge : m_input.rawEdges)
        if (edge.higher >= ng)
        {
            addProblem(ShellPartProblem::Subject::Model, 0, "a raw edge is not between grids of the shells");
            readable = false;
        }
    for (const auto* sides : {&m_input.smoothSides, &m_input.sharpSides})
        for (const auto& [edge, shells] : *sides)
        {
            bool isKnown = edge.higher < ng;
            for (const std::size_t shell : shells)
                isKnown = isKnown && (shell == MeshReadingInput::WHOLE_EDGE || shell < m_input.shells.size());
            if (!isKnown)
            {
                addProblem(ShellPartProblem::Subject::Model, 0,
                           "an edge declared smooth or sharp is not between grids of the shells, or names a side "
                           "that is not a shell");
                readable = false;
            }
        }
    for (const auto& [edge, next] : m_input.declaredLines)
    {
        bool isKnown = edge.first < ng && edge.second < ng;
        for (const std::size_t grid : next)
            isKnown = isKnown && grid < ng;
        if (!isKnown)
        {
            addProblem(ShellPartProblem::Subject::Model, 0, "a declared mesh line is not between grids of the shells");
            readable = false;
        }
    }
    for (const auto& [grid, normals] : m_input.declaredNormals)
    {
        bool isKnown = grid < ng;
        for (const DeclaredNormal& normal : normals)
        {
            const bool isShell = normal.shell == MeshReadingInput::WHOLE_GRID || normal.shell < m_input.shells.size();
            isKnown = isKnown && isShell && std::abs(norm3(normal.normal) - 1.0) < UNIT_NORMAL_TOLERANCE;
        }
        if (!isKnown)
        {
            addProblem(ShellPartProblem::Subject::Model, 0,
                       "a declared normal is not at a grid of the shells, names a side that is not a shell, or is not "
                       "a unit vector");
            readable = false;
        }
    }
    for (const auto& [grid, component] : m_input.heldTranslations)
        if (grid >= ng || component < 0 || component > 2)
        {
            addProblem(ShellPartProblem::Subject::Model, 0, "a held translation is not one of a grid of the shells");
            readable = false;
        }
    return readable;
}

bool ShellPart::checkDegrees()
{
    if (m_input.shellDegrees.empty())
        return true;
    bool valid = m_input.shellDegrees.size() == m_input.shells.size();
    for (const std::size_t degree : m_input.shellDegrees)
        valid = valid && degree >= 2 && degree <= m_input.degree;
    if (!valid)
        addProblem(ShellPartProblem::Subject::Model, 0,
                   "expected one degree per shell from 2 to " + std::to_string(m_input.degree) +
                       " (the degree of the shells), found " + std::to_string(m_input.shellDegrees.size()) +
                       " degrees for " + std::to_string(m_input.shells.size()) + " shells, or one out of that range");
    return valid;
}

void ShellPart::applyMidsideGrids()
{
    std::vector<bool> fixed(m_topology.edges.size(), false);
    for (std::size_t ie = 0; ie < m_input.shells.size(); ++ie)
    {
        const ShellPartShell& shell = m_input.shells[ie];
        for (std::size_t k = 0; k < shell.corners.count; ++k)
        {
            if (shell.midside[k] < 0)
                continue;
            const std::size_t a = shell.corners.at(k);
            const std::size_t b = shell.corners.at(k + 1);
            const std::size_t e = m_topology.indexOf(a, b);
            const SpaceVector& xa = m_reading.grids[a];
            const SpaceVector& xb = m_reading.grids[b];
            const SpaceVector& xm = m_reading.grids[static_cast<std::size_t>(shell.midside[k])];
            // the parabola through X_a, X_m, X_b: the conic of weight 1 whose control point is 2 X_m − (X_a + X_b)/2,
            // whose bulge (half the offset of the control point from the middle of the chord) is X_m − (X_a + X_b)/2
            const SpaceVector bulge = sub3(xm, scl3(add3(xa, xb), 0.5));
            if (!fixed[e])
            {
                m_topology.bulges[e] = bulge;
                m_topology.weights[e] = 1.0;
                fixed[e] = true;
            }
            else if (norm3(sub3(bulge, m_topology.bulges[e])) > SAME_MIDSIDE_TOLERANCE * norm3(sub3(xb, xa)))
            {
                addProblem(ShellPartProblem::Subject::Shell, ie,
                           "its mid-side grid of the edge between grids " + gridName(a) + " and " + gridName(b) +
                               " is not the one an earlier element gives that edge (the earlier one is kept)");
            }
        }
    }
}

const ShellReferenceElement& ShellPart::referenceElement(const ShellElementData& element) const
{
    const std::size_t points =
        element.pointsPerDirection > 0 ? element.pointsPerDirection : largestPoints(element.degree);
    return shellReferenceElement(element.cornerCount, element.degree, points, element.edgeDegrees);
}

void ShellPart::chooseRules(base::ThreadPool* pool)
{
    m_ownPoints.resize(m_shells.size());
    const auto chooseRule = [&](std::size_t ie)
    {
        const std::size_t largest = largestPoints(m_shells[ie].degree);
        m_ownPoints[ie] = largest;
        if (!(m_input.quadratureTolerance > 0.0))
            return;
        const ShellRuleChoice choice{std::min(m_input.minimumPointsPerDirection, largest), largest,
                                     m_input.quadratureTolerance};
        m_ownPoints[ie] = chooseShellPoints(m_shells[ie].cornerCount, m_shells[ie].degree, m_shells[ie].definition(),
                                            choice, m_shells[ie].edgeDegrees);
    };
    base::parallelFor(pool, m_shells.size(), PREPARED_PIECE,
                      [&](std::size_t first, std::size_t last)
                      {
                          for (std::size_t ie = first; ie < last; ++ie)
                              chooseRule(ie);
                      });
}

const InteriorProjection& ShellPart::projectionOf(const ShellElementData& element) const
{
    // the reference element of the largest rule of the element, whatever the rule of its tables
    const ShellReferenceElement& re = shellReferenceElement(
        element.cornerCount, element.degree, largestPoints(element.degree), element.edgeDegrees);
    const auto found = m_projections.find(&re);
    if (found == m_projections.end())
        throw base::InternalError("shell part: no interior projection for this reference element");
    return found->second;
}

std::size_t ShellPart::localEdgeOf(std::size_t shell, std::size_t edge) const
{
    const ShellCorners& corners = m_input.shells[shell].corners;
    for (std::size_t k = 0; k < corners.count; ++k)
        if (EdgeKey::of(corners.at(k), corners.at(k + 1)) == m_topology.edges[edge])
            return k;
    throw base::InternalError("shell part: the element does not have the edge");
}

std::vector<ElementSurface> ShellPart::readSurfaces(base::ThreadPool* pool) const
{
    // each surface from the mesh and its topology alone: the threads change nothing of them
    std::vector<ElementSurface> surfaces(m_input.shells.size());
    base::parallelFor(pool, surfaces.size(), PREPARED_PIECE,
                      [&](std::size_t begin, std::size_t end)
                      {
                          for (std::size_t ie = begin; ie < end; ++ie)
                              surfaces[ie] = elementSurface(m_reading, m_topology, ie);
                      });
    return surfaces;
}

void ShellPart::chooseDegrees(std::span<const ElementSurface> surfaces)
{
    const std::size_t ne = m_input.shells.size();
    m_degrees.assign(ne, m_input.degree);
    if (!m_input.shellDegrees.empty())
        m_degrees = m_input.shellDegrees;
    else if (m_input.degreeChoice)
    {
        for (std::size_t ie = 0; ie < ne; ++ie)
        {
            const ShellPartShell& shell = m_input.shells[ie];
            const std::size_t nv = shell.corners.count;
            const ShellShapeDeparture departure = shellShapeDeparture(nv, surfaceOf(surfaces[ie].patch));
            double thickness = shell.section.referenceThickness;
            if (shell.gridThicknesses)
                thickness = *std::min_element(shell.gridThicknesses->begin(), shell.gridThicknesses->begin() + nv);
            bool onBoundary = false;
            bool onLayerSide = false;
            for (std::size_t k = 0; k < nv; ++k)
            {
                const std::size_t a = shell.corners.at(k);
                const std::size_t b = shell.corners.at((k + 1) % nv);
                if (!m_topology.isExternal(m_topology.indexOf(a, b)))
                    continue;
                onBoundary = true;
                // a side of the outline one of whose grids holds no rotation, on a shell with transverse shear
                const bool holdsRotation =
                    m_input.gridsWithHeldRotation.contains(a) && m_input.gridsWithHeldRotation.contains(b);
                onLayerSide |= !shell.kirchhoff && !holdsRotation;
            }
            // a cell about as small as the layer resolves it by itself
            const double layerSize = nv == 3 ? m_input.degreeChoice->layerTriangleSize
                                             : m_input.degreeChoice->layerQuadrilateralSize;
            onLayerSide = onLayerSide && departure.size > layerSize * thickness;
            const std::size_t degree =
                chooseShellDegree(departure, thickness, *m_input.degreeChoice, onBoundary, onLayerSide);
            m_degrees[ie] = std::min(degree, m_input.degree);
        }
    }
    for (std::size_t e = 0; e < m_topology.edges.size(); ++e)
        if (m_input.fullDegreeEdges.contains(m_topology.edges[e]))
            for (const std::size_t ie : m_topology.edgeElements[e])
                m_degrees[ie] = m_input.degree;
}

void ShellPart::describeShells()
{
    const std::size_t ne = m_input.shells.size();
    // the degree of each edge: the lowest degree of its shells
    m_edgeDegrees.assign(m_topology.edges.size(), m_input.degree);
    for (std::size_t e = 0; e < m_topology.edges.size(); ++e)
        for (const std::size_t ie : m_topology.edgeElements[e])
            m_edgeDegrees[e] = std::min(m_edgeDegrees[e], m_degrees[ie]);
    m_shells.resize(ne);
    m_shellsAtGrid.assign(m_input.grids.size(), {});
    for (std::size_t ie = 0; ie < ne; ++ie)
    {
        const ShellPartShell& shell = m_input.shells[ie];
        const std::size_t nv = shell.corners.count;
        ShellElementData& el = m_shells[ie];
        el.cornerCount = nv;
        el.degree = m_degrees[ie];
        el.nodes.assign(shell.corners.grids.begin(), shell.corners.grids.begin() + static_cast<std::ptrdiff_t>(nv));
        for (std::size_t corner = 0; corner < nv; ++corner)
            m_shellsAtGrid[el.nodes[corner]].emplace_back(ie, corner);
        for (std::size_t kk = 0; kk < nv; ++kk)
        {
            el.edges.push_back(m_topology.indexOf(el.nodes[kk], el.nodes[(kk + 1) % nv]));
            el.edgeSigns.push_back(el.nodes[kk] < el.nodes[(kk + 1) % nv] ? 1.0 : -1.0);
            el.edgeDegrees.push_back(m_edgeDegrees[el.edges[kk]]);
        }
        const ShellReferenceElement& re = referenceElement(el);
        if (!m_projections.contains(&re))
            m_projections.emplace(&re, InteriorProjection::build(re));
    }
}

void ShellPart::buildShells(std::span<const ElementSurface> surfaces, base::ThreadPool* pool)
{
    const std::size_t ne = m_input.shells.size();
    const std::size_t nedge = m_topology.edges.size();
    // the first unknown of an edge and of the interior of a shell (buildEntities)
    const auto edgeBase = [&](std::size_t e) { return m_entities[edgeEntity(e)].firstUnknown; };
    const auto elementBase = [&](std::size_t ie) { return m_entities[interiorEntity(ie)].firstUnknown; };

    // ---- geometry: the weights of the surfaces, the edge moments of the shared curves (from the first shell of each
    // edge)
    std::vector<Polynomial2> weights;
    weights.reserve(ne);
    for (std::size_t ie = 0; ie < ne; ++ie)
        weights.push_back(weightPolynomial(surfaces[ie].patch));
    // PERFORMANCE: the edges, then the shells, are prepared on the pool: each writes its own entry from the surfaces
    // read, so that the order plays no part. With the choice of the rules below they took a third of the set-up of
    // a model once its elements were built on the pool (checkElements).
    std::vector<std::vector<SpaceVector>> edgeGeometry(nedge);
    const auto readEdge = [&](std::size_t e)
    {
        const std::size_t ie = m_topology.edgeElements[e].front();
        const ShellCorners& corners = m_input.shells[ie].corners;
        const std::size_t kk = localEdgeOf(ie, e);
        const bool forward = corners.at(kk) < corners.at(kk + 1);
        edgeGeometry[e] =
            edgeMapMoments(corners.count, m_edgeDegrees[e], kk, forward, surfaceOf(surfaces[ie].patch), weights[ie]);
    };
    base::parallelFor(pool, nedge, PREPARED_PIECE,
                      [&](std::size_t first, std::size_t last)
                      {
                          for (std::size_t e = first; e < last; ++e)
                              readEdge(e);
                      });

    // ---- the shells
    const auto prepareShell = [&](std::size_t ie)
    {
        const ShellPartShell& shell = m_input.shells[ie];
        const std::size_t nv = shell.corners.count;
        ShellElementData& el = m_shells[ie];
        const ShellReferenceElement& re = referenceElement(el);
        // the isoparametric map: the corners, the edge moments of the shared curves, the projection of the interior
        std::vector<SpaceVector> corners;
        std::vector<std::vector<SpaceVector>> canonicalMoments;
        for (std::size_t kk = 0; kk < nv; ++kk)
        {
            corners.push_back(m_reading.grids[el.nodes[kk]]);
            canonicalMoments.push_back(edgeGeometry[el.edges[kk]]);
        }
        el.mapOrigin = m_mapOrigin;
        el.weight = weights[ie];
        el.mapCoefficients = mapCoefficients(re, projectionOf(el), corners, canonicalMoments, el.edgeSigns,
                                             surfaceOf(surfaces[ie].patch), weights[ie]);
        // the section: the material direction given, or the angle θ from the side G1-G2 about the element normal
        const ElementSurface& surface = surfaces[ie];
        SpaceVector direction{};
        if (shell.materialDirection)
        {
            direction = *shell.materialDirection;
        }
        else
        {
            const SpaceVector zAxis = cross3(surface.axes[0], surface.axes[1]);
            const SpaceVector across = cross3(zAxis, surface.side);
            direction = add3(scl3(surface.side, std::cos(shell.theta)), scl3(across, std::sin(shell.theta)));
        }
        const double referenceThickness = shell.section.referenceThickness;
        const std::array<double, 4> gridThicknesses = shell.gridThicknesses.value_or(
            std::array<double, 4>{referenceThickness, referenceThickness, referenceThickness, referenceThickness});
        el.section = ShellSection(shell.section, cornerThicknesses(nv, gridThicknesses), direction);
        el.offset = shell.offset.value_or(shell.section.offset);
        el.axes = {surface.axes[0], surface.axes[1]};
        el.kirchhoff = shell.kirchhoff;
        el.mapReferenceConstants = m_input.mapReferenceConstants;

        // ---- the part unknowns of the local unknowns, and their signs (local = sign × part)
        const std::size_t nx = shellUnknownCount(re);
        el.dofs.assign(nx, 0);
        el.signs.assign(nx, 1.0);
        std::size_t m = 0;
        for (std::size_t i = 0; i < re.h1Count; ++i)
        {
            const FunctionKind& kind = re.h1Kinds[i];
            for (std::size_t c = 0; c < 3; ++c)
            {
                const std::size_t li = 3 * i + c;
                if (kind.place == FunctionKind::Place::Vertex)
                {
                    el.dofs[li] = 6 * el.nodes[kind.entity] + c;
                }
                else if (kind.place == FunctionKind::Place::Edge)
                {
                    el.dofs[li] = edgeBase(el.edges[kind.entity]) + 3 * kind.moment + c;
                    // the moment of odd degree changes sign with the direction of the edge
                    if (el.edgeSigns[kind.entity] < 0.0 && kind.moment % 2 == 1)
                        el.signs[li] = -1.0;
                }
                else
                {
                    el.dofs[li] = elementBase(ie) + 3 * m + c;
                }
            }
            if (kind.isInterior())
                ++m;
        }
        const std::size_t n1i = m;
        std::size_t mc = 0;
        for (std::size_t i = 0; i < re.hcurlCount; ++i)
        {
            const FunctionKind& kind = re.hcurlKinds[i];
            const std::size_t li = 3 * re.h1Count + i;
            if (kind.place == FunctionKind::Place::Edge)
            {
                const std::size_t e = el.edges[kind.entity];
                el.dofs[li] = edgeBase(e) + edgeShearDof(e, kind.moment);
                // γ_T · t_T + γ_R · t_R = 0 (document 34 of the reference, 2.4): +1 for the first shell of the edge,
                // −1 for the others, times the change of sign of the odd moments with the direction of the edge
                const double joint = m_topology.edgeElements[e].front() == ie ? 1.0 : -1.0;
                const double reversed = el.edgeSigns[kind.entity] < 0.0 && kind.moment % 2 == 1 ? -1.0 : 1.0;
                el.signs[li] = joint * reversed;
            }
            else
            {
                el.dofs[li] = elementBase(ie) + 3 * n1i + mc;
                ++mc;
            }
        }
        for (std::size_t kk = 0; kk < nv; ++kk)
            for (std::size_t l = 0; l < re.rotationCount(kk); ++l)
                el.dofs[shellRotationUnknown(re, kk, l)] = edgeBase(el.edges[kk]) + edgeRotationDof(el.edges[kk], l);
    };
    base::parallelFor(pool, ne, PREPARED_PIECE,
                      [&](std::size_t first, std::size_t last)
                      {
                          for (std::size_t ie = first; ie < last; ++ie)
                              prepareShell(ie);
                      });
    placeEntities(surfaces);
    chooseRules(pool);
}

// The numbering: six per grid, then per edge the moments of the displacement trace (3 (k − 1), k the degree of the
// edge), the shear along the edge (k) and the rotation about it (k), then per shell its interior unknowns (displacement
// and shear).
void ShellPart::buildEntities()
{
    std::size_t next = 6 * m_input.grids.size();
    for (std::size_t e = 0; e < m_topology.edges.size(); ++e)
    {
        ShellPartEntity entity;
        entity.kind = ShellPartEntity::Kind::Edge;
        entity.grids = {m_topology.edges[e].lower, m_topology.edges[e].higher};
        entity.edge = e;
        entity.shell = m_topology.edgeElements[e].front();
        entity.dofCount = edgeDofCount(e);
        entity.firstUnknown = next;
        next += entity.dofCount;
        m_entities.push_back(entity);
    }
    for (std::size_t ie = 0; ie < m_shells.size(); ++ie)
    {
        const ShellReferenceElement& re = referenceElement(m_shells[ie]);
        ShellPartEntity entity;
        entity.kind = ShellPartEntity::Kind::Interior;
        entity.shell = ie;
        entity.dofCount = 3 * interiorCount(re.h1Kinds) + interiorCount(re.hcurlKinds);
        entity.firstUnknown = next;
        next += entity.dofCount;
        m_entities.push_back(entity);
    }
    m_unknownCount = next;
}

void ShellPart::placeEntities(std::span<const ElementSurface> surfaces)
{
    for (std::size_t e = 0; e < m_topology.edges.size(); ++e)
    {
        const std::size_t ie = m_topology.edgeElements[e].front();
        const std::size_t kk = localEdgeOf(ie, e);
        const ReferencePoint middle = referenceEdgePointAndDirection(m_input.shells[ie].corners.count, kk, 0.5).first;
        m_entities[edgeEntity(e)].position = add3(m_mapOrigin, surfaces[ie].patch.evaluate(middle[0], middle[1]));
    }
    for (std::size_t ie = 0; ie < m_input.shells.size(); ++ie)
    {
        const ReferencePoint centre = referenceCentre(m_input.shells[ie].corners.count);
        m_entities[interiorEntity(ie)].position = add3(m_mapOrigin, surfaces[ie].patch.evaluate(centre[0], centre[1]));
    }
}

void ShellPart::checkElements(base::ThreadPool* pool)
{
    // PERFORMANCE: the shells are built on the pool. The check builds every element the part has room to keep, and
    // was most of a static run: on the roof of Scordelis and Lo in 512 triangles of degree 4 the model was set up in
    // 0.44 s of a run of 0.56 s on twelve threads that the assembly and the factorisation alone used. An element is
    // built from the part alone (elementRefusal is const and the kept elements are behind a lock), so that the
    // order of the builds plays no part in the matrices; the refusals are listed in the order of the shells.
    std::vector<std::optional<std::string>> refusals(m_input.shells.size());
    base::parallelFor(pool, refusals.size(), CHECK_PIECE_SHELLS,
                      [&](std::size_t first, std::size_t last)
                      {
                          for (std::size_t ie = first; ie < last; ++ie)
                              refusals[ie] = elementRefusal(ie);
                      });
    for (std::size_t ie = 0; ie < refusals.size(); ++ie)
        if (std::optional<std::string>& refusal = refusals[ie])
        {
            // every refusal of an element but that of its section is one of its geometry
            const bool isGeometry = !refusal->starts_with(SINGULAR_SECTION);
            addProblem(ShellPartProblem::Subject::Shell, ie, std::move(*refusal), isGeometry);
        }
    for (std::size_t il = 0; il < m_input.lines.size(); ++il)
    {
        if (!m_lineEdges[il])
            continue;
        std::variant<LineData, std::string> data = lineData(il);
        if (const std::string* message = std::get_if<std::string>(&data))
            addProblem(ShellPartProblem::Subject::Line, il, *message);
    }
}

ShellElementData ShellPart::withTables(ShellElementData data, std::size_t points) const
{
    data.pointsPerDirection = points;
    ElementJets jets = elementJets(referenceElement(data), data.weight);
    data.volumeJets = std::move(jets.volume);
    data.edgeJets = std::move(jets.edge);
    data.edgeWeights = std::move(jets.edgeWeight);
    return data;
}

ShellElementData ShellPart::element(std::size_t shell) const
{
    return withTables(m_shells[shell], largestPoints(m_shells[shell].degree));
}

ShellElementData ShellPart::elementOnEdges(std::size_t shell) const
{
    ShellElementData data = m_shells[shell];
    data.pointsPerDirection = largestPoints(data.degree);
    ElementJets jets = edgeJets(referenceElement(data), data.weight);
    data.edgeJets = std::move(jets.edge);
    data.edgeWeights = std::move(jets.edgeWeight);
    return data;
}

std::variant<ShellElementData, std::string> ShellPart::build(std::size_t shell, bool withMatrices,
                                                             const ShellMatrixRequest& request) const
{
    const ShellPartShell& input = m_input.shells[shell];
    const std::size_t nv = input.corners.count;
    // a singular section: no stiffness in the part it gives (the bending, or the membrane of a membrane-only one), or a
    // thickness that is not positive at a corner
    if (input.section.parts == SectionParts::MembraneOnly)
    {
        if (!inverse33(input.section.a))
            return std::string(SINGULAR_SECTION) + ": its membrane matrix A is singular";
    }
    else if (!inverse33(input.section.d))
    {
        return std::string(SINGULAR_SECTION) + ": it has no bending stiffness (its matrix D is singular)";
    }
    const std::array<double, 4>& thickness = m_shells[shell].section.thickness();
    const std::array<std::size_t, 4> cornerSlot =
        nv == 3 ? std::array<std::size_t, 4>{0, 1, 3, 3} : std::array<std::size_t, 4>{0, 1, 2, 3};
    for (std::size_t k = 0; k < nv; ++k)
        if (!(thickness[cornerSlot[k]] > 0.0))
            return std::string(SINGULAR_SECTION) + ": its thickness at a corner is not positive";
    // the tables and the matrices of the element on its own rule
    ShellElementData data = withTables(m_shells[shell], m_ownPoints[shell]);
    const ShellReferenceElement& re = referenceElement(data);
    const ShellElementDefinition def = data.definition();
    // an element that turns too much: the frame of its constant states is carried from the normal of its corners by
    // the minimal rotation, which needs the normal to stay within 90° of it
    const SpaceVector zAxis = unit3(cross3(data.axes[0], data.axes[1]));
    std::vector<double> jacobians(re.points.size());
    for (std::size_t q = 0; q < re.points.size(); ++q)
    {
        const PointGeometry g = volumeGeometry(def, re.h1Count, q);
        if (!(dot3(zAxis, g.nu) > 0.0))
            return std::string(
                "the element turns too much: its normal turns by 90 degrees or more from the normal "
                "of its corners");
        jacobians[q] = g.j;
    }
    if (!withMatrices)
    {
        // The refusal of buildShellElement that reads the geometry alone, for the check without the matrices.
        const double largest = *std::max_element(jacobians.begin(), jacobians.end());
        for (const double j : jacobians)
            if (!(j > SHELL_JACOBIAN_RATIO * largest))
                return "degenerate element: " + std::string(SHELL_MAP_NOT_INVERTIBLE);
        return data;
    }
    std::variant<ShellElementMatrices, std::string> matrices = buildShellElement(re, def, request);
    if (const std::string* message = std::get_if<std::string>(&matrices))
        return "degenerate element: " + *message;
    data.matrices = std::get<ShellElementMatrices>(std::move(matrices));
    return data;
}

// About what a shell of degree 4 with its matrices takes in the part (elementRefusal: whether one more fits).
constexpr std::size_t KEPT_ELEMENT_BYTES = std::size_t{1} << 19;

namespace
{

std::size_t bytesOf(const Matrix& m)
{
    return m.rows() * m.columns() * sizeof(double);
}

// The bytes of the matrices of an element (the rest of an element the part keeps is small).
std::size_t bytesOf(const ShellElementMatrices& matrices)
{
    return bytesOf(matrices.stiffness) + bytesOf(matrices.pairing) + bytesOf(matrices.complianceInverse) +
           bytesOf(matrices.reggeInterpolation) + bytesOf(matrices.reggeFunctionalInverse) +
           bytesOf(matrices.remainderPairing) + (matrices.mass ? bytesOf(*matrices.mass) : 0);
}

// Whether the matrices hold what `request` asks.
bool holds(const ShellElementMatrices& matrices, const ShellMatrixRequest& request)
{
    return (!request.stiffness || !matrices.stiffness.empty()) && (!request.mass || matrices.mass.has_value());
}

} // namespace

std::variant<ShellElementData, std::string> ShellPart::elementWithMatrices(std::size_t shell) const
{
    return elementWithMatrices(shell, true);
}

std::variant<ShellElementData, std::string> ShellPart::elementWithMatrices(std::size_t shell, bool withMass) const
{
    return elementWithMatrices(shell, ShellMatrixRequest{true, withMass});
}

std::variant<ShellElementData, std::string> ShellPart::elementWithMatrices(std::size_t shell,
                                                                           const ShellMatrixRequest& request) const
{
    const ShellMatrixRequest asked{request.stiffness, request.mass && m_input.withMass};
    const std::shared_ptr<const ShellElementData> held = keptElement(shell);
    if (held && holds(held->matrices, asked))
        return withTables(*held, m_ownPoints[shell]);
    const bool isMassAlone = asked.mass && !asked.stiffness;
    if (isMassAlone && !held)
    {
        // PERFORMANCE: the mass reads the map and the section of the element, none of its other matrices: an element
        // the part does not keep is not built whole for it (its stiffness and the operators of its recovery took
        // twice the time of its mass; every element beyond the cache of a large model went through it). It is not
        // kept: it has none of the operators a kept element is read for.
        ShellElementData element = m_shells[shell];
        element.pointsPerDirection = m_ownPoints[shell];
        return withMassAdded(element, shell);
    }
    // PERFORMANCE: the mass of an element the part keeps is built alone. An eigenvalue analysis asks the stiffness of
    // every element, then the mass: building the element again for it formed its recovery operators a second time.
    // Measured on the eigenvalue analysis of 1 024 quadrilaterals: the masses from 3.4 s to 1.5 s.
    std::variant<ShellElementData, std::string> built =
        isMassAlone ? std::variant<ShellElementData, std::string>(withMassAdded(*held, shell))
                    : build(shell, true, asked);
    const ShellElementData* data = std::get_if<ShellElementData>(&built);
    const std::size_t wholeBudget = m_input.matrixCacheBytes;
    const std::size_t budget = std::max(wholeBudget, m_input.recoveryCacheBytes);
    if (data == nullptr || budget == 0)
        return built;
    // What the part keeps of it: the element without the tables of its points, which take as much as its matrices,
    // on its own rule (referenceElement(element) is then the reference element its matrices were built on).
    ShellElementData element = m_shells[shell];
    element.pointsPerDirection = m_ownPoints[shell];
    element.matrices = data->matrices;
    const std::lock_guard<std::mutex> lock(m_cache->mutex);
    if (m_cache->elements.size() < m_shells.size())
    {
        m_cache->elements.resize(m_shells.size());
        m_cache->entryBytes.resize(m_shells.size(), 0);
    }
    std::shared_ptr<const ShellElementData>& kept = m_cache->elements[shell];
    // Another thread kept it meanwhile with what was asked.
    if (kept && holds(kept->matrices, asked))
        return built;
    // The stiffness or the mass of the element kept, when this build did not form them (the same matrices).
    if (kept && element.matrices.stiffness.empty())
        element.matrices.stiffness = kept->matrices.stiffness;
    if (kept && !element.matrices.mass)
        element.matrices.mass = kept->matrices.mass;
    const std::size_t others = m_cache->bytes - m_cache->entryBytes[shell];
    const std::size_t wholeBytes = bytesOf(element.matrices);
    if (others + wholeBytes <= wholeBudget)
    {
        // The element whole (one kept without its mass gives its place to the one with it).
        kept = std::make_shared<const ShellElementData>(std::move(element));
        m_cache->entryBytes[shell] = wholeBytes;
        m_cache->bytes = others + wholeBytes;
        return built;
    }
    if (kept)
        return built; // what is kept of it stays
    // No room for the whole element: the operators of the recovery alone, when the run expects to read them or this
    // build was asked by one of their readers (neither the stiffness nor the mass).
    const bool isAskedForRecovery = !asked.stiffness && !asked.mass;
    if (!isAskedForRecovery && !m_cache->isRecoveryExpected.load(std::memory_order_relaxed))
        return built;
    element.matrices.stiffness = Matrix();
    element.matrices.mass.reset();
    const std::size_t recoveryBytes = bytesOf(element.matrices);
    if (others + recoveryBytes <= budget)
    {
        kept = std::make_shared<const ShellElementData>(std::move(element));
        m_cache->entryBytes[shell] = recoveryBytes;
        m_cache->bytes = others + recoveryBytes;
    }
    return built;
}

void ShellPart::expectRecovery(bool isExpected) const noexcept
{
    m_cache->isRecoveryExpected.store(isExpected, std::memory_order_relaxed);
}

std::shared_ptr<const ShellElementData> ShellPart::keptElement(std::size_t shell) const
{
    const std::lock_guard<std::mutex> lock(m_cache->mutex);
    return shell < m_cache->elements.size() ? m_cache->elements[shell] : nullptr;
}

ShellElementData ShellPart::withMassAdded(const ShellElementData& kept, std::size_t shell) const
{
    ShellElementData data = withTables(kept, m_ownPoints[shell]);
    data.matrices.mass = buildShellMass(referenceElement(data), data.definition());
    return data;
}

std::optional<std::string> ShellPart::elementRefusal(std::size_t shell) const
{
    // An element the part has no room to keep is checked without its matrices, which take most of its build and
    // would be built again for the stiffness: its section and its geometry are checked here, and what only its
    // matrices show (a block that is not positive definite) is refused when they are built.
    bool isKept = false;
    bool hasRoom = false;
    {
        const std::lock_guard<std::mutex> lock(m_cache->mutex);
        isKept = shell < m_cache->elements.size() && m_cache->elements[shell] != nullptr;
        hasRoom = m_cache->bytes + KEPT_ELEMENT_BYTES <= m_input.matrixCacheBytes;
    }
    // A part that keeps no element (matrixCacheBytes 0: the checks of the kernels) builds every one.
    const bool withMatrices = m_input.matrixCacheBytes == 0 || isKept || hasRoom;
    std::variant<ShellElementData, std::string> built =
        withMatrices ? elementWithMatrices(shell, false) : build(shell, false, ShellMatrixRequest{});
    if (std::string* message = std::get_if<std::string>(&built))
        return std::move(*message);
    return std::nullopt;
}

bool ShellPart::carriesMoments(std::size_t shell) const
{
    return sectionCarriesMoments(m_input.shells[shell].section.parts, m_shells[shell].offset);
}

std::span<const std::size_t> ShellPart::localUnknowns(std::size_t shell) const
{
    return m_shells[shell].dofs;
}

std::span<const double> ShellPart::localSigns(std::size_t shell) const
{
    return m_shells[shell].signs;
}

std::vector<std::pair<std::size_t, std::size_t>> ShellPart::shellsAt(std::size_t grid) const
{
    // the index of describeShells; empty for a grid of no shell, and in a part that could not be read
    return grid < m_shellsAtGrid.size() ? m_shellsAtGrid[grid] : std::vector<std::pair<std::size_t, std::size_t>>{};
}

ShellPartUnknown ShellPart::describe(std::size_t unknown) const
{
    if (unknown < firstEntityUnknown())
        return {ShellPartUnknown::Kind::GridComponent, unknown / 6, unknown % 6};
    if (unknown >= m_unknownCount)
        throw base::InternalError("shell part: unknown out of range");
    // the last entity that starts at or before the unknown
    const auto after = std::upper_bound(m_entities.begin(), m_entities.end(), unknown,
                                        [](std::size_t u, const ShellPartEntity& e) { return u < e.firstUnknown; });
    const auto entity = static_cast<std::size_t>(after - m_entities.begin()) - 1;
    return {ShellPartUnknown::Kind::EntityDof, entity, unknown - m_entities[entity].firstUnknown};
}

std::vector<EdgeGeometry> ShellPart::geometryReport(base::ThreadPool* pool) const
{
    if (m_input.shells.empty())
        return {};
    // the points of the edge rule (the same on the triangle and on the quadrilateral)
    const std::vector<double>& tau = referenceElement(m_shells.front()).edgeParameters;
    // the isoparametric surface of the elements at the points of their edges, by the map at the point: the position
    // and the normal need the weight and the map of the element alone (elementAtPoints), and are those the tables of
    // the edge rule give at its points (the same polynomials at the same points)
    const EdgeSurfaceEvaluator point = [&](std::size_t shell, std::size_t localEdge, double t)
    {
        const ShellElementData& data = elementAtPoints(shell);
        const ShellReferenceElement& re = referenceElement(data);
        const ReferencePoint uv = referenceEdgePointAndDirection(re.cornerCount, localEdge, t).first;
        const PointGeometry geometry = geometryAt(re, data.definition(), uv[0], uv[1]);
        return EdgeSurfacePoint{geometry.x, geometry.nu};
    };
    std::vector<EdgeGeometry> report = mixedHybrid::geometryReport(m_reading, m_topology, tau, point, pool);
    // the edges whose curve a mid-side grid gives (applyMidsideGrids): the report follows the edges of the topology
    for (const ShellPartShell& shell : m_input.shells)
        for (std::size_t k = 0; k < shell.corners.count; ++k)
            if (shell.midside[k] >= 0)
                report[m_topology.indexOf(shell.corners.at(k), shell.corners.at(k + 1))].given = true;
    return report;
}

} // namespace oos::elements::mixedHybrid
