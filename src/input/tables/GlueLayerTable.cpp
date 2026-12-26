#include "oos/input/tables/GlueLayerTable.hpp"

#include "oos/base/errors/ContractError.hpp"
#include "oos/base/errors/ErrorMessage.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>
#include <utility>
#include <variant>

namespace oos::input
{

namespace
{

// A pair is glued with a glue option of 1 to 4 in magnitude (assembly::selectGluedPairs refuses the others).
constexpr std::int32_t LARGEST_GLUE_OPTION = 4;

// The faces of one body, those that share all their corners once.
struct Surface
{
    std::int32_t body = 0;
    std::vector<GlueLayerFace> faces;
};

[[noreturn]] void throwFaceProblem(std::int64_t row, const std::string& problem)
{
    throw base::ContractError(base::concatenate({"table 'contactFacesTable', row ", std::to_string(row), ": ", problem,
                                                 "; take every table of a snapshot from the same model"}));
}

// The row of each grid point by its ID.
class GridRows
{
public:
    explicit GridRows(const NodeTable& nodes)
    {
        const std::span<const std::int32_t> ids = nodes.ids();
        m_rows.reserve(ids.size());
        for (std::size_t row = 0; row < ids.size(); ++row)
            m_rows.emplace_back(ids[row], static_cast<std::int32_t>(row));
        std::sort(m_rows.begin(), m_rows.end());
    }
    [[nodiscard]] std::optional<std::int32_t> find(std::int32_t id) const
    {
        const auto at = std::lower_bound(m_rows.begin(), m_rows.end(), std::pair<std::int32_t, std::int32_t>{id, 0});
        return at != m_rows.end() && at->first == id ? std::optional<std::int32_t>(at->second) : std::nullopt;
    }

private:
    std::vector<std::pair<std::int32_t, std::int32_t>> m_rows;
};

using CornerKey = std::array<std::int32_t, 4>;

// The corners of a face, sorted (0 first for a triangle).
CornerKey cornersOf(const GlueLayerFace& face)
{
    CornerKey key{};
    std::copy_n(face.gridIds.begin(), face.cornerCount(), key.begin());
    std::sort(key.begin(), key.end());
    return key;
}

// Keeps one of the faces that have the same corners (a shell on the face of a solid), that of the lowest element.
void removeDoubles(std::vector<GlueLayerFace>& faces)
{
    std::vector<std::pair<CornerKey, std::size_t>> keys;
    for (std::size_t f = 0; f < faces.size(); ++f)
        keys.emplace_back(cornersOf(faces[f]), f);
    std::sort(
        keys.begin(), keys.end(), [&](const auto& a, const auto& b)
        { return a.first != b.first ? a.first < b.first : faces[a.second].elementId < faces[b.second].elementId; });
    std::vector<std::uint8_t> isDouble(faces.size(), 0);
    for (std::size_t k = 1; k < keys.size(); ++k)
        if (keys[k].first == keys[k - 1].first)
            isDouble[keys[k].second] = 1;
    std::size_t kept = 0;
    for (std::size_t f = 0; f < faces.size(); ++f)
        if (isDouble[f] == 0)
            faces[kept++] = faces[f];
    faces.resize(kept);
}

// Marks the edges of the shells of a body that no other of its shells has.
void markFreeEdges(std::vector<GlueLayerFace>& faces)
{
    struct Edge
    {
        std::int32_t low;
        std::int32_t high;
        std::size_t face;
        std::size_t edge;
    };
    std::vector<Edge> edges;
    for (std::size_t f = 0; f < faces.size(); ++f)
    {
        const std::size_t corners = faces[f].cornerCount();
        for (std::size_t k = 0; faces[f].isShell && k < corners; ++k)
        {
            const std::int32_t a = faces[f].gridIds[k];
            const std::int32_t b = faces[f].gridIds[(k + 1) % corners];
            edges.push_back({std::min(a, b), std::max(a, b), f, k});
        }
    }
    std::sort(edges.begin(), edges.end(),
              [](const Edge& a, const Edge& b)
              {
                  return a.low != b.low     ? a.low < b.low
                         : a.high != b.high ? a.high < b.high
                         : a.face != b.face ? a.face < b.face
                                            : a.edge < b.edge;
              });
    const auto isSame = [](const Edge& a, const Edge& b) { return a.low == b.low && a.high == b.high; };
    for (std::size_t k = 0; k < edges.size(); ++k)
    {
        const bool isShared =
            (k > 0 && isSame(edges[k], edges[k - 1])) || (k + 1 < edges.size() && isSame(edges[k], edges[k + 1]));
        if (!isShared)
            faces[edges[k].face].freeEdges |= static_cast<std::uint8_t>(1U << edges[k].edge);
    }
}

// The surfaces of the bodies `wanted` (sorted), in their order.
std::vector<Surface> surfacesOf(const base::ContractReader& table, const std::vector<std::int32_t>& wanted,
                                const NodeTable& nodes, std::span<const ElementBatch> batches)
{
    std::vector<Surface> surfaces;
    for (const std::int32_t body : wanted)
        surfaces.push_back({body, {}});
    const std::span<const std::int32_t> bodies = table.values<std::int32_t>("body");
    const std::span<const std::int32_t> elementIds = table.values<std::int32_t>("elementId");
    const base::ListView<std::int32_t> grids = table.lists<std::int32_t>("face");
    const base::BooleanView isShell = table.booleans("isShell");
    const std::span<const double> halfThicknesses = table.values<double>("halfThickness");
    const std::span<const double> offsets = table.values<double>("offset");
    const GridRows gridRows(nodes);
    const base::FixedListView<double> positions = nodes.positionsInBasic();
    for (std::int64_t row = 0; row < table.rowCount(); ++row)
    {
        const auto r = static_cast<std::size_t>(row);
        const auto at = std::lower_bound(wanted.begin(), wanted.end(), bodies[r]);
        if (at == wanted.end() || *at != bodies[r])
            continue;
        const std::span<const std::int32_t> points = grids[row];
        GlueLayerFace face;
        if (points.size() > MAX_GLUE_FACE_POINTS)
            throwFaceProblem(row, base::concatenate({"expected a face of 8 grid points at most, found ",
                                                     std::to_string(points.size())}));
        face.pointCount = static_cast<std::int32_t>(points.size());
        std::copy(points.begin(), points.end(), face.gridIds.begin());
        if (const auto shape = faceShapeFunctions(points, 0.0, 0.0); std::holds_alternative<std::string>(shape))
            throwFaceProblem(row, std::get<std::string>(shape));
        for (std::size_t k = 0; k < points.size(); ++k)
        {
            if (points[k] == 0)
                continue; // an absent mid-side point
            const std::optional<std::int32_t> gridRow = gridRows.find(points[k]);
            if (!gridRow)
                throwFaceProblem(row, base::concatenate({"expected grid points of the model, found ",
                                                         std::to_string(points[k]), ", which the node table lacks"}));
            const std::span<const double> x = positions[*gridRow];
            face.positions[k] = {x[0], x[1], x[2]};
        }
        face.elementId = elementIds[r];
        face.isShell = isShell[row];
        face.halfThickness = face.isShell ? halfThicknesses[r] : 0.0;
        face.offset = face.isShell ? offsets[r] : 0.0;
        face.halfThicknessFound = face.halfThickness;
        face.offsetFound = face.offset;
        surfaces[static_cast<std::size_t>(at - wanted.begin())].faces.push_back(face);
    }

    // The batch and the row of each element.
    std::vector<std::pair<std::int32_t, GlueLayerFace*>> byElement;
    for (Surface& surface : surfaces)
    {
        removeDoubles(surface.faces);
        markFreeEdges(surface.faces);
        for (GlueLayerFace& face : surface.faces)
            byElement.emplace_back(face.elementId, &face);
    }
    std::stable_sort(byElement.begin(), byElement.end(),
                     [](const auto& a, const auto& b) { return a.first < b.first; });
    for (std::size_t b = 0; b < batches.size(); ++b)
    {
        if (!batches[b].hasNodes())
            continue;
        const std::span<const std::int32_t> ids = batches[b].ids();
        for (std::size_t row = 0; row < ids.size(); ++row)
            for (auto at = std::lower_bound(byElement.begin(), byElement.end(), ids[row],
                                            [](const auto& entry, std::int32_t id) { return entry.first < id; });
                 at != byElement.end() && at->first == ids[row]; ++at)
            {
                at->second->batch = static_cast<std::int32_t>(b);
                at->second->batchRow = static_cast<std::int64_t>(row);
            }
    }
    for (const auto& [id, face] : byElement)
        if (face->batch < 0)
            throw base::ContractError(
                base::concatenate({"table 'contactFacesTable': expected faces of the elements of the model, found the "
                                   "element ",
                                   std::to_string(id),
                                   ", which no element table holds; take every table of a "
                                   "snapshot from the same model"}));
    return surfaces;
}

// The mean over the sides of the faces of their length (the typical element size of the tie).
double meanSideOf(const std::vector<GlueLayerFace>& faces)
{
    double sum = 0.0;
    std::size_t count = 0;
    for (const GlueLayerFace& face : faces)
        for (std::size_t k = 0; k < face.cornerCount(); ++k, ++count)
            sum += base::norm(face.positions[(k + 1) % face.cornerCount()] - face.positions[k]);
    return count > 0 ? sum / static_cast<double>(count) : 0.0;
}

// The faces of a surface by the cell of space their middle is in, to find those near a point.
class FaceGrid
{
public:
    explicit FaceGrid(const std::vector<GlueLayerFace>& faces)
    {
        for (const GlueLayerFace& face : faces)
            m_reach = std::max(m_reach, face.radius() + face.halfThickness + std::fabs(face.offset));
        m_size = m_reach > 0.0 ? 2.0 * m_reach : 1.0;
        for (std::size_t f = 0; f < faces.size(); ++f)
            m_entries.emplace_back(cellOf(faces[f].middle()), static_cast<std::int32_t>(f));
        std::sort(m_entries.begin(), m_entries.end());
    }
    // The faces that may come within `distance` of the ball of centre `x`, increasing.
    void near(const base::Vec3& x, double distance, std::vector<std::int32_t>& found) const
    {
        found.clear();
        const double reach = distance + m_reach;
        const Cell low = cellOf(x - base::Vec3{reach, reach, reach});
        const Cell high = cellOf(x + base::Vec3{reach, reach, reach});
        for (std::int64_t i = low[0]; i <= high[0]; ++i)
            for (std::int64_t j = low[1]; j <= high[1]; ++j)
            {
                // the cells of a column follow one another in the order of the entries
                auto at = std::lower_bound(m_entries.begin(), m_entries.end(),
                                           std::pair<Cell, std::int32_t>{Cell{i, j, low[2]}, 0});
                for (; at != m_entries.end() && at->first <= Cell{i, j, high[2]}; ++at)
                    found.push_back(at->second);
            }
        std::sort(found.begin(), found.end());
    }

private:
    using Cell = std::array<std::int64_t, 3>;

    [[nodiscard]] Cell cellOf(const base::Vec3& x) const
    {
        return {static_cast<std::int64_t>(std::floor(x[0] / m_size)),
                static_cast<std::int64_t>(std::floor(x[1] / m_size)),
                static_cast<std::int64_t>(std::floor(x[2] / m_size))};
    }

    double m_reach = 0.0;
    double m_size = 1.0;
    std::vector<std::pair<Cell, std::int32_t>> m_entries;
};

// The contacts of two surfaces, their faces numbered in each.
class PairSearch
{
public:
    PairSearch(const std::vector<GlueLayerFace>& secondary, const std::vector<GlueLayerFace>& primary,
               const GlueLayerTolerances& tolerances)
        : m_surfaces{&secondary, &primary}, m_grids{FaceGrid(secondary), FaceGrid(primary)}, m_tolerances(tolerances)
    {
    }

    std::vector<GlueLayerContact> run(GlueLayerPair& pair)
    {
        findFaces();
        findEdges(0);
        findEdges(1);
        pair.faceArea = m_faceArea;
        pair.edgeArea = m_edgeArea;
        return std::move(m_contacts);
    }

private:
    // Keeps a contact that has points, and adds its area.
    void keep(const GlueLayerContact& contact)
    {
        if (m_points.empty())
            return;
        double area = 0.0;
        for (const GlueLayerPoint& point : m_points)
            area += point.weight;
        (contact.kind == GlueContact::FaceOnFace ? m_faceArea : m_edgeArea) += area;
        m_contacts.push_back(contact);
    }

    void findFaces()
    {
        for (std::size_t f = 0; f < m_surfaces[0]->size(); ++f)
        {
            const GlueLayerFace& face = (*m_surfaces[0])[f];
            m_grids[1].near(face.middle(), reachOf(face), m_near);
            for (const std::int32_t other : m_near)
            {
                m_points.clear();
                appendFacePoints(face, (*m_surfaces[1])[static_cast<std::size_t>(other)], m_tolerances, m_points);
                keep({0, static_cast<std::int32_t>(f), other, -1, -1, 0, GlueContact::FaceOnFace});
            }
        }
    }

    // The free edges of the shells of one side on the faces and, for the secondary side, the edges of the other.
    void findEdges(std::uint8_t side)
    {
        const std::vector<GlueLayerFace>& others = *m_surfaces[1U - side];
        for (std::size_t f = 0; f < m_surfaces[side]->size(); ++f)
        {
            const GlueLayerFace& face = (*m_surfaces[side])[f];
            if (face.freeEdges == 0)
                continue;
            m_grids[1U - side].near(face.middle(), reachOf(face), m_near);
            for (std::size_t edge = 0; edge < face.cornerCount(); ++edge)
            {
                if (!face.isFreeEdge(edge))
                    continue;
                for (const std::int32_t other : m_near)
                {
                    const GlueLayerFace& second = others[static_cast<std::size_t>(other)];
                    GlueLayerContact contact{
                        0,    static_cast<std::int32_t>(f), other, static_cast<std::int8_t>(edge), -1,
                        side, GlueContact::EdgeOnFace};
                    if (edgeStandsOn(face, edge, second, m_tolerances))
                    {
                        m_points.clear();
                        appendEdgePoints(face, edge, second, m_tolerances, side == 1, m_points);
                        keep(contact);
                    }
                    if (side == 1)
                        continue; // two edges end to end are found once, from the secondary body
                    contact.kind = GlueContact::EdgeOnEdge;
                    for (std::size_t end = 0; end < second.cornerCount(); ++end)
                    {
                        if (!second.isFreeEdge(end))
                            continue;
                        contact.secondEdge = static_cast<std::int8_t>(end);
                        m_points.clear();
                        appendButtPoints(face, edge, second, end, m_tolerances, m_points);
                        keep(contact);
                    }
                }
            }
        }
    }

    [[nodiscard]] double reachOf(const GlueLayerFace& face) const
    {
        return face.radius() + face.halfThickness + std::fabs(face.offset) + m_tolerances.position +
               m_tolerances.inPlane;
    }

    std::array<const std::vector<GlueLayerFace>*, 2> m_surfaces;
    std::array<FaceGrid, 2> m_grids;
    GlueLayerTolerances m_tolerances;
    std::vector<std::int32_t> m_near;
    std::vector<GlueLayerPoint> m_points;
    std::vector<GlueLayerContact> m_contacts;
    double m_faceArea = 0.0;
    double m_edgeArea = 0.0;
};

} // namespace

std::optional<GlueMethod> glueMethodOf(const ParamTable* params, bool isMixedHybrid)
{
    const std::optional<ParamValue> value = params != nullptr ? params->find(GLUE_METHOD_PARAMETER) : std::nullopt;
    if (!value)
        return isMixedHybrid ? GlueMethod::InterfaceLayer : GlueMethod::PointTie;
    if (value->kind == ParamValue::Kind::Text && value->text == GLUE_METHOD_POINT_TIE)
        return GlueMethod::PointTie;
    if (value->kind == ParamValue::Kind::Text && value->text == GLUE_METHOD_INTERFACE_LAYER)
        return GlueMethod::InterfaceLayer;
    return std::nullopt;
}

GlueLayerTable::GlueLayerTable(const base::ContractReader& contactFaces, const ContactTable& contact,
                               const SubcaseTable* subcases, const NodeTable& nodes,
                               std::span<const ElementBatch> batches)
{
    for (std::int64_t row = 0; subcases != nullptr && row < subcases->rowCount() && !m_contactId; ++row)
        m_contactId = subcases->contactTableAtRow(row);
    if (!m_contactId || !contact.missingGlueColumns().empty())
        return; // nothing glued, or tables assembly::requireGlueContract refuses
    std::vector<std::int32_t> bodies;
    std::vector<double> givenTolerances;
    for (const std::int64_t row : contact.selectedPairRows(*m_contactId))
    {
        const GlueParameters parameters = contact.glueParameters(row);
        const std::int32_t option = parameters.glueOption.value_or(0);
        if (option == 0 || option < -LARGEST_GLUE_OPTION || option > LARGEST_GLUE_OPTION)
            continue;
        GlueLayerPair pair;
        pair.pairRow = row;
        pair.secondaryBody = contact.pairSecondaryBody(row);
        pair.primaryBody = contact.pairPrimaryBody(row);
        if (pair.secondaryBody != pair.primaryBody)
        {
            bodies.push_back(pair.secondaryBody);
            bodies.push_back(pair.primaryBody);
        }
        givenTolerances.push_back(parameters.errorTolerance.value_or(0.0));
        m_pairs.push_back(pair);
    }
    std::sort(bodies.begin(), bodies.end());
    bodies.erase(std::unique(bodies.begin(), bodies.end()), bodies.end());
    if (bodies.empty())
        return;
    const std::vector<Surface> surfaces = surfacesOf(contactFaces, bodies, nodes, batches);
    const auto surfaceOf = [&](std::int32_t body)
    { return static_cast<std::size_t>(std::lower_bound(bodies.begin(), bodies.end(), body) - bodies.begin()); };

    // The place of each face of a surface among those kept (−1: it meets none).
    std::vector<std::vector<std::int32_t>> places(surfaces.size());
    for (std::size_t s = 0; s < surfaces.size(); ++s)
        places[s].assign(surfaces[s].faces.size(), -1);
    for (std::size_t p = 0; p < m_pairs.size(); ++p)
    {
        GlueLayerPair& pair = m_pairs[p];
        if (pair.secondaryBody == pair.primaryBody)
            continue; // a body in contact with itself: its own faces do not part
        const std::array<std::size_t, 2> sides{surfaceOf(pair.secondaryBody), surfaceOf(pair.primaryBody)};
        pair.tolerances.inPlane = GLUE_LAYER_TOLERANCE_SHARE * meanSideOf(surfaces[sides[1]].faces);
        pair.tolerances.position = givenTolerances[p] > 0.0 ? givenTolerances[p] : pair.tolerances.inPlane;
        std::vector<GlueLayerContact> contacts =
            PairSearch(surfaces[sides[0]].faces, surfaces[sides[1]].faces, pair.tolerances).run(pair);
        pair.contactCount = static_cast<std::int64_t>(contacts.size());
        std::array<std::vector<std::uint8_t>, 2> isUsed{std::vector<std::uint8_t>(surfaces[sides[0]].faces.size(), 0),
                                                        std::vector<std::uint8_t>(surfaces[sides[1]].faces.size(), 0)};
        for (GlueLayerContact& found : contacts)
        {
            found.pair = static_cast<std::int32_t>(p);
            const auto place = [&](std::int32_t face, std::size_t side)
            {
                const auto f = static_cast<std::size_t>(face);
                isUsed[side][f] = 1;
                std::int32_t& at = places[sides[side]][f];
                if (at < 0)
                {
                    at = static_cast<std::int32_t>(m_faces.size());
                    m_faces.push_back(surfaces[sides[side]].faces[f]);
                }
                return at;
            };
            found.firstFace = place(found.firstFace, found.firstSide);
            found.secondFace = place(found.secondFace, 1U - found.firstSide);
            m_contacts.push_back(found);
        }
        for (std::size_t side = 0; side < 2; ++side)
        {
            double sum = 0.0;
            std::size_t count = 0;
            for (std::size_t f = 0; f < isUsed[side].size(); ++f)
                if (isUsed[side][f] != 0)
                {
                    sum += surfaces[sides[side]].faces[f].size();
                    ++count;
                }
            pair.cellSizes[side] = count > 0 ? sum / static_cast<double>(count) : 0.0;
        }
    }
}

void GlueLayerTable::appendPoints(const GlueLayerContact& contact, const GlueLayerFace& first,
                                  const GlueLayerFace& second, std::vector<GlueLayerPoint>& points) const
{
    const GlueLayerTolerances& tolerances = m_pairs[static_cast<std::size_t>(contact.pair)].tolerances;
    switch (contact.kind)
    {
    case GlueContact::FaceOnFace:
        appendFacePoints(first, second, tolerances, points);
        return;
    case GlueContact::EdgeOnFace:
        appendEdgePoints(first, static_cast<std::size_t>(contact.firstEdge), second, tolerances, contact.firstSide == 1,
                         points);
        return;
    case GlueContact::EdgeOnEdge:
        appendButtPoints(first, static_cast<std::size_t>(contact.firstEdge), second,
                         static_cast<std::size_t>(contact.secondEdge), tolerances, points);
        return;
    }
}

} // namespace oos::input
