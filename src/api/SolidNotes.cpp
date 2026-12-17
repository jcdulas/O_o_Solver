#include "SolidNotes.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/elements/core/ElementRegistry.hpp"
#include "oos/elements/core/SolidShapeFunctions.hpp"
#include "oos/input/tables/NestedListView.hpp"
#include "oos/input/tables/PiercingFootprint.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <string_view>
#include <utility>

namespace oos::api
{

namespace
{

struct SolidCard
{
    std::string_view name;
    elements::SolidShape shape;
};
constexpr std::array<SolidCard, 4> SOLID_CARDS{{{"SolidTetra", elements::SolidShape::Tetra4},
                                                {"SolidPyramid", elements::SolidShape::Pyram5},
                                                {"SolidPenta", elements::SolidShape::Penta6},
                                                {"SolidHexa", elements::SolidShape::Hexa8}}};

// Two faces lie on each other when their normals are opposite within this (the sine of their angle: about half a
// degree) and one is off the plane of the other by less than this share of its size.
constexpr double SAME_PLANE = 1.0e-2;
// Two corners of faces are the same place within this share of the size of the face.
constexpr double SAME_PLACE = 1.0e-4;

using Corners = std::array<std::int32_t, 4>; // node table rows, −1 for the fourth corner of a triangle

// A face of one solid only: its corners turning about its outward normal, and its solid.
struct SkinFace
{
    Corners corners{};
    std::size_t count = 3;
    std::uint8_t card = 0;
    std::int32_t id = 0;
};

class SolidCensus
{
public:
    explicit SolidCensus(const input::ModelSnapshot& snapshot)
        : m_snapshot(&snapshot), m_positions(snapshot.nodes().positionsInBasic())
    {
        for (std::size_t k = 0; k < SOLID_CARDS.size(); ++k)
        {
            const input::ElementBatch* batch = snapshot.findElementBatch(SOLID_CARDS[k].name);
            m_batches[k] = batch != nullptr && batch->hasNodeRows() ? batch : nullptr;
            m_hasSolids = m_hasSolids || (m_batches[k] != nullptr && batch->rowCount() > 0);
        }
    }

    [[nodiscard]] bool hasSolids() const { return m_hasSolids; }
    void addReversedNote(std::vector<base::Diagnostic>& diagnostics) const;
    void addUnjoinedNote(std::vector<base::Diagnostic>& diagnostics) const;
    void addShellNote(bool isMixedHybrid, std::vector<base::Diagnostic>& diagnostics) const;

private:
    [[nodiscard]] base::Vec3 at(std::int32_t row) const
    {
        const std::span<const double> x = m_positions[row];
        return {x[0], x[1], x[2]};
    }
    [[nodiscard]] std::int32_t gridCount() const { return static_cast<std::int32_t>(m_snapshot->nodes().rowCount()); }
    [[nodiscard]] std::int32_t gridId(std::int32_t row) const
    {
        return m_snapshot->nodes().ids()[static_cast<std::size_t>(row)];
    }
    // Calls visit(card, ID, grid rows) for each solid whose corners the model has.
    template <typename Visit>
    void forEachSolid(Visit visit) const
    {
        for (std::size_t k = 0; k < SOLID_CARDS.size(); ++k)
        {
            if (m_batches[k] == nullptr)
                continue;
            const std::size_t corners = elements::solidCornerCount(SOLID_CARDS[k].shape);
            const input::ConnectivityView nodes = m_batches[k]->nodeRows();
            const std::span<const std::int32_t> ids = m_batches[k]->ids();
            for (std::int64_t row = 0; row < m_batches[k]->rowCount(); ++row)
            {
                const std::span<const std::int32_t> grids = nodes[row];
                if (grids.size() >= corners &&
                    std::all_of(grids.begin(), grids.begin() + static_cast<std::ptrdiff_t>(corners),
                                [&](std::int32_t grid) { return grid >= 0 && grid < gridCount(); }))
                    visit(k, ids[static_cast<std::size_t>(row)], grids);
            }
        }
    }
    // Six times the volume of a solid (the sum over its faces of the tetrahedra from its first corner), negative when
    // its corners are numbered inside out.
    [[nodiscard]] double volumeOf(std::size_t card, std::span<const std::int32_t> grids) const
    {
        const base::Vec3 origin = at(grids[0]);
        double volume = 0.0;
        for (const elements::SolidFace& face : elements::solidFaces(SOLID_CARDS[card].shape))
        {
            const base::Vec3 x0 = at(grids[face.corners[0]]) - origin;
            for (std::size_t i = 2; i < face.cornerCount; ++i)
                volume += base::dot(x0, base::cross(at(grids[face.corners[i - 1]]) - origin,
                                                    at(grids[face.corners[i]]) - origin));
        }
        return volume;
    }
    [[nodiscard]] std::vector<SkinFace> skin() const;
    [[nodiscard]] base::Vec3 normalOf(const SkinFace& face) const;
    [[nodiscard]] bool overlap(const SkinFace& a, const SkinFace& b, std::int32_t grid) const;

    const input::ModelSnapshot* m_snapshot;
    base::FixedListView<double> m_positions;
    std::array<const input::ElementBatch*, SOLID_CARDS.size()> m_batches{};
    bool m_hasSolids = false;
};

base::Diagnostic noteOf(base::Severity severity, std::string code, std::string_view card, std::int32_t id,
                        std::string message)
{
    base::Diagnostic note;
    note.severity = severity;
    note.code = std::move(code);
    note.card = std::string(card);
    note.id = id;
    note.message = std::move(message);
    return note;
}

Corners sortedOf(const SkinFace& face)
{
    Corners key = face.corners;
    std::sort(key.begin(), key.end());
    return key;
}

// A hash of the corners of a face, whatever their order (the finaliser of splitmix64, Steele, Lea and Flood, Fast
// splittable pseudorandom number generators, OOPSLA 2014, summed over the corners then mixed again).
std::uint64_t hashOf(const Corners& corners)
{
    const auto mix = [](std::uint64_t z)
    {
        z += 0x9e3779b97f4a7c15ULL;
        z = (z ^ (z >> 30U)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27U)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31U);
    };
    std::uint64_t sum = 0;
    for (const std::int32_t corner : corners)
        sum += mix(static_cast<std::uint64_t>(static_cast<std::uint32_t>(corner)));
    return mix(sum);
}

// The faces that one solid only has. The faces of a large model are many times those of its skin: each grid point
// first takes the exclusive or of the hashes of its faces, which the two solids of an inner face cancel; the faces all
// of whose corners keep something are then few, and sorted to count their solids.
std::vector<SkinFace> SolidCensus::skin() const
{
    const auto forEachFace = [&](const auto& visit)
    {
        forEachSolid(
            [&](std::size_t card, std::int32_t id, std::span<const std::int32_t> grids)
            {
                for (const elements::SolidFace& given : elements::solidFaces(SOLID_CARDS[card].shape))
                {
                    SkinFace face;
                    face.corners.fill(-1);
                    face.count = given.cornerCount;
                    face.card = static_cast<std::uint8_t>(card);
                    face.id = id;
                    for (std::size_t i = 0; i < face.count; ++i)
                        face.corners[i] = grids[given.corners[i]];
                    visit(face, grids);
                }
            });
    };
    std::vector<std::uint64_t> left(static_cast<std::size_t>(gridCount()), 0);
    forEachFace(
        [&](const SkinFace& face, std::span<const std::int32_t>)
        {
            const std::uint64_t hash = hashOf(face.corners);
            for (std::size_t i = 0; i < face.count; ++i)
                left[static_cast<std::size_t>(face.corners[i])] ^= hash;
        });
    std::vector<SkinFace> faces;
    forEachFace(
        [&](SkinFace face, std::span<const std::int32_t> grids)
        {
            if (!std::all_of(face.corners.begin(), face.corners.begin() + static_cast<std::ptrdiff_t>(face.count),
                             [&](std::int32_t grid) { return left[static_cast<std::size_t>(grid)] != 0; }))
                return;
            if (volumeOf(face.card, grids) < 0.0)
                std::reverse(face.corners.begin(), face.corners.begin() + static_cast<std::ptrdiff_t>(face.count));
            faces.push_back(face);
        });
    std::sort(faces.begin(), faces.end(),
              [](const SkinFace& a, const SkinFace& b)
              {
                  const Corners first = sortedOf(a);
                  const Corners second = sortedOf(b);
                  return first != second ? first < second : a.id < b.id;
              });
    std::vector<SkinFace> out;
    for (std::size_t i = 0; i < faces.size();)
    {
        std::size_t end = i + 1;
        while (end < faces.size() && sortedOf(faces[end]) == sortedOf(faces[i]))
            ++end;
        if (end == i + 1)
            out.push_back(faces[i]);
        i = end;
    }
    return out;
}

base::Vec3 SolidCensus::normalOf(const SkinFace& face) const
{
    const base::Vec3 x0 = at(face.corners[0]);
    const base::Vec3 normal =
        face.count == 3 ? base::cross(at(face.corners[1]) - x0, at(face.corners[2]) - x0)
                        : base::cross(at(face.corners[2]) - x0, at(face.corners[3]) - at(face.corners[1]));
    const double length = base::norm(normal);
    return length > 0.0 ? normal / length : base::Vec3{};
}

// Whether two faces that share the grid point `grid` lie on each other: back to back in one plane, and the angles they
// make at that point have a part in common. Two faces whose corners are all at the same places are not: a mesh that
// matches and was left open (a crack, a joint of contact).
bool SolidCensus::overlap(const SkinFace& a, const SkinFace& b, std::int32_t grid) const
{
    const base::Vec3 normal = normalOf(a);
    const base::Vec3 other = normalOf(b);
    if (!(base::dot(normal, other) < 0.0) || base::norm(base::cross(normal, other)) > SAME_PLANE)
        return false;
    const base::Vec3 origin = at(grid);
    double size = 0.0;
    for (std::size_t i = 0; i < a.count; ++i)
        size = std::max(size, base::norm(at(a.corners[i]) - origin));
    const auto isOffPlane = [&](const SkinFace& face)
    {
        return std::any_of(face.corners.begin(), face.corners.begin() + static_cast<std::ptrdiff_t>(face.count),
                           [&](std::int32_t corner)
                           {
                               const base::Vec3 arm = at(corner) - origin;
                               return std::abs(base::dot(arm, normal)) > SAME_PLANE * base::norm(arm);
                           });
    };
    if (isOffPlane(a) || isOffPlane(b))
        return false;
    if (a.count == b.count)
    {
        const bool isSamePlace = std::all_of(
            a.corners.begin(), a.corners.begin() + static_cast<std::ptrdiff_t>(a.count),
            [&](std::int32_t corner)
            {
                return std::any_of(b.corners.begin(), b.corners.begin() + static_cast<std::ptrdiff_t>(b.count),
                                   [&](std::int32_t facing)
                                   { return base::norm(at(corner) - at(facing)) <= SAME_PLACE * size; });
            });
        if (isSamePlace)
            return false;
    }
    // The two sides of each face at the point, then whether a direction inside one angle is inside the other.
    struct Wedge
    {
        base::Vec3 first;
        base::Vec3 second;
    };
    const auto wedgeOf = [&](const SkinFace& face)
    {
        std::size_t k = 0;
        while (face.corners[k] != grid)
            ++k;
        const base::Vec3 after = at(face.corners[(k + 1) % face.count]) - origin;
        const base::Vec3 before = at(face.corners[(k + face.count - 1) % face.count]) - origin;
        return Wedge{after / base::norm(after), before / base::norm(before)};
    };
    const Wedge p = wedgeOf(a);
    const Wedge q = wedgeOf(b);
    const auto isInside = [&](const Wedge& wedge, const base::Vec3& direction)
    {
        const double sense = base::dot(base::cross(wedge.first, wedge.second), normal) < 0.0 ? -1.0 : 1.0;
        return sense * base::dot(base::cross(wedge.first, direction), normal) > SAME_PLANE &&
               sense * base::dot(base::cross(direction, wedge.second), normal) > SAME_PLANE;
    };
    const auto isPartIn = [&](const Wedge& inner, const Wedge& outer)
    {
        const base::Vec3 middle = inner.first + inner.second;
        const double length = base::norm(middle);
        return isInside(outer, inner.first) || isInside(outer, inner.second) ||
               (length > 0.0 && isInside(outer, middle / length));
    };
    return isPartIn(p, q) || isPartIn(q, p);
}

void SolidCensus::addReversedNote(std::vector<base::Diagnostic>& diagnostics) const
{
    std::size_t count = 0;
    std::size_t total = 0;
    std::size_t firstCard = 0;
    std::int32_t firstId = 0;
    forEachSolid(
        [&](std::size_t card, std::int32_t id, std::span<const std::int32_t> grids)
        {
            ++total;
            if (!(volumeOf(card, grids) < 0.0))
                return;
            if (count == 0 || id < firstId)
            {
                firstCard = card;
                firstId = id;
            }
            ++count;
        });
    if (count == 0)
        return;
    diagnostics.push_back(noteOf(
        base::Severity::Warning, "solid-numbering-reversed", SOLID_CARDS[firstCard].name, firstId,
        base::concatenate({std::to_string(count), " of the ", std::to_string(total),
                           " solids have their corners numbered inside out, a negative volume in the order of the card "
                           "(the first: ",
                           SOLID_CARDS[firstCard].name, " ", std::to_string(firstId),
                           "): they are computed as the same solids in the right order, and the results are those of "
                           "the shape the grid points draw. Check that this shape is the one meant; swap the two "
                           "opposite faces of these elements to remove this warning"})));
}

void SolidCensus::addUnjoinedNote(std::vector<base::Diagnostic>& diagnostics) const
{
    // A glued contact joins what the meshes do not.
    if (m_snapshot->hasTable(input::TableRole::ContactPairs) ||
        m_snapshot->hasTable(input::TableRole::ContactNodePairs))
        return;
    const std::vector<SkinFace> faces = skin();
    std::vector<std::pair<std::int32_t, std::uint32_t>> facesOfGrid;
    for (std::size_t f = 0; f < faces.size(); ++f)
        for (std::size_t i = 0; i < faces[f].count; ++i)
            facesOfGrid.emplace_back(faces[f].corners[i], static_cast<std::uint32_t>(f));
    std::sort(facesOfGrid.begin(), facesOfGrid.end());
    std::vector<std::uint8_t> isUnjoined(faces.size(), 0);
    std::size_t first = 0;
    std::size_t second = 0;
    std::int32_t firstGrid = -1;
    for (std::size_t begin = 0; begin < facesOfGrid.size();)
    {
        std::size_t end = begin;
        while (end < facesOfGrid.size() && facesOfGrid[end].first == facesOfGrid[begin].first)
            ++end;
        for (std::size_t i = begin; i < end; ++i)
            for (std::size_t j = i + 1; j < end; ++j)
            {
                const std::size_t a = facesOfGrid[i].second;
                const std::size_t b = facesOfGrid[j].second;
                if (!overlap(faces[a], faces[b], facesOfGrid[begin].first))
                    continue;
                if (firstGrid < 0)
                {
                    first = a;
                    second = b;
                    firstGrid = facesOfGrid[begin].first;
                }
                isUnjoined[a] = 1;
                isUnjoined[b] = 1;
            }
        begin = end;
    }
    if (firstGrid < 0)
        return;
    const auto nameOf = [&](const SkinFace& face)
    { return base::concatenate({SOLID_CARDS[face.card].name, " ", std::to_string(face.id)}); };
    diagnostics.push_back(noteOf(
        base::Severity::Warning, "solid-faces-not-joined", SOLID_CARDS[faces[first].card].name, faces[first].id,
        base::concatenate(
            {std::to_string(std::count(isUnjoined.begin(), isUnjoined.end(), std::uint8_t{1})),
             " faces of solids lie on a face of another solid and share some of its grid points only (the first: a "
             "face of ",
             nameOf(faces[first]), " on one of ", nameOf(faces[second]), ", at grid point ",
             std::to_string(gridId(firstGrid)),
             "): the two meshes do not match there, the solids are joined at the grid points they share alone and "
             "open between them, and the structure is far softer than one whose meshes match; give the two sides the "
             "same grid points, or join them with a glued contact"})));
}

void SolidCensus::addShellNote(bool isMixedHybrid, std::vector<base::Diagnostic>& diagnostics) const
{
    // What each grid point has: a solid (1), or something that holds a shell there besides the solids (2): a shell
    // that lies on them, another element, a rigid element.
    constexpr std::uint8_t ON_SOLID = 1;
    constexpr std::uint8_t IS_HELD = 2;
    std::vector<std::uint8_t> grids(static_cast<std::size_t>(gridCount()), 0);
    const auto mark = [&](std::int32_t row, std::uint8_t bit)
    {
        if (row >= 0 && row < gridCount())
            grids[static_cast<std::size_t>(row)] = static_cast<std::uint8_t>(grids[static_cast<std::size_t>(row)] | bit);
    };
    forEachSolid(
        [&](std::size_t, std::int32_t, std::span<const std::int32_t> rows)
        {
            for (const std::int32_t row : rows)
                mark(row, ON_SOLID);
        });
    const auto isOnSolid = [&](std::int32_t row)
    { return row >= 0 && row < gridCount() && (grids[static_cast<std::size_t>(row)] & ON_SOLID) != 0; };
    const auto shellCardOf = [](std::string_view card)
    {
        return std::find(input::PIERCED_SHELL_CARDS.begin(), input::PIERCED_SHELL_CARDS.end(), card) !=
               input::PIERCED_SHELL_CARDS.end();
    };
    const auto cornersOf = [](std::string_view card, std::span<const std::int32_t> rows)
    {
        const std::size_t count = card.find("Quad") != std::string_view::npos ? 4 : 3;
        return rows.size() < count ? std::span<const std::int32_t>() : rows.first(count);
    };
    for (const input::ElementBatch& batch : m_snapshot->elementBatches())
    {
        if (!batch.hasNodeRows() || std::any_of(SOLID_CARDS.begin(), SOLID_CARDS.end(), [&](const SolidCard& solid)
                                                { return solid.name == batch.card(); }))
            continue;
        const input::ConnectivityView nodes = batch.nodeRows();
        const bool isShell = shellCardOf(batch.card());
        for (std::int64_t row = 0; row < batch.rowCount(); ++row)
        {
            const std::span<const std::int32_t> corners = isShell ? cornersOf(batch.card(), nodes[row]) : nodes[row];
            // (a point mass holds nothing)
            if (corners.size() < 2 || (isShell && !std::all_of(corners.begin(), corners.end(), isOnSolid)))
                continue;
            for (const std::int32_t grid : corners)
                mark(grid, IS_HELD);
        }
    }
    if (m_snapshot->hasTable(input::TableRole::RigidElements))
    {
        const std::span<const std::int32_t> nodeIds = m_snapshot->rigidElements().nodeIds();
        std::vector<std::int32_t> rigid(nodeIds.begin(), nodeIds.end());
        std::sort(rigid.begin(), rigid.end());
        for (std::int32_t row = 0; row < gridCount(); ++row)
            if (std::binary_search(rigid.begin(), rigid.end(), gridId(row)))
                mark(row, IS_HELD);
    }
    std::size_t count = 0;
    std::string_view firstCard;
    std::int32_t firstId = 0;
    std::array<std::int32_t, 2> firstEdge{};
    for (const std::string_view card : input::PIERCED_SHELL_CARDS)
    {
        const input::ElementBatch* batch = m_snapshot->findElementBatch(card);
        if (batch == nullptr || !batch->hasNodeRows())
            continue;
        const input::ConnectivityView nodes = batch->nodeRows();
        for (std::int64_t row = 0; row < batch->rowCount(); ++row)
        {
            const std::span<const std::int32_t> corners = cornersOf(card, nodes[row]);
            for (std::size_t k = 0; k < corners.size(); ++k)
            {
                const std::int32_t a = corners[k];
                const std::int32_t b = corners[(k + 1) % corners.size()];
                if (!isOnSolid(a) || !isOnSolid(b) || grids[static_cast<std::size_t>(a)] != ON_SOLID ||
                    grids[static_cast<std::size_t>(b)] != ON_SOLID)
                    continue;
                const std::int32_t id = batch->ids()[static_cast<std::size_t>(row)];
                if (count == 0 || id < firstId)
                {
                    firstCard = card;
                    firstId = id;
                    firstEdge = {gridId(a), gridId(b)};
                }
                ++count;
            }
        }
    }
    if (count == 0)
        return;
    const std::string where =
        base::concatenate({std::to_string(count),
                           " edges of shells stand on solids that no shell lies on there (the first: the edge between "
                           "grid points ",
                           std::to_string(firstEdge[0]), " and ", std::to_string(firstEdge[1]), " of ", firstCard, " ",
                           std::to_string(firstId), ")"});
    if (isMixedHybrid)
    {
        diagnostics.push_back(noteOf(
            base::Severity::Information, "shell-clamped-on-solids", firstCard, firstId,
            base::concatenate({where, ": the solids of ", elements::MIXED_HYBRID_FORMULATION,
                               " hold the rotation of the shells there, which are clamped in them. With ",
                               elements::CLASSIC_FORMULATION,
                               " the same model has a hinge along these edges: its results are those of another "
                               "structure"})));
        return;
    }
    diagnostics.push_back(noteOf(
        base::Severity::Warning, "shell-hinged-on-solids", firstCard, firstId,
        base::concatenate(
            {where, ": the solids of ", elements::CLASSIC_FORMULATION,
             " have no rotation, and the shells turn freely about these edges, as on a hinge (a mechanism when nothing "
             "else holds them). To clamp them, continue the shells by one row on the faces of the solids, or join "
             "their edge to the solids by rigid elements over the thickness; ",
             elements::MIXED_HYBRID_FORMULATION, " clamps them by itself"})));
}

} // namespace

void addSolidNotes(const input::ModelSnapshot& snapshot, bool isMixedHybrid,
                   std::vector<base::Diagnostic>& diagnostics)
{
    const SolidCensus census(snapshot);
    if (!census.hasSolids())
        return;
    census.addReversedNote(diagnostics);
    census.addUnjoinedNote(diagnostics);
    census.addShellNote(isMixedHybrid, diagnostics);
}

} // namespace oos::api
