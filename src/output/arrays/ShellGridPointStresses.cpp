#include "oos/output/arrays/ShellGridPointStresses.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/InternalError.hpp"
#include "oos/base/threading/ParallelFor.hpp"
#include "oos/elements/core/FormulationModel.hpp"
#include "oos/elements/shells/ShellDirectors.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <optional>
#include <string_view>

namespace oos::output
{

namespace
{

// A shell has a stress at two fibres (Z1 and Z2), written as two rows per place (layers 1 and 2).
constexpr std::size_t FIBRES = 2;
// A stress in the basic system.
constexpr std::size_t COMPONENTS = STRESS_COMPONENTS;
using Tensor = StressTensor;

// The elements recovered by one task (the rows of a ShellQuad4 at its centre and corners: 10 rows of 8 values).
constexpr std::size_t RANGE_ELEMENTS = 512;

// The label of the arrays in the memory budget of the run.
constexpr const char* BUDGET_LABEL = "shell grid point stresses";
// The bytes the sectors take per place of a shell beside its axes: its corner in a sector (two indices), the share of
// its sector (a grid point ID and a list) and of its shell.
constexpr std::uint64_t SECTOR_BYTES_PER_PLACE = 48;

// The model parameter whose angle decides, without a reading of the formulation model, whether the surface folds
// between two shells (the angle within which ClassicFormulation shares the normals of its shells: ShellDirectors).
constexpr std::string_view FOLD_ANGLE_PARAMETER = "ShellNormalAngle";
constexpr double LARGEST_FOLD_ANGLE_DEGREES = 90.0;

// The readings of FormulationModel::surfaceEdges this takes: the edges of the shells, and those read sharp.
constexpr std::string_view SHELL_SURFACE = "Shells";
constexpr std::string_view SHARP_EDGE = "Sharp";
constexpr std::string_view SMOOTH_EDGE = "Smooth";

// The columns of the tables (class comment of ShellGridPointStresses).
const std::vector<std::string> STRESS_COLUMNS{"sector", "elements", "fiberDistance", "oxx",   "oyy",   "ozz",
                                              "txy",    "tyz",      "txz",           "major", "minor", "vonMises"};
const std::vector<std::string> DISCONTINUITY_COLUMNS{"sector", "elements", "fiberDistance", "oxx",      "oyy",     "ozz",
                                                     "txy",    "tyz",      "txz",           "vonMises", "relative"};
const std::vector<std::string> ELEMENT_COLUMNS{"fiberDistance", "vonMises", "relative"};

// The cosine of the fold angle of the model: PARAM ShellNormalAngle, 20 degrees when it is not given or not
// positive (a model that shares no normal still has smooth surfaces to read stresses on).
double foldCosineOf(const input::ModelSnapshot& snapshot)
{
    double degrees = elements::DEFAULT_SHELL_NORMAL_ANGLE_DEGREES;
    if (snapshot.hasTable(input::TableRole::Params))
        if (const std::optional<input::ParamValue> value = snapshot.params().find(FOLD_ANGLE_PARAMETER))
        {
            const double given = value->kind == input::ParamValue::Kind::Real      ? value->real
                                 : value->kind == input::ParamValue::Kind::Integer ? static_cast<double>(value->integer)
                                                                                   : 0.0;
            if (given > 0.0)
                degrees = std::min(given, LARGEST_FOLD_ANGLE_DEGREES);
        }
    return std::cos(degrees * std::numbers::pi / 180.0);
}

// The plane stress (sxx, syy, sxy) of the axes of a place, in the basic system:
// σ = sxx x⊗x + syy y⊗y + sxy (x⊗y + y⊗x), y = normal × x.
Tensor inBasic(const elements::ElementRowAxes& axes, double sxx, double syy, double sxy)
{
    const base::Vec3 x = axes.x;
    const base::Vec3 y = base::cross(axes.normal, axes.x);
    const auto component = [&](std::size_t i, std::size_t j)
    { return sxx * x[i] * x[j] + syy * y[i] * y[j] + sxy * (x[i] * y[j] + y[i] * x[j]); };
    return {component(0, 0), component(1, 1), component(2, 2), component(0, 1), component(1, 2), component(0, 2)};
}

// t·σ·u for two vectors and a stress in the basic system.
double projected(const Tensor& s, base::Vec3 t, base::Vec3 u)
{
    const base::Vec3 su{s[0] * u[0] + s[3] * u[1] + s[5] * u[2], s[3] * u[0] + s[1] * u[1] + s[4] * u[2],
                        s[5] * u[0] + s[4] * u[1] + s[2] * u[2]};
    return base::dot(t, su);
}

// A stress of the plane normal to `from`, turned to the plane normal to `to` (unit vectors) by the smallest rotation
// that takes one normal to the other: R σ Rᵀ with R = I + K + K² / (1 + c), K the cross product matrix of
// v = from × to and c = from · to (the rotation formula of O. Rodrigues about the axis v by the angle of the two
// normals). The same stress when the normals are the same; two opposite normals are not turned (no sector holds such
// shells).
Tensor turnedToPlane(const Tensor& stress, base::Vec3 from, base::Vec3 to)
{
    const base::Vec3 v = base::cross(from, to);
    const double c = base::dot(from, to);
    if (base::dot(v, v) == 0.0 || c <= -1.0)
        return stress;
    const double k[3][3] = {{0.0, -v[2], v[1]}, {v[2], 0.0, -v[0]}, {-v[1], v[0], 0.0}};
    double r[3][3];
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
        {
            double squared = 0.0;
            for (std::size_t m = 0; m < 3; ++m)
                squared += k[i][m] * k[m][j];
            r[i][j] = (i == j ? 1.0 : 0.0) + k[i][j] + squared / (1.0 + c);
        }
    const double s[3][3] = {{stress[0], stress[3], stress[5]},
                            {stress[3], stress[1], stress[4]},
                            {stress[5], stress[4], stress[2]}};
    const auto component = [&](std::size_t i, std::size_t j)
    {
        double sum = 0.0;
        for (std::size_t a = 0; a < 3; ++a)
            for (std::size_t b = 0; b < 3; ++b)
                sum += r[i][a] * s[a][b] * r[j][b];
        return sum;
    };
    return {component(0, 0), component(1, 1), component(2, 2), component(0, 1), component(1, 2), component(0, 2)};
}

// The two principal values of a stress in the plane normal to `normal` (`along` a direction that is not normal to
// the plane): those of its 2 × 2 part there, (s11 + s22)/2 ± √(((s11 − s22)/2)² + s12²).
std::array<double, 2> principalValuesInPlane(const Tensor& stress, base::Vec3 normal, base::Vec3 along)
{
    const base::Vec3 t1 = base::normalized(along - base::dot(along, normal) * normal);
    const base::Vec3 t2 = base::cross(normal, t1);
    const double s11 = projected(stress, t1, t1);
    const double s22 = projected(stress, t2, t2);
    const double s12 = projected(stress, t1, t2);
    const double mean = 0.5 * (s11 + s22);
    const double radius = std::sqrt(0.25 * (s11 - s22) * (s11 - s22) + s12 * s12);
    return {mean + radius, mean - radius};
}

// One side of a shell: its two grid points (the lower ID first), the shell, its two corners at those grid points, and
// whether the shell goes around from the lower to the higher.
struct ShellEdge
{
    std::int32_t lower = 0;
    std::int32_t higher = 0;
    std::size_t shell = 0;
    std::size_t cornerAtLower = 0;
    std::size_t cornerAtHigher = 0;
    bool isForward = false;

    [[nodiscard]] bool isSameEdgeAs(const ShellEdge& other) const noexcept
    {
        return lower == other.lower && higher == other.higher;
    }
};

// The edges of the shells the formulation model reads: (lower grid ID, higher grid ID, whether it is sharp), sorted;
// an edge it reads neither sharp nor smooth (a raw one) is not listed, and is decided by the fold angle.
struct EdgeReading
{
    std::int32_t lower = 0;
    std::int32_t higher = 0;
    bool isSharp = false;
};

std::vector<EdgeReading> edgeReadingsOf(const elements::FormulationModel* model)
{
    std::vector<EdgeReading> readings; // bounded by the edges of the shells
    if (model == nullptr)
        return readings;
    for (const elements::SurfaceEdgeReading& edge : model->surfaceEdges())
        if (edge.surface == SHELL_SURFACE && (edge.state == SHARP_EDGE || edge.state == SMOOTH_EDGE))
            readings.push_back({std::min(edge.grid1, edge.grid2), std::max(edge.grid1, edge.grid2),
                                edge.state == SHARP_EDGE});
    std::sort(readings.begin(), readings.end(), [](const EdgeReading& a, const EdgeReading& b)
              { return a.lower != b.lower ? a.lower < b.lower : a.higher < b.higher; });
    return readings;
}

std::optional<bool> isReadSharp(const std::vector<EdgeReading>& readings, const ShellEdge& edge)
{
    const auto found = std::lower_bound(readings.begin(), readings.end(), edge,
                                        [](const EdgeReading& reading, const ShellEdge& sought) {
                                            return reading.lower != sought.lower ? reading.lower < sought.lower
                                                                                 : reading.higher < sought.higher;
                                        });
    if (found == readings.end() || found->lower != edge.lower || found->higher != edge.higher)
        return std::nullopt;
    return found->isSharp;
}

// The root of a corner in the forest of the corners joined so far (path halving).
std::size_t rootOf(std::vector<std::size_t>& parent, std::size_t corner)
{
    while (parent[corner] != corner)
    {
        parent[corner] = parent[parent[corner]];
        corner = parent[corner];
    }
    return corner;
}

void join(std::vector<std::size_t>& parent, std::size_t a, std::size_t b)
{
    const std::size_t rootA = rootOf(parent, a);
    const std::size_t rootB = rootOf(parent, b);
    if (rootA != rootB)
        parent[std::max(rootA, rootB)] = std::min(rootA, rootB);
}

} // namespace

bool GridPointKindSelection::takes(std::int32_t id) const
{
    if (!isRequested)
        return false;
    return isAll || std::binary_search(members.begin(), members.end(), id);
}

bool GridPointKindSelection::selectsSameAs(const GridPointKindSelection& other) const
{
    if (isRequested != other.isRequested)
        return false;
    if (!isRequested)
        return true;
    return isAll == other.isAll &&
           (isAll || std::equal(members.begin(), members.end(), other.members.begin(), other.members.end()));
}

bool ShellGridPointSelection::selectsSameAs(const ShellGridPointSelection& other) const
{
    return stress.selectsSameAs(other.stress) && discontinuity.selectsSameAs(other.discontinuity) &&
           elementDiscontinuity.selectsSameAs(other.elementDiscontinuity);
}

struct ShellGridPointStresses::ShellStresses
{
    // Per corner of each shell (the place Shell::firstPlace + 1 + corner) and fibre.
    std::vector<std::array<Tensor, FIBRES>> tensors;
    std::vector<std::array<double, FIBRES>> fibreDistances;
    // Per shell: the fibres it has rows for (0: none, the shell is left out of its sectors).
    std::vector<std::uint8_t> fibreCount;
};

ShellGridPointStresses::ShellGridPointStresses(const assembly::ElementSet& set, const assembly::DofMap& dofMap,
                                               base::MemoryBudget& budget, base::ThreadPool* pool)
    : m_set(&set), m_dofMap(&dofMap)
{
    readShells(pool);
    m_reservation = budget.reserve(
        m_places.size() * (sizeof(elements::ElementRowAxes) + SECTOR_BYTES_PER_PLACE), BUDGET_LABEL);
    cutSectors();
}

void ShellGridPointStresses::readShells(base::ThreadPool* pool)
{
    const std::span<const assembly::AssemblyBatch> batches = m_set->batches();
    for (std::size_t b = 0; b < batches.size(); ++b)
    {
        const assembly::AssemblyBatch& batch = batches[b];
        const auto rowCount = static_cast<std::size_t>(batch.view.rowCount());
        if (!batch.family->facets().has(elements::Facet::Recovery) || rowCount == 0)
            continue;
        // The axes range by range on the pool (those of a shell of MixedHybridFormulation read its element), kept
        // in the order of the rows.
        const std::size_t pieces = base::pieceCount(rowCount, RANGE_ELEMENTS);
        std::vector<std::vector<elements::ElementRowAxes>> axesOfPiece(pieces);
        std::vector<std::uint8_t> isGiven(pieces, 0);
        base::parallelFor(pool, pieces, 1, [&](std::size_t first, std::size_t last) {
            for (std::size_t piece = first; piece < last; ++piece)
            {
                const elements::ElementRange range{static_cast<std::int64_t>(piece * RANGE_ELEMENTS),
                                                   static_cast<std::int64_t>(
                                                       std::min(rowCount, (piece + 1) * RANGE_ELEMENTS))};
                isGiven[piece] = batch.family->recoverRowAxes(batch.view, range, axesOfPiece[piece]) ? 1 : 0;
            }
        });
        // The properties of the elements, read for a batch of shells only (a card without property has no such
        // column).
        if (std::find(isGiven.begin(), isGiven.end(), std::uint8_t{1}) == isGiven.end())
            continue;
        const std::span<const std::int32_t> propertyIds = batch.view.batch().propertyIds();
        for (std::size_t piece = 0; piece < pieces; ++piece)
        {
            if (isGiven[piece] == 0)
                continue;
            const std::vector<elements::ElementRowAxes>& axes = axesOfPiece[piece];
            // The places of one element follow each other: its centre (grid point 0), then its corners.
            for (std::size_t first = 0; first < axes.size();)
            {
                std::size_t last = first + 1;
                while (last < axes.size() && axes[last].elementRow == axes[first].elementRow)
                    ++last;
                if (axes[first].nodeId != 0 || last - first < 3)
                    throw base::InternalError(base::concatenate(
                        {"ShellGridPointStresses: expected the axes of a ", batch.view.card(),
                         " at its centre then at its corners, found ", std::to_string(last - first),
                         " places that start at grid point ", std::to_string(axes[first].nodeId)}));
                Shell shell;
                shell.batch = b;
                shell.row = axes[first].elementRow;
                shell.elementId = batch.view.elementId(shell.row);
                const auto row = static_cast<std::size_t>(shell.row);
                shell.propertyId = row < propertyIds.size() ? propertyIds[row] : 0;
                shell.firstPlace = m_places.size();
                shell.cornerCount = last - first - 1;
                m_places.insert(m_places.end(), axes.begin() + static_cast<std::ptrdiff_t>(first),
                                axes.begin() + static_cast<std::ptrdiff_t>(last));
                m_shells.push_back(shell);
                first = last;
            }
        }
    }
}

void ShellGridPointStresses::cutSectors()
{
    // The sides of the shells, those of one edge together.
    std::vector<ShellEdge> edges; // bounded by the sides of the shells
    for (std::size_t s = 0; s < m_shells.size(); ++s)
    {
        const Shell& shell = m_shells[s];
        for (std::size_t c = 0; c < shell.cornerCount; ++c)
        {
            const std::size_t next = (c + 1) % shell.cornerCount;
            const std::int32_t from = m_places[shell.firstPlace + 1 + c].nodeId;
            const std::int32_t to = m_places[shell.firstPlace + 1 + next].nodeId;
            edges.push_back(from < to ? ShellEdge{from, to, s, c, next, true} : ShellEdge{to, from, s, next, c, false});
        }
    }
    std::sort(edges.begin(), edges.end(), [](const ShellEdge& a, const ShellEdge& b) {
        if (a.lower != b.lower)
            return a.lower < b.lower;
        if (a.higher != b.higher)
            return a.higher < b.higher;
        return a.shell < b.shell;
    });

    const std::vector<EdgeReading> readings = edgeReadingsOf(m_dofMap->formulation());
    const double foldCosine = foldCosineOf(m_set->index().snapshot());
    const auto placeAt = [&](std::size_t shell, std::size_t corner) { return m_shells[shell].firstPlace + 1 + corner; };
    // Whether the surface is smooth from one shell of an edge to the other (class comment).
    const auto isSmoothAcross = [&](const ShellEdge& a, const ShellEdge& b)
    {
        if (m_shells[a.shell].propertyId != m_shells[b.shell].propertyId || a.isForward == b.isForward)
            return false;
        if (const std::optional<bool> isSharp = isReadSharp(readings, a))
            return !*isSharp;
        const double atLower = base::dot(m_places[placeAt(a.shell, a.cornerAtLower)].normal,
                                         m_places[placeAt(b.shell, b.cornerAtLower)].normal);
        const double atHigher = base::dot(m_places[placeAt(a.shell, a.cornerAtHigher)].normal,
                                          m_places[placeAt(b.shell, b.cornerAtHigher)].normal);
        return std::min(atLower, atHigher) >= foldCosine;
    };

    // The corners joined across the smooth edges: one tree per sector.
    std::vector<std::size_t> parent(m_places.size());
    std::iota(parent.begin(), parent.end(), std::size_t{0});
    for (std::size_t first = 0; first < edges.size();)
    {
        std::size_t last = first + 1;
        while (last < edges.size() && edges[last].isSameEdgeAs(edges[first]))
            ++last;
        if (last - first == 2 && isSmoothAcross(edges[first], edges[first + 1]))
        {
            const ShellEdge& a = edges[first];
            const ShellEdge& b = edges[first + 1];
            join(parent, placeAt(a.shell, a.cornerAtLower), placeAt(b.shell, b.cornerAtLower));
            join(parent, placeAt(a.shell, a.cornerAtHigher), placeAt(b.shell, b.cornerAtHigher));
        }
        first = last;
    }

    // The sectors by grid point then lowest element ID, their shells by element ID.
    struct RootedCorner
    {
        std::size_t root = 0;
        std::int32_t elementId = 0;
        SectorCorner corner;
    };
    std::vector<RootedCorner> corners; // bounded by the corners of the shells
    for (std::size_t s = 0; s < m_shells.size(); ++s)
        for (std::size_t c = 0; c < m_shells[s].cornerCount; ++c)
            corners.push_back({rootOf(parent, placeAt(s, c)), m_shells[s].elementId, {s, c}});
    std::sort(corners.begin(), corners.end(), [](const RootedCorner& a, const RootedCorner& b)
              { return a.root != b.root ? a.root < b.root : a.elementId < b.elementId; });
    for (std::size_t first = 0; first < corners.size();)
    {
        std::size_t last = first + 1;
        while (last < corners.size() && corners[last].root == corners[first].root)
            ++last;
        Sector sector;
        sector.gridId = m_places[placeAt(corners[first].corner.shell, corners[first].corner.corner)].nodeId;
        for (std::size_t i = first; i < last; ++i)
            sector.corners.push_back(corners[i].corner);
        m_sectors.push_back(std::move(sector));
        first = last;
    }
    const auto lowestElementOf = [&](const Sector& sector) { return m_shells[sector.corners.front().shell].elementId; };
    std::sort(m_sectors.begin(), m_sectors.end(), [&](const Sector& a, const Sector& b)
              { return a.gridId != b.gridId ? a.gridId < b.gridId : lowestElementOf(a) < lowestElementOf(b); });
}

ShellGridPointStresses::ShellStresses ShellGridPointStresses::stressesOf(
    const elements::NodalDisplacements& displacements, base::ThreadPool* pool) const
{
    ShellStresses stresses;
    stresses.tensors.assign(m_places.size(), {});
    stresses.fibreDistances.assign(m_places.size(), {});
    stresses.fibreCount.assign(m_shells.size(), 0);
    const std::array<elements::RecoveryOutput, 1> outputs{
        elements::RecoveryOutput::of(elements::ElementOutput::Stresses).withCorners(true)};
    const std::span<const assembly::AssemblyBatch> batches = m_set->batches();
    // The shells of one batch follow each other in m_shells: each range of them is recovered by one task, which writes
    // the places of its own shells only.
    for (std::size_t firstShell = 0; firstShell < m_shells.size();)
    {
        std::size_t lastShell = firstShell + 1;
        while (lastShell < m_shells.size() && m_shells[lastShell].batch == m_shells[firstShell].batch)
            ++lastShell;
        const assembly::AssemblyBatch& batch = batches[m_shells[firstShell].batch];
        const std::vector<std::string> columns = batch.family->outputColumns(elements::ElementOutput::Stresses);
        const auto columnOf = [&](std::string_view name)
        {
            const auto found = std::find(columns.begin(), columns.end(), name);
            if (found == columns.end())
                throw base::InternalError(base::concatenate(
                    {"ShellGridPointStresses: expected the column ", name, " in the stress rows of ",
                     batch.view.card(), ", a shell with axes for its rows"}));
            return static_cast<std::size_t>(found - columns.begin());
        };
        const std::size_t fibreColumn = columnOf("fiberDistance");
        const std::size_t xx = columnOf("oxx");
        const std::size_t yy = columnOf("oyy");
        const std::size_t xy = columnOf("txy");
        const std::size_t count = lastShell - firstShell;
        base::parallelFor(pool, count, RANGE_ELEMENTS, [&](std::size_t begin, std::size_t end) {
            // The rows of these shells: a range of consecutive rows of the batch holds them all.
            const elements::ElementRange range{m_shells[firstShell + begin].row,
                                               m_shells[firstShell + end - 1].row + 1};
            std::array<elements::ElementResultBlock, 1> blocks;
            batch.family->recoverOutputs(batch.view, range, outputs, displacements, blocks);
            const elements::ElementResultBlock& block = blocks[0];
            std::size_t r = 0;
            for (std::size_t s = firstShell + begin; s < firstShell + end; ++s)
            {
                const Shell& shell = m_shells[s];
                while (r < block.size() && block.elementRow(r) < shell.row)
                    ++r;
                // The fibres of its centre, and whether each corner has rows of its own.
                std::array<Tensor, FIBRES> centre{};
                std::array<double, FIBRES> centreDistances{};
                std::size_t centreFibres = 0;
                std::vector<std::uint8_t> cornerFibres(shell.cornerCount, 0); // bounded by the corners of a shell
                for (; r < block.size() && block.elementRow(r) == shell.row; ++r)
                {
                    const elements::ResultPlace place = block.place(r);
                    if (place.layer < 1 || static_cast<std::size_t>(place.layer) > FIBRES)
                        continue;
                    const auto fibre = static_cast<std::size_t>(place.layer - 1);
                    const std::span<const double> values = block.values(r);
                    if (place.nodeId == 0)
                    {
                        centre[fibre] = inBasic(m_places[shell.firstPlace], values[xx], values[yy], values[xy]);
                        centreDistances[fibre] = values[fibreColumn];
                        centreFibres = std::max(centreFibres, fibre + 1);
                        continue;
                    }
                    for (std::size_t c = 0; c < shell.cornerCount; ++c)
                    {
                        const std::size_t at = shell.firstPlace + 1 + c;
                        if (m_places[at].nodeId != place.nodeId)
                            continue;
                        stresses.tensors[at][fibre] = inBasic(m_places[at], values[xx], values[yy], values[xy]);
                        stresses.fibreDistances[at][fibre] = values[fibreColumn];
                        cornerFibres[c] = static_cast<std::uint8_t>(std::max<std::size_t>(cornerFibres[c], fibre + 1));
                        break;
                    }
                }
                // A corner without rows takes the stress of the centre (a shell of uniform stress).
                std::size_t fibres = FIBRES;
                for (std::size_t c = 0; c < shell.cornerCount; ++c)
                {
                    const std::size_t at = shell.firstPlace + 1 + c;
                    if (cornerFibres[c] == 0)
                    {
                        stresses.tensors[at] = centre;
                        stresses.fibreDistances[at] = centreDistances;
                        cornerFibres[c] = static_cast<std::uint8_t>(centreFibres);
                    }
                    fibres = std::min<std::size_t>(fibres, cornerFibres[c]);
                }
                stresses.fibreCount[s] = static_cast<std::uint8_t>(fibres);
            }
        });
        firstShell = lastShell;
    }
    return stresses;
}

// The stresses of the shells of one sector at one fibre, in the tangent plane of the sector (class comment).
struct ShellGridPointStresses::SectorFibre
{
    std::size_t count = 0;        // the shells of the sector that have the fibre
    double distance = 0.0;        // the mean of their fibre distances
    Tensor mean{};                // the mean of their stresses
    double meanVonMises = 0.0;    // vm(mean)
    Tensor squares{};             // Σ Δ² of each component, Δ the difference of a shell to the mean
    double vonMisesSquares = 0.0; // Σ vm(Δ)²
    double largest = 0.0;         // the largest vm of the stresses of the shells

    [[nodiscard]] double share() const noexcept { return 1.0 / static_cast<double>(count); }
};

// What each shell gathers from the sectors of its corners, per fibre: Σ vm(Δ)² and Σ vm(σ̄)² over its corners, the
// largest von Mises value of those sectors, and the sum of its fibre distances.
struct ShellGridPointStresses::ElementSums
{
    std::array<double, FIBRES> squares{};
    std::array<double, FIBRES> stressSquares{};
    std::array<double, FIBRES> largest{};
    std::array<double, FIBRES> distances{};
};

base::Vec3 ShellGridPointStresses::tangentNormalOf(const Sector& sector) const
{
    base::Vec3 sum{};
    for (const SectorCorner& corner : sector.corners)
        sum = sum + m_places[placeOf(corner)].normal;
    return base::normalized(sum);
}

ShellGridPointStresses::SectorFibre ShellGridPointStresses::fibreOf(const Sector& sector, base::Vec3 normal,
                                                                    std::size_t fibre, const ShellStresses& stresses,
                                                                    std::vector<double>& differences) const
{
    // The mean over the shells of the sector that have this fibre, each stress turned to the tangent plane (the flat
    // shells of a curved surface are then compared in one plane).
    SectorFibre result;
    std::vector<Tensor> turned(sector.corners.size()); // bounded by the shells at a grid point
    for (std::size_t i = 0; i < sector.corners.size(); ++i)
    {
        if (stresses.fibreCount[sector.corners[i].shell] <= fibre)
            continue;
        const std::size_t at = placeOf(sector.corners[i]);
        turned[i] = turnedToPlane(stresses.tensors[at][fibre], m_places[at].normal, normal);
        for (std::size_t k = 0; k < COMPONENTS; ++k)
            result.mean[k] += turned[i][k];
        result.distance += stresses.fibreDistances[at][fibre];
        ++result.count;
    }
    differences.assign(sector.corners.size(), 0.0);
    if (result.count == 0)
        return result;
    for (double& value : result.mean)
        value *= result.share();
    result.distance *= result.share();
    result.meanVonMises = vonMisesOf(result.mean);

    // The differences of the shells to the mean.
    for (std::size_t i = 0; i < sector.corners.size(); ++i)
    {
        if (stresses.fibreCount[sector.corners[i].shell] <= fibre)
            continue;
        Tensor difference{};
        for (std::size_t k = 0; k < COMPONENTS; ++k)
        {
            difference[k] = turned[i][k] - result.mean[k];
            result.squares[k] += difference[k] * difference[k];
        }
        differences[i] = vonMisesOf(difference);
        result.vonMisesSquares += differences[i] * differences[i];
        result.largest = std::max(result.largest, vonMisesOf(turned[i]));
    }
    return result;
}

void ShellGridPointStresses::appendElementRows(const ShellStresses& stresses, const std::vector<ElementSums>& sums,
                                               const GridPointKindSelection& chosen,
                                               const assembly::ElementVolumes* volumes,
                                               ShellGridPointBlocks& blocks) const
{
    const std::span<const assembly::AssemblyBatch> batches = m_set->batches();
    for (std::size_t s = 0; s < m_shells.size(); ++s)
    {
        const Shell& shell = m_shells[s];
        // One block per batch of shells, under its element type.
        if (s == 0 || m_shells[s - 1].batch != shell.batch)
        {
            blocks.elementDiscontinuities.emplace_back(batches[shell.batch].family->resultElementType(false),
                                                       elements::ElementResultBlock{});
            blocks.elementDiscontinuities.back().second.reset(ELEMENT_COLUMNS);
        }
        if (!chosen.takes(shell.elementId))
            continue;
        const double share = 1.0 / static_cast<double>(shell.cornerCount);
        const std::span<const double> volumesOfBatch =
            volumes != nullptr ? volumes->volumesOf(shell.batch) : std::span<const double>{};
        const auto row = static_cast<std::size_t>(shell.row);
        for (std::size_t fibre = 0; fibre < stresses.fibreCount[s]; ++fibre)
        {
            // Each fibre counts for its share of the volume of the shell.
            if (row < volumesOfBatch.size())
                blocks.errorSums.add(volumesOfBatch[row] / static_cast<double>(stresses.fibreCount[s]),
                                     sums[s].squares[fibre] * share, sums[s].stressSquares[fibre] * share);
            const double rootMeanSquare = std::sqrt(sums[s].squares[fibre] * share);
            const std::array<double, 3> values{sums[s].distances[fibre] * share, rootMeanSquare,
                                               discontinuityRatio(rootMeanSquare, sums[s].largest[fibre])};
            blocks.elementDiscontinuities.back().second.append(shell.row, shell.elementId,
                                                               {0, static_cast<std::int32_t>(fibre + 1)}, values);
        }
    }
}

std::vector<std::size_t> ShellGridPointStresses::batches() const
{
    std::vector<std::size_t> indices;
    for (const Shell& shell : m_shells)
        if (indices.empty() || indices.back() != shell.batch)
            indices.push_back(shell.batch);
    return indices;
}

ShellGridPointBlocks ShellGridPointStresses::recover(const elements::NodalDisplacements& displacements,
                                                     const ShellGridPointSelection& chosen, base::MemoryBudget& budget,
                                                     base::ThreadPool* pool,
                                                     const assembly::ElementVolumes* volumes) const
{
    ShellGridPointBlocks blocks;
    if (isEmpty() || !chosen.isRequested())
        return blocks;
    // The stresses of the case at every place (ShellStresses), given back with this call.
    const base::MemoryReservation reservation = budget.reserve(
        m_places.size() * (sizeof(std::array<Tensor, FIBRES>) + sizeof(std::array<double, FIBRES>)), BUDGET_LABEL);
    const ShellStresses stresses = stressesOf(displacements, pool);
    blocks.stress.reset(STRESS_COLUMNS);
    blocks.discontinuity.reset(DISCONTINUITY_COLUMNS);

    std::vector<ElementSums> sums(m_shells.size()); // bounded by the shells
    std::vector<double> differences;                // vm(Δ) of each shell of a sector
    std::int64_t stressRow = 0;
    std::int64_t discontinuityRow = 0;
    for (const Sector& sector : m_sectors)
    {
        const auto sectorId = static_cast<double>(m_shells[sector.corners.front().shell].elementId);
        const base::Vec3 normal = tangentNormalOf(sector);
        for (std::size_t fibre = 0; fibre < FIBRES; ++fibre)
        {
            const SectorFibre at = fibreOf(sector, normal, fibre, stresses, differences);
            if (at.count == 0)
                continue;
            for (std::size_t i = 0; i < sector.corners.size(); ++i)
            {
                const SectorCorner& corner = sector.corners[i];
                if (stresses.fibreCount[corner.shell] <= fibre)
                    continue;
                ElementSums& element = sums[corner.shell];
                element.squares[fibre] += differences[i] * differences[i];
                element.stressSquares[fibre] += at.meanVonMises * at.meanVonMises;
                element.largest[fibre] = std::max(element.largest[fibre], at.meanVonMises);
                element.distances[fibre] += stresses.fibreDistances[placeOf(corner)][fibre];
            }
            const elements::ResultPlace place{sector.gridId, static_cast<std::int32_t>(fibre + 1)};
            const auto elementCount = static_cast<double>(at.count);
            if (chosen.stress.takes(sector.gridId))
            {
                const std::array<double, 2> principal =
                    principalValuesInPlane(at.mean, normal, m_places[placeOf(sector.corners.front())].x);
                const std::array<double, 12> values{sectorId,   elementCount, at.distance,  at.mean[0],
                                                    at.mean[1], at.mean[2],   at.mean[3],   at.mean[4],
                                                    at.mean[5], principal[0], principal[1], at.meanVonMises};
                blocks.stress.append(stressRow++, sector.gridId, place, values);
            }
            if (chosen.discontinuity.takes(sector.gridId))
            {
                const double rootMeanSquare = std::sqrt(at.vonMisesSquares * at.share());
                std::array<double, 11> values{sectorId, elementCount, at.distance};
                for (std::size_t k = 0; k < COMPONENTS; ++k)
                    values[3 + k] = std::sqrt(at.squares[k] * at.share());
                values[9] = rootMeanSquare;
                values[10] = discontinuityRatio(rootMeanSquare, at.largest);
                blocks.discontinuity.append(discontinuityRow++, sector.gridId, place, values);
            }
        }
    }
    if (chosen.elementDiscontinuity.isRequested)
        appendElementRows(stresses, sums, chosen.elementDiscontinuity, volumes, blocks);
    return blocks;
}

} // namespace oos::output
