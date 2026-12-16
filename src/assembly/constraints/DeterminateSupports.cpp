#include "oos/assembly/constraints/DeterminateSupports.hpp"

#include "oos/assembly/dofs/EntityForceCarry.hpp"
#include "oos/base/math/Mat3.hpp"
#include "oos/elements/core/ModelBodies.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <optional>

namespace oos::assembly
{

namespace
{

constexpr std::size_t MOTIONS = 6;
// The leverage of an independent row is 1 to the round-off of the coordinates; that of a row that others can replace
// is below 1 by the square of the ratio of the arms.
constexpr double INDEPENDENT_LEVERAGE = 1.0 - 1.0e-8;
// The held components see a rigid motion when the pivot of its column exceeds this share of the largest diagonal.
constexpr double RANK_TOLERANCE = 1.0e-10;

using Row = std::array<double, MOTIONS>;
using Square = std::array<Row, MOTIONS>;

// One held component of a body and its row: its value in the six rigid motions about the centre of the supports, the
// rotations scaled by the size of the supports.
struct HeldRow
{
    elements::HeldGridComponent component;
    Row row{};
};

// The inverse of the symmetric matrix `g` (Gauss-Jordan with partial pivoting), or nothing when it is singular.
std::optional<Square> inverseOf(Square g)
{
    double largest = 0.0;
    for (std::size_t i = 0; i < MOTIONS; ++i)
        largest = std::max(largest, g[i][i]);
    Square inverse{};
    for (std::size_t i = 0; i < MOTIONS; ++i)
        inverse[i][i] = 1.0;
    for (std::size_t k = 0; k < MOTIONS; ++k)
    {
        std::size_t pivot = k;
        for (std::size_t i = k + 1; i < MOTIONS; ++i)
            if (std::fabs(g[i][k]) > std::fabs(g[pivot][k]))
                pivot = i;
        if (std::fabs(g[pivot][k]) <= RANK_TOLERANCE * largest)
            return std::nullopt;
        std::swap(g[k], g[pivot]);
        std::swap(inverse[k], inverse[pivot]);
        const double scale = 1.0 / g[k][k];
        for (std::size_t j = 0; j < MOTIONS; ++j)
        {
            g[k][j] *= scale;
            inverse[k][j] *= scale;
        }
        for (std::size_t i = 0; i < MOTIONS; ++i)
        {
            const double factor = g[i][k];
            if (i == k || factor == 0.0)
                continue;
            for (std::size_t j = 0; j < MOTIONS; ++j)
            {
                g[i][j] -= factor * g[k][j];
                inverse[i][j] -= factor * inverse[k][j];
            }
        }
    }
    return inverse;
}

// The axis of component s (0 to 2) of the displacement system of a grid point, in the basic system.
base::Vec3 axisOf(const DofMap& dofMap, std::int32_t gridRow, std::size_t s)
{
    const base::Mat3 frame = dofMap.cdToBasic(gridRow);
    return {frame(0, s), frame(1, s), frame(2, s)};
}

} // namespace

DeterminateSupports::DeterminateSupports(std::span<const elements::HeldGridComponent> held, const DofMap& dofMap,
                                         const elements::FormulationModel& model)
{
    const elements::ModelBodies* bodies = held.empty() ? nullptr : model.bodies();
    if (bodies == nullptr)
        return;
    const std::span<const std::int32_t> bodyOfGrid = bodies->bodyOfGrid();
    std::map<std::int32_t, std::vector<HeldRow>> rowsOfBody; // bounded by the held components
    for (const elements::HeldGridComponent& component : held)
    {
        const std::int32_t body = bodyOfGrid[static_cast<std::size_t>(component.gridRow)];
        if (body != elements::ModelBodies::NO_BODY && bodies->isClosed(body))
            rowsOfBody[body].push_back({component, {}});
    }

    struct Found
    {
        base::DofIndex dof = 0;
        std::int32_t body = 0;
        elements::FormulationModel::PointSupport support;
        base::Vec3 translation{};
        base::Vec3 rotation{};
    };
    std::vector<Found> found; // at most six per body
    for (auto& [body, rows] : rowsOfBody)
    {
        if (rows.size() < MOTIONS)
            continue;
        base::Vec3 centre{};
        for (const HeldRow& row : rows)
            centre = centre + dofMap.positionInBasic(row.component.gridRow);
        centre = centre * (1.0 / static_cast<double>(rows.size()));
        double size = 0.0;
        for (const HeldRow& row : rows)
            size = std::max(size, base::norm(dofMap.positionInBasic(row.component.gridRow) - centre));
        const double scale = size > 0.0 ? 1.0 / size : 1.0;
        Square normal{};
        for (HeldRow& row : rows)
        {
            const bool isRotation = row.component.component > 3;
            const base::Vec3 axis =
                axisOf(dofMap, row.component.gridRow, static_cast<std::size_t>((row.component.component - 1) % 3));
            // u·d = (t + ω × r)·d = t·d + ω·(r × d); θ·d = ω·d. The rotations are ω/scale; a row of a rotation is
            // taken times the size, which does not change which rows are independent.
            const base::Vec3 arm =
                isRotation ? axis : base::cross(dofMap.positionInBasic(row.component.gridRow) - centre, axis) * scale;
            for (std::size_t c = 0; c < 3; ++c)
            {
                row.row[c] = isRotation ? 0.0 : axis[c];
                row.row[3 + c] = arm[c];
            }
            for (std::size_t i = 0; i < MOTIONS; ++i)
                for (std::size_t j = 0; j < MOTIONS; ++j)
                    normal[i][j] += row.row[i] * row.row[j];
        }
        const std::optional<Square> inverse = inverseOf(normal);
        if (!inverse)
            continue; // a motion of the body that no support holds
        for (const HeldRow& row : rows)
        {
            if (row.component.component > 3)
                continue;
            Row motion{}; // G⁻¹·R_hᵀ
            double leverage = 0.0;
            for (std::size_t i = 0; i < MOTIONS; ++i)
            {
                for (std::size_t j = 0; j < MOTIONS; ++j)
                    motion[i] += (*inverse)[i][j] * row.row[j];
                leverage += row.row[i] * motion[i];
            }
            if (leverage < INDEPENDENT_LEVERAGE)
                continue;
            const base::Vec3 rotation = base::Vec3{motion[3], motion[4], motion[5]} * scale;
            // About the origin: t + ω × (x − centre).
            const base::Vec3 translation = base::Vec3{motion[0], motion[1], motion[2]} - base::cross(rotation, centre);
            found.push_back({dofMap.gridDof(row.component.gridRow, row.component.component),
                             body,
                             {row.component.gridRow, row.component.component},
                             translation,
                             rotation});
        }
    }
    if (found.empty())
        return;
    std::sort(found.begin(), found.end(), [](const Found& a, const Found& b) { return a.dof < b.dof; });
    std::vector<elements::FormulationModel::PointSupport> supports;
    for (const Found& support : found)
    {
        m_dofs.push_back(support.dof);
        supports.push_back(support.support);
    }
    const std::vector<std::vector<elements::FormulationRelationTerm>> loads = model.spreadReactions(supports);
    for (std::size_t i = 0; i < found.size(); ++i)
    {
        if (loads[i].empty())
            continue;
        SpreadReaction spread{found[i].dof, found[i].body, found[i].translation, found[i].rotation, {}};
        for (const elements::FormulationRelationTerm& term : loads[i])
            if (term.coefficient != 0.0)
                spread.loads.push_back({dofMap.dofOf(term.dof), term.coefficient});
        m_spread.push_back(std::move(spread));
    }
    if (!m_spread.empty())
        m_bodyOfGrid.assign(bodyOfGrid.begin(), bodyOfGrid.end());
}

bool DeterminateSupports::contains(base::DofIndex dof) const noexcept
{
    return std::binary_search(m_dofs.begin(), m_dofs.end(), dof);
}

std::vector<std::pair<base::DofIndex, double>> DeterminateSupports::reactionLoads(std::span<const double> loadsG,
                                                                                  std::span<const double> pointLoadsG,
                                                                                  const DofMap& dofMap) const
{
    std::vector<std::pair<base::DofIndex, double>> out;
    if (m_spread.empty())
        return out;
    // The forces on the unknowns of the formulation have the work of those carried to the grid points in a rigid
    // motion (EntityForceCarry).
    std::vector<double> forces(loadsG.begin(), loadsG.end());
    const EntityForceCarry carry(dofMap);
    if (carry.hasEntities())
        carry.carry(std::span<double>(forces));
    std::vector<double> work(m_spread.size(), 0.0); // m_hᵀ·P
    for (std::int32_t grid = 0; grid < dofMap.gridCount(); ++grid)
    {
        const std::int32_t body = m_bodyOfGrid[static_cast<std::size_t>(grid)];
        const auto first = static_cast<std::size_t>(dofMap.gridDof(grid, 1));
        const std::span<const double> own(forces.data() + first, MOTIONS);
        if (body == elements::ModelBodies::NO_BODY ||
            std::all_of(own.begin(), own.end(), [](double value) { return value == 0.0; }))
            continue;
        const base::Mat3 frame = dofMap.cdToBasic(grid);
        const base::Vec3 force = frame * base::Vec3{own[0], own[1], own[2]};
        const base::Vec3 moment = frame * base::Vec3{own[3], own[4], own[5]};
        const base::Vec3 x = dofMap.positionInBasic(grid);
        for (std::size_t i = 0; i < m_spread.size(); ++i)
            if (m_spread[i].body == body)
                work[i] += base::dot(m_spread[i].translation + base::cross(m_spread[i].rotation, x), force) +
                           base::dot(m_spread[i].rotation, moment);
    }
    for (std::size_t i = 0; i < m_spread.size(); ++i)
    {
        const SpreadReaction& spread = m_spread[i];
        // Without the force at the held component itself, which m_h moves by 1.
        const double direct = pointLoadsG.empty() ? 0.0 : pointLoadsG[static_cast<std::size_t>(spread.dof)];
        const double reaction = direct - work[i];
        if (reaction == 0.0)
            continue;
        out.emplace_back(spread.dof, -reaction);
        for (const ConstraintTerm& term : spread.loads)
            out.emplace_back(term.dof, reaction * term.coefficient);
    }
    return out;
}

} // namespace oos::assembly
