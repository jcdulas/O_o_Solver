#include "GlueShells.hpp"

#include "oos/elements/core/ElementBatchView.hpp"
#include "oos/elements/shells/ShellSection.hpp"
#include "oos/input/tables/ConnectivityView.hpp"
#include "oos/input/tables/ElementBatch.hpp"
#include "oos/input/tables/PiercingFootprint.hpp"

#include <algorithm>
#include <cmath>
#include <string_view>

namespace oos::assembly
{

namespace
{

// The offset of a shell under this share of its thickness is the rounding of the sum of its plies: a laminate centred
// on its grid points is glued as one that has no offset.
constexpr double ROUNDED_OFFSET_SHARE = 1.0e-12;

// Fills ShellSkins::offsetByGrid from the skins of the elements.
void averageOffsetsByGrid(const input::ModelSnapshot& snapshot, const DofMap& dofMap, ShellSkins& skins)
{
    const auto gridCount = static_cast<std::size_t>(dofMap.gridCount());
    skins.offsetByGrid.assign(gridCount, base::Vec3{});
    std::vector<double> areas(gridCount, 0.0);
    for (const std::string_view card : input::PIERCED_SHELL_CARDS)
    {
        const input::ElementBatch* batch = snapshot.findElementBatch(card);
        if (batch == nullptr || !batch->hasNodeRows())
            continue;
        const input::ConnectivityView nodeRows = batch->nodeRows();
        for (std::int64_t row = 0; row < batch->rowCount(); ++row)
        {
            const std::span<const std::int32_t> nodes = nodeRows[row];
            const std::size_t corners = nodes.size() == 3 || nodes.size() == 6 ? 3 : 4;
            const auto isAbsent = [&](std::int32_t node)
            { return node < 0 || static_cast<std::size_t>(node) >= gridCount; };
            if (nodes.size() < corners || std::any_of(nodes.begin(), nodes.begin() + corners, isAbsent))
                continue;
            const auto position = [&](std::size_t corner) { return dofMap.positionInBasic(nodes[corner]); };
            // The normal times the area: half the product of two sides of a triangle, of the diagonals of a
            // quadrilateral.
            const base::Vec3 normalByArea =
                corners == 3 ? 0.5 * base::cross(position(1) - position(0), position(2) - position(0))
                             : 0.5 * base::cross(position(2) - position(0), position(3) - position(1));
            const double area = base::norm(normalByArea);
            const double offset = skins.ofElement(batch->ids()[static_cast<std::size_t>(row)]).offset;
            for (const std::int32_t node : nodes)
            {
                if (isAbsent(node))
                    continue; // a mid-side point left out
                skins.offsetByGrid[static_cast<std::size_t>(node)] =
                    skins.offsetByGrid[static_cast<std::size_t>(node)] + offset * normalByArea;
                areas[static_cast<std::size_t>(node)] += area;
            }
        }
    }
    for (std::size_t g = 0; g < gridCount; ++g)
        if (areas[g] > 0.0)
        {
            skins.offsetByGrid[g] = skins.offsetByGrid[g] / areas[g];
            skins.largestOffset = std::max(skins.largestOffset, base::norm(skins.offsetByGrid[g]));
        }
}

} // namespace

ShellSkins shellSkinsOf(const elements::SnapshotIndex& index, const DofMap& dofMap)
{
    const input::ModelSnapshot& snapshot = index.snapshot();
    ShellSkins result;
    const auto gridCount = static_cast<std::size_t>(dofMap.gridCount());
    result.halfThicknessByGrid.assign(gridCount, 0.0);
    bool hasOffset = false;
    for (const std::string_view card : input::PIERCED_SHELL_CARDS)
    {
        const input::ElementBatch* batch = snapshot.findElementBatch(card);
        if (batch == nullptr)
            continue;
        const elements::ElementBatchView view(*batch, index);
        const elements::ShellSectionColumns columns(view);
        const base::ContractReader& reader = view.columns();
        const bool hasCorners = reader.hasColumn("cornerThickness") && reader.hasColumn("thicknessFlag");
        const std::span<const std::int32_t> flags =
            hasCorners ? reader.values<std::int32_t>("thicknessFlag") : std::span<const std::int32_t>();
        const base::FixedListView<double> corners =
            hasCorners ? reader.fixedLists<double>("cornerThickness") : base::FixedListView<double>();
        const std::span<const double> offsets = reader.values<double>("offset", base::NullPolicy::Allow);
        const base::ValidityView isOffsetGiven = reader.validity("offset");
        const std::span<const std::int32_t> ids = batch->ids();
        const bool hasNodeRows = batch->hasNodeRows();
        const input::ConnectivityView nodeRows = hasNodeRows ? batch->nodeRows() : input::ConnectivityView();
        for (std::int64_t row = 0; row < batch->rowCount(); ++row)
        {
            const elements::Resolution<elements::ShellSection> section =
                elements::resolveShellSection(view, columns, row);
            if (!section || !section.required().hasThickness)
                continue;
            const double nominal = section.required().thickness;
            double thickness = nominal;
            if (hasCorners && section.required().laminate == nullptr)
            {
                const std::int32_t flag = flags[static_cast<std::size_t>(row)];
                double sum = 0.0;
                std::size_t count = 0;
                for (const double corner : corners[row])
                {
                    sum += corner < 0.0 ? nominal : (flag == 1 ? corner * nominal : corner);
                    ++count;
                }
                if (count > 0)
                    thickness = sum / static_cast<double>(count);
            }
            if (!(thickness > 0.0))
                continue;
            const double half = 0.5 * thickness;
            const double elementOffset = isOffsetGiven.isValid(row) ? offsets[static_cast<std::size_t>(row)] : 0.0;
            const double sum = elementOffset + section.required().middleOffset();
            const double offset = std::fabs(sum) > ROUNDED_OFFSET_SHARE * thickness ? sum : 0.0;
            hasOffset = hasOffset || offset != 0.0;
            result.byElement.push_back({ids[static_cast<std::size_t>(row)], half, offset});
            if (!hasNodeRows)
                continue;
            for (const std::int32_t gridRow : nodeRows[row])
                if (gridRow >= 0 && static_cast<std::size_t>(gridRow) < gridCount)
                {
                    double& atGrid = result.halfThicknessByGrid[static_cast<std::size_t>(gridRow)];
                    atGrid = std::max(atGrid, half);
                    result.largestHalfThickness = std::max(result.largestHalfThickness, atGrid);
                }
        }
    }
    std::sort(result.byElement.begin(), result.byElement.end(),
              [](const ShellSkin& a, const ShellSkin& b) { return a.elementId < b.elementId; });
    if (hasOffset)
        averageOffsetsByGrid(snapshot, dofMap, result);
    return result;
}

double searchRadiusOf(std::span<const GlueFace> faces, const GlueTolerances& tolerances, const ShellSkins& skins)
{
    double faceReach = 0.0;
    for (const GlueFace& face : faces)
        faceReach = std::max(faceReach, face.halfThickness + std::fabs(face.offset));
    return tolerances.position + tolerances.inPlane + faceReach + skins.reach();
}

elements::FormulationModel::FaceRotation rotationToRead(bool isOfShell, const GlueFace& face, base::Vec3 offset)
{
    using Rotation = elements::FormulationModel::FaceRotation;
    const bool isOnSolid = face.halfThickness == 0.0;
    return isOfShell && (isOnSolid || base::norm(offset) > 0.0) ? Rotation::OfShellsAndSurface : Rotation::OfShellsOnly;
}

base::Vec3 ownArmOf(const elements::FormulationModel::PointMotion& motion, base::Vec3 position, base::Vec3 offset,
                    double tolerance)
{
    if (!motion.surface)
        return {};
    const base::Vec3 arm = motion.point ? (-1.0) * offset : position - motion.surface->point;
    return base::norm(arm) > tolerance ? arm : base::Vec3{};
}

} // namespace oos::assembly
