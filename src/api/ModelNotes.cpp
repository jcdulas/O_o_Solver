#include "ModelNotes.hpp"

#include "SolidNotes.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/elements/core/ElementRegistry.hpp"
#include "oos/input/tables/NestedListView.hpp"
#include "oos/input/tables/PiercingFootprint.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <string_view>
#include <utility>

namespace oos::api
{

namespace
{

// A quadrilateral is named when the two triangles that a diagonal cuts it into make more than this angle. The elements
// take a warp (the classic ones by the directors of their corners, the mixed ones by the surface they read), and a
// regular mesh of a curved surface stays within a few degrees: beyond this the four grid points are no surface.
constexpr double WARP_NOTICE_IN_DEGREES = 30.0;

// The share by which a section may pass a bound that a shape reaches (a disc reaches both): the digits of its card.
constexpr double SECTION_BOUND_TOLERANCE = 0.01;

// The mass added to a bar per length is of the order of that of its material: a share below this, or above its inverse,
// is a value of another kind.
constexpr double LEAST_MASS_RATIO = 1.0e-6;

// I / A² of a section: 1/4π for a disc, r / 4πt for a thin tube of radius r and thickness t, some hundreds for the
// thinnest shells taken as beams. Beyond this, the tube would have a radius of a hundred thousand thicknesses.
constexpr double LARGEST_SPREAD = 1.0e4;

// The largest Poisson's ratio of an isotropic solid (an incompressible one).
constexpr double LARGEST_POISSON_RATIO = 0.5;

using Corners = std::array<std::int32_t, 4>; // node table rows, −1 for the fourth corner of a triangle

std::size_t cornerCountOf(std::string_view card)
{
    return card.find("Quad") != std::string_view::npos ? 4 : 3;
}

base::Diagnostic noteOf(base::Severity severity, std::string code, std::string card, std::int32_t id,
                        std::initializer_list<std::string_view> message)
{
    base::Diagnostic note;
    note.severity = severity;
    note.code = std::move(code);
    note.card = std::move(card);
    note.id = id;
    note.message = base::concatenate(message);
    return note;
}

// The angle between the planes of the triangles (a, b, c) and (a, c, d), in degrees; 0 when one has no plane.
double foldAlong(const base::Vec3& a, const base::Vec3& b, const base::Vec3& c, const base::Vec3& d)
{
    const base::Vec3 first = base::cross(b - a, c - a);
    const base::Vec3 second = base::cross(c - a, d - a);
    const double lengths = base::norm(first) * base::norm(second);
    if (!(lengths > 0.0))
        return 0.0;
    return std::acos(std::clamp(base::dot(first, second) / lengths, -1.0, 1.0)) * 180.0 / std::numbers::pi;
}

struct ShellCensus
{
    std::size_t warpedCount = 0;
    std::string warpedCard;
    std::int32_t warpedId = 0;
    double largestWarp = 0.0;
    // Per shell: its corners in increasing order, its ID and its card.
    struct Shell
    {
        Corners corners{};
        std::int32_t id = 0;
        std::uint8_t card = 0;
    };
    std::vector<Shell> shells; // bounded by the shells of the model
};

ShellCensus censusOf(const input::ModelSnapshot& snapshot)
{
    ShellCensus census;
    const base::FixedListView<double> positions = snapshot.nodes().positionsInBasic();
    const auto positionOf = [&](std::int32_t row)
    {
        const std::span<const double> x = positions[row];
        return base::Vec3{x[0], x[1], x[2]};
    };
    for (std::size_t k = 0; k < input::PIERCED_SHELL_CARDS.size(); ++k)
    {
        const std::string_view card = input::PIERCED_SHELL_CARDS[k];
        const input::ElementBatch* batch = snapshot.findElementBatch(card);
        if (batch == nullptr || !batch->hasNodeRows())
            continue;
        const input::ConnectivityView nodes = batch->nodeRows();
        const std::span<const std::int32_t> ids = batch->ids();
        const std::size_t count = cornerCountOf(card);
        for (std::int64_t row = 0; row < batch->rowCount(); ++row)
        {
            const std::span<const std::int32_t> grids = nodes[row];
            if (grids.size() < count ||
                std::any_of(grids.begin(), grids.begin() + static_cast<std::ptrdiff_t>(count),
                            [&](std::int32_t grid) { return grid < 0 || grid >= snapshot.nodes().rowCount(); }))
                continue;
            ShellCensus::Shell shell;
            shell.corners.fill(-1);
            std::copy_n(grids.begin(), count, shell.corners.begin());
            shell.id = ids[static_cast<std::size_t>(row)];
            shell.card = static_cast<std::uint8_t>(k);
            if (count == 4)
            {
                const std::array<base::Vec3, 4> x{positionOf(grids[0]), positionOf(grids[1]), positionOf(grids[2]),
                                                  positionOf(grids[3])};
                const double warp = std::max(foldAlong(x[0], x[1], x[2], x[3]), foldAlong(x[1], x[2], x[3], x[0]));
                if (warp > WARP_NOTICE_IN_DEGREES)
                {
                    ++census.warpedCount;
                    if (warp > census.largestWarp)
                    {
                        census.largestWarp = warp;
                        census.warpedCard = std::string(card);
                        census.warpedId = shell.id;
                    }
                }
            }
            std::sort(shell.corners.begin(), shell.corners.end());
            census.shells.push_back(shell);
        }
    }
    return census;
}

void addWarpNote(const ShellCensus& census, std::vector<base::Diagnostic>& diagnostics)
{
    if (census.warpedCount == 0)
        return;
    diagnostics.push_back(noteOf(
        base::Severity::Warning, "shell-warped", census.warpedCard, census.warpedId,
        {std::to_string(census.warpedCount),
         " quadrilateral shells have corners far from a plane (the two triangles "
         "of a diagonal turn by more than ",
         base::formatReal(WARP_NOTICE_IN_DEGREES), " degrees; the most warped: ", census.warpedCard, " ",
         std::to_string(census.warpedId), ", ", base::formatReal(census.largestWarp),
         " degrees): no surface of one element follows them, and the results there are those of another shape; check "
         "the order and the position of the grid points, refine the mesh, or use triangles"}));
}

void addCoincidentNote(ShellCensus& census, std::vector<base::Diagnostic>& diagnostics)
{
    std::sort(census.shells.begin(), census.shells.end(), [](const auto& a, const auto& b)
              { return a.corners != b.corners ? a.corners < b.corners : a.id < b.id; });
    std::size_t count = 0;
    const ShellCensus::Shell* first = nullptr;
    const ShellCensus::Shell* other = nullptr;
    for (std::size_t i = 1; i < census.shells.size(); ++i)
    {
        if (census.shells[i].corners != census.shells[i - 1].corners)
            continue;
        ++count;
        if (other == nullptr || census.shells[i].id < other->id)
        {
            first = &census.shells[i - 1];
            other = &census.shells[i];
        }
    }
    if (count == 0)
        return;
    const std::string card(input::PIERCED_SHELL_CARDS[other->card]);
    diagnostics.push_back(noteOf(
        base::Severity::Information, "shells-coincident", card, other->id,
        {std::to_string(count), " shells have the corner grid points of another one (the first: ", card, " ",
         std::to_string(other->id), ", on those of ", std::string(input::PIERCED_SHELL_CARDS[first->card]), " ",
         std::to_string(first->id), "): ", elements::CLASSIC_FORMULATION,
         " adds their stiffnesses and their masses, as two layers joined at the grid points; nothing to do if that is "
         "meant, otherwise remove the duplicates"}));
}

// The materials the shells take for their membrane and their bending, directly or through a ply.
std::set<std::int32_t> shellMaterialsOf(const input::ModelSnapshot& snapshot)
{
    std::set<std::int32_t> ids; // bounded by the materials
    const auto take = [&](const base::ContractReader& reader, const char* column)
    {
        if (!reader.hasColumn(column))
            return;
        for (const std::int32_t id : reader.values<std::int32_t>(column, base::NullPolicy::Allow))
            if (id > 0)
                ids.insert(id);
    };
    if (const input::CardTable* shells = snapshot.findPropertyTable("ShellProp"))
    {
        take(shells->reader(), "membraneMatId");
        take(shells->reader(), "bendingMatId");
    }
    if (snapshot.hasTable(input::TableRole::LaminatePlies))
        take(snapshot.laminatePlies(), "matId");
    return ids;
}

void addPoissonNote(const input::ModelSnapshot& snapshot, std::vector<base::Diagnostic>& diagnostics)
{
    if (!snapshot.hasTable(input::TableRole::Materials))
        return;
    const std::set<std::int32_t> used = shellMaterialsOf(snapshot);
    if (used.empty())
        return;
    const input::MaterialTable& materials = snapshot.materials();
    const std::span<const std::int32_t> ids = materials.ids();
    const std::span<const double> ratios = materials.reader().values<double>("nu", base::NullPolicy::Allow);
    const base::ValidityView isGiven = materials.reader().validity("nu");
    std::size_t count = 0;
    std::size_t first = 0;
    for (std::size_t row = 0; row < ids.size(); ++row)
    {
        const auto at = static_cast<std::int64_t>(row);
        if (materials.types()[at] != "IsoMat" || !isGiven.isValid(at) || !(ratios[row] > LARGEST_POISSON_RATIO) ||
            used.count(ids[row]) == 0)
            continue;
        if (count++ == 0)
            first = row;
    }
    if (count == 0)
        return;
    diagnostics.push_back(
        noteOf(base::Severity::Warning, "poisson-ratio-above-half", "IsoMat", ids[first],
               {std::to_string(count),
                " isotropic materials of shells have a Poisson's ratio above 0.5 (the first: "
                "IsoMat ",
                std::to_string(ids[first]), ", ", base::formatReal(ratios[first]),
                "): no isotropic solid has one, though a plane stress can be computed with it; correct poissonRatio, "
                "or the two moduli it comes from when it is blank (E/2G - 1)"}));
}

// The section of a bar or a beam at one station, as its property gives it, and the mass per length of its material
// (0 when it has none).
struct GivenSection
{
    double area = 0.0;
    double inertia1 = 0.0;
    double inertia2 = 0.0;
    double product = 0.0;
    double torsion = 0.0;
    double addedMass = 0.0;
    double ownMass = 0.0;
};

// What is wrong, or strange, with a section, for a message.
struct SectionRemark
{
    std::string reason;
    base::Severity severity = base::Severity::Information;
};

// Two bounds hold for the homogeneous sections of any shape, hollow ones included, with I1, I2 and I12 the moments of
// area about the centroid:
// - J ≤ 4 (I1 I2 − I12²) / (I1 + I2) ≤ I1 + I2. The torsion constant of Saint-Venant's theory is the least value of
//   ∫ (∂φ/∂x − y)² + (∂φ/∂y + x)² dA over the warping functions φ (the principle of Dirichlet; Timoshenko and Goodier,
//   Theory of Elasticity, chapter on torsion). Without warping (φ = 0) it is at most I1 + I2. In the principal axes
//   φ = c x y gives (1 − c)² Ix + (1 + c)² Iy, least at 4 Ix Iy / (Ix + Iy), and Ix Iy and Ix + Iy are the determinant
//   and the trace of the moments in any axes. A thin strip, a thin box and an ellipse reach it.
// - A² / 2π ≤ I1 + I2: of all the shapes of an area, the disc has the least polar moment, πR⁴/2 = A²/2π.
// A section without inertia is that of a rod, and says nothing. The polar moment is often given as the torsion constant
// of a section that is not round, and a large area to a bar that does not stretch: beyond the second and third bounds
// is an information, beyond the first a warning.
std::optional<SectionRemark> beyondBounds(const GivenSection& section)
{
    const double polar = section.inertia1 + section.inertia2;
    const double margin = 1.0 + SECTION_BOUND_TOLERANCE;
    if (section.torsion > polar * margin)
        return SectionRemark{
            base::concatenate({"a torsionConstant of ", base::formatReal(section.torsion),
                               " above the sum of its two bending inertias, ", base::formatReal(polar)}),
            base::Severity::Warning};
    const double warped = 4.0 * (section.inertia1 * section.inertia2 - section.product * section.product) / polar;
    if (section.torsion > warped * margin)
        return SectionRemark{base::concatenate({"a torsionConstant of ", base::formatReal(section.torsion),
                                                " above 4 (I1 I2 - I12^2) / (I1 + I2), ", base::formatReal(warped),
                                                ", the largest one of a section with its bending inertias"}),
                             base::Severity::Information};
    const double least = section.area * section.area / (2.0 * std::numbers::pi);
    if (least > polar * margin)
        return SectionRemark{base::concatenate({"two bending inertias whose sum, ", base::formatReal(polar),
                                                ", is below the least one of a section of area ",
                                                base::formatReal(section.area), ", ", base::formatReal(least)}),
                             base::Severity::Information};
    return std::nullopt;
}

// A section that a shape may have, with values that hardly go together: the trace of values written one field early or
// late. Each test is a ratio, whatever the units.
std::optional<SectionRemark> unlikelyValues(const GivenSection& section)
{
    if (section.addedMass != 0.0 && section.ownMass > 0.0)
    {
        const double ratio = std::fabs(section.addedMass) / section.ownMass;
        if (ratio < LEAST_MASS_RATIO || ratio > 1.0 / LEAST_MASS_RATIO)
            return SectionRemark{
                base::concatenate({"a nonStructMass of ", base::formatReal(section.addedMass), " per length, against ",
                                   base::formatReal(section.ownMass), " for its material"}),
                base::Severity::Warning};
    }
    if (section.torsion == 0.0 && section.product != 0.0)
        return SectionRemark{base::concatenate({"a productInertia12 of ", base::formatReal(section.product),
                                                " and no torsionConstant (no stiffness in torsion)"}),
                             base::Severity::Warning};
    const double spread = std::max(section.inertia1, section.inertia2) / (section.area * section.area);
    if (section.area > 0.0 && spread > LARGEST_SPREAD)
        return SectionRemark{
            base::concatenate({"an area of ", base::formatReal(section.area), " for a bending inertia of ",
                               base::formatReal(std::max(section.inertia1, section.inertia2)), ", ",
                               base::formatReal(spread), " times the square of the area"}),
            base::Severity::Information};
    return std::nullopt;
}

// The remarks of one kind: how many sections have one, and the first of the gravest.
struct RemarkCensus
{
    std::size_t count = 0;
    std::string card;
    std::int32_t id = 0;
    SectionRemark remark;

    void take(std::string_view cardName, std::int32_t propertyId, std::optional<SectionRemark> found)
    {
        if (!found ||
            (count++ > 0 && (remark.severity == base::Severity::Warning || found->severity != base::Severity::Warning)))
            return;
        card = cardName;
        id = propertyId;
        remark = std::move(*found);
    }
};

// The density of each material (0 without one).
std::map<std::int32_t, double> densitiesOf(const input::ModelSnapshot& snapshot)
{
    std::map<std::int32_t, double> densities;
    if (!snapshot.hasTable(input::TableRole::Materials))
        return densities;
    const base::ContractReader& reader = snapshot.materials().reader();
    const std::span<const std::int32_t> ids = reader.values<std::int32_t>("matId");
    const std::span<const double> density = reader.values<double>("density", base::NullPolicy::Allow);
    for (std::size_t row = 0; row < ids.size(); ++row)
        densities.emplace(ids[row], std::isfinite(density[row]) ? density[row] : 0.0);
    return densities;
}

void addSectionNote(const input::ModelSnapshot& snapshot, std::vector<base::Diagnostic>& diagnostics)
{
    RemarkCensus impossible;
    RemarkCensus unlikely;
    const std::map<std::int32_t, double> densities = densitiesOf(snapshot);
    const auto take = [&](const char* card, std::int32_t id, std::int32_t material, GivenSection section)
    {
        if (!(section.inertia1 > 0.0) || !(section.inertia2 > 0.0))
            return;
        const auto density = densities.find(material);
        section.ownMass = density != densities.end() ? density->second * section.area : 0.0;
        impossible.take(card, id, beyondBounds(section));
        unlikely.take(card, id, unlikelyValues(section));
    };
    const auto given = [](double value) { return std::isfinite(value) ? value : 0.0; }; // a blank field
    if (const input::CardTable* bars = snapshot.findPropertyTable("BarProp"))
    {
        const base::ContractReader& reader = bars->reader();
        const auto column = [&](const char* name) { return reader.values<double>(name, base::NullPolicy::Allow); };
        const std::array<std::span<const double>, 6> columns{column("area"),
                                                             column("bendingInertia1"),
                                                             column("bendingInertia2"),
                                                             column("productInertia12"),
                                                             column("torsionConstant"),
                                                             column("nonStructMass")};
        const std::span<const std::int32_t> materials = reader.values<std::int32_t>("matId", base::NullPolicy::Allow);
        const std::span<const std::int32_t> ids = bars->ids();
        for (std::size_t row = 0; row < ids.size(); ++row)
            take("BarProp", ids[row], materials[row],
                 {given(columns[0][row]), given(columns[1][row]), given(columns[2][row]), given(columns[3][row]),
                  given(columns[4][row]), given(columns[5][row])});
    }
    if (const input::CardTable* beams = snapshot.findPropertyTable("BeamProp"))
    {
        // A, I1, I2, I12, J, NSM of each station; the first one, at end A.
        const input::NestedListView stations(beams->reader(), "stationSection");
        const std::span<const std::int32_t> materials =
            beams->reader().values<std::int32_t>("matId", base::NullPolicy::Allow);
        const std::span<const std::int32_t> ids = beams->ids();
        for (std::size_t row = 0; row < ids.size(); ++row)
        {
            const auto at = static_cast<std::int64_t>(row);
            if (stations.itemCount(at) == 0)
                continue;
            const std::span<const double> section = stations.item(at, 0);
            take("BeamProp", ids[row], materials[row],
                 {given(section[0]), given(section[1]), given(section[2]), given(section[3]), given(section[4]),
                  given(section[5])});
        }
    }
    constexpr std::string_view FIELD_ORDER =
        "; check that each value is in its field (area, bendingInertia1, bendingInertia2, then torsionConstant and "
        "nonStructMass for a BarProp; productInertia12, torsionConstant and nonStructMass for a BeamProp); nothing to "
        "do for an equivalent section given on purpose";
    const auto report = [&](const RemarkCensus& census, const char* code, std::string_view what)
    {
        if (census.count > 0)
            diagnostics.push_back(noteOf(census.remark.severity, code, census.card, census.id,
                                         {std::to_string(census.count), " properties of bars or beams have ", what,
                                          " (one of them: ", census.card, " ", std::to_string(census.id), ", with ",
                                          census.remark.reason, ")", FIELD_ORDER}));
    };
    report(impossible, "section-beyond-bounds", "a section that no shape has");
    report(unlikely, "section-values-unlikely", "values that hardly go together in one section");
}

} // namespace

void addModelNotes(const input::ModelSnapshot& snapshot, std::vector<base::Diagnostic>& diagnostics)
{
    ShellCensus census = censusOf(snapshot);
    addWarpNote(census, diagnostics);
    const bool isMixedHybrid = elements::ElementRegistry::forModel(snapshot).isMixedHybrid();
    if (!isMixedHybrid)
        addCoincidentNote(census, diagnostics);
    addSolidNotes(snapshot, isMixedHybrid, diagnostics);
    addPoissonNote(snapshot, diagnostics);
    addSectionNote(snapshot, diagnostics);
}

} // namespace oos::api
