#pragma once

#include "oos/base/math/Vec3.hpp"
#include "oos/elements/core/SnapshotIndex.hpp"
#include "oos/elements/shells/PlateConstitutive.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace oos::elements
{

// What the ShellQuad4, ShellTria3, ShellQuad8 and ShellTria6 of a model share: the normal of each grid point, and the
// drilling factor.
//
// The normals. Each element has a normal at each of its grid points: that of its bilinear surface there for a
// ShellQuad4, its own for a ShellTria3, that of its quadratic surface there for a ShellQuad8 or a ShellTria6 (the
// normal of the plane of its corners when the element is flat). On a curved surface the elements that meet at a grid
// point have normals that differ by the angle of their facets (by the interpolation error of their surfaces for the
// quadratic elements), and the rotation about the normal of one is a bending rotation for the others: they hold it
// by their bending, the less the finer the mesh against the thickness, and the surface softens with the refinement.
// So, as the directors of a shell are defined at the nodes of its mesh (T. J. R. Hughes, W. K. Liu, Nonlinear finite
// element analysis of shells: part I, Comput. Methods Appl. Mech. Eng. 26 (1981); K.-J. Bathe, Finite Element
// Procedures (1996), section 5.4), at each grid point, over every element of these four cards in the snapshot:
// - the elements are grouped into smooth groups: two elements whose normals there make, in direction, an angle of at
//   most PARAM ShellNormalAngle (20 degrees by default) are in one group, and the groups are the connected sets of
//   that relation; a fold, a T-junction or a stiffener meeting the skin keeps one normal per smooth side. The
//   orientation of the elements plays no part: two neighbours numbered in opposite senses are in one group;
// - a group of one element, a group whose normals agree to round-off (a flat mesh: it gives the bits it gave before)
//   or a group one of whose normals is farther than that angle from their mean keeps each element's own normal;
// - any other group shares the normalised sum of its elements' unit normals (each turned to the side of the first),
//   with equal weights; each element takes it on the side of its own normal.
// The rotation of a grid point about its shared normal then moves nothing in any of the elements of the group: it is
// held by their drilling term alone. A negative or zero ShellNormalAngle shares no normal.
//
// A ShellNormal card gives a grid point its normal (in the basic system, or in a coordinate system taken at the grid
// point). A zero vector leaves the elements that would take it their own normal. The other shell elements of this
// formulation do not read these cards; the mixed hybrid formulation takes them as the declared normals of its
// surface (givenShellNormals).
// - A card without an element is for every element of the grid point: those whose own normal there is within the
//   angle of it, on either side, take it in place of the normal of their group (within 20 degrees when
//   ShellNormalAngle is not positive).
// - A card with an element is for the side of that element, where the surface folds at the grid point and has one
//   normal on each side. The element takes it, and so do the other elements of its smooth group; where cards name
//   several elements of one group (a fold shallower than the angle, whose two sides are one group), each of the
//   others takes the card whose normal is the nearest to its own. These cards come after those without an element.
//   The angle alone would give both sides of a shallow fold the last card, and would leave out without a word a
//   normal farther than the angle from the element it is given for.
// What cannot be applied is kept for the analysis to report (cardProblems): a card whose element is none of these
// shells at its grid point, a normal farther than SHELL_NORMAL_LARGEST_ANGLE from the own normal of the element it
// names (not taken), and one farther than the angle (taken).
//
// The drilling factor c_d of the elements (docs/shell-quad4-formulation.md, section 8): 1e-6 times ModelParams
// ShellDrillingStiffness, 100 by default; zero or negative: no drilling term (the automatic constraint of singular
// degrees of freedom then removes the rotation about the normal where nothing else holds it).
//
// Thread-safety: immutable once built. Built once per snapshot index (shellDirectors).
inline constexpr double DEFAULT_SHELL_NORMAL_ANGLE_DEGREES = 20.0;
inline constexpr double DEFAULT_SHELL_DRILLING_STIFFNESS = 100.0;
inline constexpr double SHELL_DRILLING_STIFFNESS_SCALE = 1.0e-6;
// The model parameter that says where the drilling term of the ShellQuad4 and of the ShellTria3 is read
// (DrillingRule, PlateConstitutive.hpp), and its two names. The ShellQuad8 and the ShellTria6 keep their own term.
inline constexpr std::string_view SHELL_DRILLING_RULE_PARAMETER = "ShellDrillingRule";
inline constexpr std::string_view SHELL_DRILLING_RULE_INTEGRATED = "Integrated";
inline constexpr std::string_view SHELL_DRILLING_RULE_GRID_POINTS = "GridPoints";
// The model parameter that says which temperature change the ShellQuad4 and the ShellTria3 take for their thermal
// loads (TemperatureField, PlateConstitutive.hpp), and its two names.
inline constexpr std::string_view SHELL_TEMPERATURE_FIELD_PARAMETER = "ShellTemperatureField";
inline constexpr std::string_view SHELL_TEMPERATURE_FIELD_MEAN = "Mean";
inline constexpr std::string_view SHELL_TEMPERATURE_FIELD_GRID_POINTS = "GridPoints";
// Normals whose cross product is below this sine are the same normal.
inline constexpr double SAME_SHELL_NORMAL_SINE = 1.0e-12;
// A ShellNormal card that names an element is refused when its normal makes more than this angle (degrees) with the
// own normal of that element at the grid point: no element of a mesh turns by a quarter of a turn by itself, and the
// usual causes are a normal given at another grid point or in another coordinate system (the bound of the declared
// normals of the mixed hybrid formulation, mixedHybrid::DECLARED_NORMAL_LARGEST_ANGLE).
inline constexpr double SHELL_NORMAL_LARGEST_ANGLE_DEGREES = 45.0;

// The cards of the elements that take their normals and their drilling factor here, and their number of grid points.
struct DirectorShellCard
{
    std::string_view card;
    std::size_t nodes = 0;
};
inline constexpr std::array<DirectorShellCard, 4> DIRECTOR_SHELL_CARDS{
    DirectorShellCard{"ShellQuad4", 4}, DirectorShellCard{"ShellTria3", 3}, DirectorShellCard{"ShellQuad8", 8},
    DirectorShellCard{"ShellTria6", 6}};

// Whether `card` is one of DIRECTOR_SHELL_CARDS.
[[nodiscard]] constexpr bool isDirectorShellCard(std::string_view card) noexcept
{
    for (const DirectorShellCard& shell : DIRECTOR_SHELL_CARDS)
        if (shell.card == card)
            return true;
    return false;
}

// What became of a ShellNormal card that names an element and was not simply applied.
struct ShellNormalCardProblem
{
    enum class Kind
    {
        NoSuchShell,  // its element is none of the director shells at its grid point: the card is not taken
        AgainstShell, // farther than SHELL_NORMAL_LARGEST_ANGLE_DEGREES from the own normal of its element: not taken
        FarFromShell, // farther than the shell normal angle from the own normal of its element: taken
    };
    Kind kind = Kind::NoSuchShell;
    std::int32_t gridRow = 0;
    std::int32_t elementId = 0;
    // The angle (degrees) between the normal of the card and the own normal of its element (0 for NoSuchShell).
    double degrees = 0.0;
};

// A normal that a ShellNormal card gives at a grid point: the row of the grid point, the shell element whose side is
// meant (0: every shell there), and the normal in the basic system, a unit vector, or the zero vector of a card that
// gives none.
struct GivenShellNormal
{
    std::int32_t gridRow = 0;
    std::int32_t elementId = 0;
    base::Vec3 normal;
    std::int32_t neighbour = 0; // the model of the card (NeighbourShells): 0 for the model of the directors
};

// The own normal of an element of DIRECTOR_SHELL_CARDS at one of its grid points (a unit vector in the basic system).
struct OwnShellNormal
{
    std::int32_t gridRow = 0;
    std::int32_t elementId = 0;
    base::Vec3 normal;
    std::int32_t neighbour = 0; // the model of the element (NeighbourShells): 0 for the model of the directors
};

// What the shells of other models bring to the grid points a model shares with them: the parts of one structure that
// separate models hold (superelements, solutions/superelements). The normal of a surface at a grid point of the cut is
// that of the elements on both sides: without those of the other side, each part would lean its directors towards its
// own elements and the cut would turn as a fold. The grid point rows are those of the model that receives them; each
// other model has its number (`neighbour`, above 0), since two models may give one ID to two elements.
struct NeighbourShells
{
    std::vector<OwnShellNormal> normals;
    std::vector<GivenShellNormal> cards;

    [[nodiscard]] bool isEmpty() const noexcept { return normals.empty() && cards.empty(); }
};

// A grid point where some elements, taken as a model of their own, would have another normal than in the whole model.
struct CutShellNormal
{
    std::int32_t gridRow = 0;
    double degrees = 0.0; // the largest angle between the two normals of one of these elements
    base::Vec3 normal;    // the normal of that element in the whole model
};

class ShellDirectors
{
public:
    // The directors of the elements of the snapshot of `index`, with the shells of the neighbouring models at the grid
    // points they share: they count in the groups and in the means as elements of the snapshot, and their ShellNormal
    // cards as cards of the snapshot (its own come last).
    [[nodiscard]] static ShellDirectors build(const SnapshotIndex& index, const NeighbourShells& neighbours = {});

    // The normal (basic, on the side of the element's own) that grid point `node` (its place in the card) of the
    // element of batch row `row` of `card` (one of DIRECTOR_SHELL_CARDS) shares with its smooth group, or nothing:
    // the element keeps its own.
    [[nodiscard]] std::optional<base::Vec3> sharedNormal(std::string_view card, std::int64_t row,
                                                         std::size_t node) const;
    // c_d.
    [[nodiscard]] double drillingFactor() const noexcept { return m_drillingFactor; }
    // Where the ShellQuad4 and the ShellTria3 read their drilling term (the model parameter ShellDrillingRule).
    [[nodiscard]] DrillingRule drillingRule() const noexcept { return m_drillingRule; }
    // The temperature change the ShellQuad4 and the ShellTria3 take for their thermal loads (the model parameter
    // ShellTemperatureField).
    [[nodiscard]] TemperatureField temperatureField() const noexcept { return m_temperatureField; }
    // The ShellNormal cards with an element that were not simply applied, by grid point row, then in card order.
    [[nodiscard]] const std::vector<ShellNormalCardProblem>& cardProblems() const noexcept { return m_cardProblems; }
    // Whether the elements of these cards at grid point row `gridRow` are on one smooth side (their normals there in
    // one smooth group, whatever ShellNormalAngle; false for a grid point of none of them): the rotation of the grid
    // point about their normal is then held by nothing else in these elements than their drilling term.
    [[nodiscard]] bool hasOneSmoothSide(std::int32_t gridRow) const noexcept
    {
        const auto row = static_cast<std::size_t>(gridRow);
        return row < m_hasOneSmoothSide.size() && m_hasOneSmoothSide[row] != 0;
    }

private:
    friend std::vector<CutShellNormal> cutShellNormals(const SnapshotIndex& index,
                                                       std::span<const std::int32_t> elementIds,
                                                       std::span<const std::int32_t> gridRows);
    // The directors of the elements of `elementIds` alone (sorted), or of every element (nothing).
    [[nodiscard]] static ShellDirectors buildOf(const SnapshotIndex& index, const NeighbourShells& neighbours,
                                                std::optional<std::span<const std::int32_t>> elementIds);

    // Per card of DIRECTOR_SHELL_CARDS: row · nodes + node; the zero vector: not shared.
    std::array<std::vector<base::Vec3>, DIRECTOR_SHELL_CARDS.size()> m_normals;
    std::vector<std::uint8_t> m_hasOneSmoothSide; // by grid point row
    std::vector<ShellNormalCardProblem> m_cardProblems;
    double m_drillingFactor = DEFAULT_SHELL_DRILLING_STIFFNESS * SHELL_DRILLING_STIFFNESS_SCALE;
    DrillingRule m_drillingRule = DrillingRule::Integrated;
    TemperatureField m_temperatureField = TemperatureField::Mean;
};

// The normals of the ShellNormal cards of the snapshot, sorted by grid point row, the cards of one grid point in
// their order. A card whose grid point or coordinate system the model does not define gives none.
[[nodiscard]] std::vector<GivenShellNormal> givenShellNormals(const SnapshotIndex& index);

// The directors of the snapshot of `index`, built on first use and kept by the index (SnapshotIndex::computedOnce).
[[nodiscard]] const ShellDirectors& shellDirectors(const SnapshotIndex& index);
// The same, for a model whose surfaces go on in others: to be called before anything reads the directors of `index`,
// which keeps the first ones built.
const ShellDirectors& shellDirectors(const SnapshotIndex& index, const NeighbourShells& neighbours);

// The own normals of the elements of DIRECTOR_SHELL_CARDS of the snapshot, by card, row and node. An element whose
// geometry is refused has none.
[[nodiscard]] std::vector<OwnShellNormal> ownShellNormals(const SnapshotIndex& index);

// The grid points of `gridRows` where the shells of `elementIds` (both sorted) would have another normal, were these
// elements a model of their own with the ShellNormal cards of this one: where the surface curves across their contour
// and no card gives its normal. By increasing row.
[[nodiscard]] std::vector<CutShellNormal> cutShellNormals(const SnapshotIndex& index,
                                                          std::span<const std::int32_t> elementIds,
                                                          std::span<const std::int32_t> gridRows);

// The problem of a model parameter ShellDrillingRule that is not one of its two names, or nothing: the support check
// says it once, before any element is formed.
[[nodiscard]] std::optional<std::string> drillingRuleParameterProblem(const input::ModelSnapshot& snapshot);
// The same for the model parameter ShellTemperatureField.
[[nodiscard]] std::optional<std::string> temperatureFieldParameterProblem(const input::ModelSnapshot& snapshot);

} // namespace oos::elements
