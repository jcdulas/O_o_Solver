#include "oos/aero/geometry/AeroBodies.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/input/contract/TableRole.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>

namespace oos::aero
{

namespace
{

constexpr std::string_view BODY_CARD = "AeroBody";
constexpr const char* PROPERTY_CARD = "AeroBodyProp";
constexpr const char* LIST_CARD = "AeroFactorList";
// The orientations of an AeroBodyProp, as O_o_Model gives the enumerator: along z, along y, both.
constexpr std::uint8_t ORIENTATION_Y = 1;
constexpr std::uint8_t ORIENTATION_ZY = 2;
// A body needs two slender elements at least (the force of an element is a difference between its neighbours).
constexpr std::size_t SMALLEST_ELEMENT_COUNT = 2;
// The angles of a list are in degrees.
constexpr double DEGREE = std::numbers::pi / 180.0;
// The mean flow through a tube along one direction needs three points of its section at least.
constexpr std::size_t SMALLEST_ANGLE_COUNT = 3;

// The numbers of the AeroFactorList `listId`; throws when the snapshot does not have it.
std::vector<double> listNumbers(const input::ModelSnapshot& snapshot, std::int32_t listId, const std::string& name,
                                const char* what)
{
    const input::CardTable* table = snapshot.findAeroCardTable(LIST_CARD);
    const std::span<const std::int32_t> ids = table == nullptr ? std::span<const std::int32_t>{} : table->ids();
    const auto found = std::find(ids.begin(), ids.end(), listId);
    if (found == ids.end() || !table->reader().hasColumn("numbers"))
        throw base::SolverError(base::concatenate({name, ": expected the AeroFactorList ", std::to_string(listId),
                                                   " of ", what,
                                                   " among the card tables of the model, found none; add the card"}));
    const std::span<const double> numbers = table->reader().lists<double>("numbers")[found - ids.begin()];
    return std::vector<double>(numbers.begin(), numbers.end());
}

// A column of the panels table that a body needs.
template <typename T>
std::span<const T> bodyColumn(const base::ContractReader& panels, const char* column)
{
    if (!panels.hasColumn(column))
        throw base::SolverError(base::concatenate({"AeroBody: expected the column ", column,
                                                   " in aeroPanelsTable, found a table without it; take the "
                                                   "snapshot with the aero tables of O_o_Model"}));
    return panels.values<T>(column, base::NullPolicy::Allow);
}

} // namespace

AeroBodies::AeroBodies(const input::ModelSnapshot& snapshot, const AeroReference& reference)
{
    if (!snapshot.hasTable(input::TableRole::AeroPanels))
        return;
    const base::ContractReader& panels = snapshot.aeroTable(input::TableRole::AeroPanels);
    const base::DictionaryView types = panels.dictionaryTexts("type");
    const std::span<const std::int32_t> elementIds = panels.values<std::int32_t>("elementId");
    for (std::int64_t row = 0; row < panels.rowCount(); ++row)
    {
        if (types[row] != BODY_CARD)
            continue;
        const auto index = static_cast<std::size_t>(row);
        AeroBody body;
        body.id = elementIds[index];
        const std::string name = base::concatenate({"AeroBody ", std::to_string(body.id)});
        body.groupId = bodyColumn<std::int32_t>(panels, "interferenceGroupId")[index];
        const base::Vec3 noseInBasic{bodyColumn<double>(panels, "x1")[index], bodyColumn<double>(panels, "y1")[index],
                                     bodyColumn<double>(panels, "z1")[index]};
        body.nose = reference.pointInAeroFrame(noseInBasic);
        const double length = bodyColumn<double>(panels, "x12")[index];

        // The slender elements: equal divisions, or the fractions of the length of a list.
        const bool hasCount = panels.validity("chordBoxCount").isValid(row);
        const std::int32_t count = hasCount ? bodyColumn<std::int32_t>(panels, "chordBoxCount")[index] : 0;
        std::vector<double> fractions;
        if (count > 0)
            for (std::int32_t k = 0; k <= count; ++k)
                fractions.push_back(static_cast<double>(k) / static_cast<double>(count));
        else
            fractions = listNumbers(snapshot, bodyColumn<std::int32_t>(panels, "chordDivisionListId")[index], name,
                                    "the divisions of its slender elements (AeroBody.slenderListId)");
        if (fractions.size() < SMALLEST_ELEMENT_COUNT + 1)
            throw base::SolverError(base::concatenate(
                {name,
                 ": expected two slender elements or more (AeroBody.slenderElemCount, or the points of its "
                 "list), found ",
                 std::to_string(fractions.empty() ? 0 : fractions.size() - 1), "; cut the body into more elements"}));
        for (const double fraction : fractions)
            body.stations.push_back(body.nose.x() + fraction * length);
        // The interference elements: equal divisions, or the fractions of a list; none without either.
        const bool hasTubeCount = panels.validity("spanBoxCount").isValid(row);
        const std::int32_t tubeCount = hasTubeCount ? bodyColumn<std::int32_t>(panels, "spanBoxCount")[index] : 0;
        const bool hasTubeList = panels.hasColumn("spanDivisionListId") &&
                                 panels.validity("spanDivisionListId").isValid(row) &&
                                 bodyColumn<std::int32_t>(panels, "spanDivisionListId")[index] != 0;
        std::vector<double> tubeFractions;
        if (tubeCount > 0)
            for (std::int32_t k = 0; k <= tubeCount; ++k)
                tubeFractions.push_back(static_cast<double>(k) / static_cast<double>(tubeCount));
        else if (hasTubeList)
            tubeFractions = listNumbers(snapshot, bodyColumn<std::int32_t>(panels, "spanDivisionListId")[index], name,
                                        "the divisions of its interference elements (AeroBody.interferenceListId)");
        if (tubeFractions.size() >= 2)
            for (const double fraction : tubeFractions)
                body.tubeStations.push_back(body.nose.x() + fraction * length);

        // The property: the orientation, the aspect ratio, the half-widths.
        const input::CardTable* properties = snapshot.findAeroCardTable(PROPERTY_CARD);
        const std::span<const std::int32_t> propertyIds =
            properties == nullptr ? std::span<const std::int32_t>{} : properties->ids();
        const std::int32_t propertyId = bodyColumn<std::int32_t>(panels, "propId")[index];
        const auto property = std::find(propertyIds.begin(), propertyIds.end(), propertyId);
        if (property == propertyIds.end())
            throw base::SolverError(base::concatenate(
                {name, ": expected its AeroBodyProp ", std::to_string(propertyId),
                 " among the card tables of the model, found none; add the card, or take the snapshot with the aero "
                 "cards"}));
        const auto propertyRow = static_cast<std::size_t>(property - propertyIds.begin());
        const base::ContractReader& fields = properties->reader();
        const std::uint8_t orientation = fields.values<std::uint8_t>("orientation")[propertyRow];
        body.movesAlongZ = orientation != ORIENTATION_Y;
        body.movesAlongY = orientation == ORIENTATION_Y || orientation == ORIENTATION_ZY;
        body.aspectRatio = fields.values<double>("aspectRatio")[propertyRow];
        if (!(body.aspectRatio > 0.0) || !std::isfinite(body.aspectRatio))
            throw base::SolverError(base::concatenate(
                {name,
                 ": expected a positive aspect ratio of its section (AeroBodyProp.aspectRatio, the height "
                 "over the width), found ",
                 std::to_string(body.aspectRatio), "; give 1 for a circle"}));
        const std::int32_t widthList = fields.values<std::int32_t>("slenderHalfWidthListId")[propertyRow];
        if (widthList == 0)
            body.halfWidths.assign(body.stations.size(), fields.values<double>("width")[propertyRow]);
        else
            body.halfWidths = listNumbers(snapshot, widthList, name,
                                          "the half-widths of its slender elements "
                                          "(AeroBodyProp.slenderHalfWidthListId)");
        if (body.halfWidths.size() != body.stations.size())
            throw base::SolverError(base::concatenate(
                {name, ": expected one half-width at each end of its ", std::to_string(body.elementCount()),
                 " slender elements (", std::to_string(body.stations.size()),
                 " values in the AeroFactorList of AeroBodyProp.slenderHalfWidthListId, from the nose to the tail), "
                 "found ",
                 std::to_string(body.halfWidths.size()), "; give one value more than the elements"}));

        // The tube: its radius and its angles, element by element.
        const std::size_t tubeElements = body.tubeElementCount();
        if (tubeElements > 0)
        {
            const std::int32_t radiusList = fields.values<std::int32_t>("interferenceHalfWidthListId")[propertyRow];
            if (radiusList == 0)
                body.tubeRadii.assign(tubeElements, fields.values<double>("width")[propertyRow]);
            else
            {
                const std::vector<double> ends = listNumbers(snapshot, radiusList, name,
                                                             "the half-widths of its interference elements "
                                                             "(AeroBodyProp.interferenceHalfWidthListId)");
                if (ends.size() != tubeElements + 1)
                    throw base::SolverError(base::concatenate(
                        {name, ": expected one half-width at each end of its ", std::to_string(tubeElements),
                         " interference elements, found ", std::to_string(ends.size()),
                         " values in the AeroFactorList of AeroBodyProp.interferenceHalfWidthListId; give one value "
                         "more than the elements"}));
                for (std::size_t element = 0; element < tubeElements; ++element)
                    body.tubeRadii.push_back(0.5 * (ends[element] + ends[element + 1]));
            }
            body.tubeAngles.assign(tubeElements, {});
            for (const int list : {1, 2})
            {
                const std::string suffix = std::to_string(list);
                const std::int32_t angleList = fields.values<std::int32_t>("angleListId" + suffix)[propertyRow];
                if (angleList == 0)
                    continue;
                const std::vector<double> degrees = listNumbers(snapshot, angleList, name,
                                                                "the angles of its interference elements "
                                                                "(AeroBodyProp.angleListId1 or angleListId2)");
                const std::int32_t first = fields.values<std::int32_t>("angleList" + suffix + "FirstElem")[propertyRow];
                const std::int32_t last = fields.values<std::int32_t>("angleList" + suffix + "LastElem")[propertyRow];
                for (std::size_t element = 0; element < tubeElements; ++element)
                {
                    const auto number = static_cast<std::int32_t>(element + 1);
                    if (number < first || number > last)
                        continue;
                    body.tubeAngles[element].clear();
                    for (const double degree : degrees)
                        body.tubeAngles[element].push_back(degree * DEGREE);
                }
            }
            const bool hasEveryAngle =
                std::all_of(body.tubeAngles.begin(), body.tubeAngles.end(),
                            [](const std::vector<double>& angles) { return angles.size() >= SMALLEST_ANGLE_COUNT; });
            body.isTubeComputed = hasEveryAngle;
        }

        m_firstDofOfBody.push_back(m_dofs.size());
        for (const bool isAlongY : {false, true})
        {
            if (isAlongY ? !body.movesAlongY : !body.movesAlongZ)
                continue;
            for (std::size_t element = 0; element < body.elementCount(); ++element)
                m_dofs.push_back({m_bodies.size(), element, isAlongY});
        }
        if (body.isTubeComputed)
            for (const bool isAlongY : {false, true})
            {
                if (isAlongY ? !body.movesAlongY : !body.movesAlongZ)
                    continue;
                for (std::size_t element = 0; element < body.tubeElementCount(); ++element)
                    m_interferenceDofs.push_back({m_bodies.size(), element, isAlongY});
            }
        m_bodies.push_back(std::move(body));
    }
}

std::size_t AeroBody::elementAt(double x) const noexcept
{
    std::size_t element = 0;
    while (element + 1 < elementCount() && x > stations[element + 1])
        ++element;
    return element;
}

std::optional<std::size_t> AeroBody::tubeElementAt(double x) const noexcept
{
    if (tubeStations.empty() || x < tubeStations.front() || x > tubeStations.back())
        return std::nullopt;
    std::size_t element = 0;
    while (element + 1 < tubeElementCount() && x > tubeStations[element + 1])
        ++element;
    return element;
}

std::optional<std::size_t> AeroBodies::slenderDofAt(std::size_t body, double x, bool isAlongY) const
{
    const AeroBody& found = m_bodies[body];
    if (isAlongY ? !found.movesAlongY : !found.movesAlongZ)
        return std::nullopt;
    return indexOf(SlenderDof{body, 0, isAlongY}, found.elementAt(x));
}

std::size_t AeroBodies::indexOf(const SlenderDof& dof, std::size_t element) const
{
    const AeroBody& body = m_bodies[dof.body];
    // Along z first when the body moves both ways.
    const std::size_t offset = dof.isAlongY && body.movesAlongZ ? body.elementCount() : 0;
    return m_firstDofOfBody[dof.body] + offset + element;
}

} // namespace oos::aero
