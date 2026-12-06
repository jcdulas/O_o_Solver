#include "oos/aero/trim/ControlSchedules.hpp"

#include "oos/base/errors/ErrorMessage.hpp"

#include <algorithm>
#include <functional>
#include <optional>
#include <string>

namespace oos::aero
{

namespace
{

constexpr const char* CARD = "AeroControlSchedule";
constexpr const char* LIST_CARD = "AeroFactorList";
constexpr std::size_t SMALLEST_LIST = 2; // a schedule needs two points to interpolate between

base::Diagnostic scheduleProblem(std::int32_t setId, std::string code, std::string message)
{
    base::Diagnostic diagnostic;
    diagnostic.code = std::move(code);
    diagnostic.card = CARD;
    diagnostic.id = setId;
    diagnostic.message = std::move(message);
    return diagnostic;
}

// The numbers of the AeroFactorList `listId` of the snapshot, or nothing when it does not have the list.
std::optional<std::vector<double>> listNumbers(const input::ModelSnapshot& snapshot, std::int32_t listId)
{
    const input::CardTable* table = snapshot.findAeroCardTable(LIST_CARD);
    if (table == nullptr || !table->reader().hasColumn("numbers"))
        return std::nullopt;
    const std::span<const std::int32_t> ids = table->ids();
    const auto found = std::find(ids.begin(), ids.end(), listId);
    if (found == ids.end())
        return std::nullopt;
    const std::span<const double> numbers = table->reader().lists<double>("numbers")[found - ids.begin()];
    return std::vector<double>(numbers.begin(), numbers.end());
}

bool isIncreasing(const std::vector<double>& values)
{
    return std::is_sorted(values.begin(), values.end(), std::less_equal<>());
}

// The line through the two listed values around `value` (the first two, or the last two, beyond the list): the index
// of its first point and the weight of its second, 1 − weight that of the first.
struct Bracket
{
    std::size_t first = 0;
    double weight = 0.0;
};

Bracket bracketOf(const std::vector<double>& values, double value)
{
    std::size_t first = 0;
    while (first + 2 < values.size() && value > values[first + 1])
        ++first;
    return {first, (value - values[first]) / (values[first + 1] - values[first])};
}

} // namespace

TrimSchedule ControlSchedule::atMach(double mach, std::size_t variable, bool& isExtrapolated) const
{
    TrimSchedule schedule;
    schedule.variable = variable;
    schedule.angles = angles;
    const std::size_t angleCount = std::max<std::size_t>(1, angles.size());
    if (machs.empty())
    {
        schedule.deflections = deflections;
        return schedule;
    }
    isExtrapolated = isExtrapolated || mach < machs.front() || mach > machs.back();
    const Bracket bracket = bracketOf(machs, mach);
    for (std::size_t a = 0; a < angleCount; ++a)
        schedule.deflections.push_back((1.0 - bracket.weight) * deflections[a + angleCount * bracket.first] +
                                       bracket.weight * deflections[a + angleCount * (bracket.first + 1)]);
    return schedule;
}

std::vector<ControlSchedule> ControlSchedules::forSet(const input::ModelSnapshot& snapshot, base::EntityId subcase,
                                                      std::int32_t setId, base::DiagnosticSink& sink)
{
    const std::string name = base::concatenate({CARD, " ", std::to_string(setId)});
    const input::CardTable* table = snapshot.findAeroCardTable(CARD);
    const std::span<const std::int32_t> ids = table == nullptr ? std::span<const std::int32_t>{} : table->ids();
    if (std::find(ids.begin(), ids.end(), setId) == ids.end())
    {
        sink.report(scheduleProblem(
            setId, "schedule-set-missing",
            base::concatenate({"subcase ", std::to_string(subcase), " selects ", name,
                               " (ControlScheduleSelection), which the model does not have; add the card, or correct "
                               "the selection"})));
        return {};
    }
    const base::ContractReader& reader = table->reader();
    for (const char* column : {"controlSurfaceId", "angleOfAttackListId", "machListId", "scheduleListId"})
        if (!reader.hasColumn(column))
        {
            sink.report(scheduleProblem(
                setId, "schedule-card-fields",
                base::concatenate({name, ": expected the column ", column, " in the card table, found a table "
                                         "without it; build the model with a version of O_o_Model that gives the "
                                         "fields of the card"})));
            return {};
        }
    const std::span<const std::int32_t> surfaces = reader.values<std::int32_t>("controlSurfaceId");
    const std::span<const std::int32_t> angleLists = reader.values<std::int32_t>("angleOfAttackListId");
    const std::span<const std::int32_t> machLists = reader.values<std::int32_t>("machListId");
    const std::span<const std::int32_t> scheduleLists = reader.values<std::int32_t>("scheduleListId");

    std::vector<ControlSchedule> schedules;
    for (std::size_t row = 0; row < ids.size(); ++row)
    {
        if (ids[row] != setId)
            continue;
        const std::string where =
            base::concatenate({name, " of AeroControlSurface ", std::to_string(surfaces[row])});
        bool isValid = true;
        const auto problem = [&](const std::string& message)
        {
            sink.report(scheduleProblem(setId, "schedule-list", base::concatenate({where, ": ", message})));
            isValid = false;
        };
        // A list of the card: its numbers, increasing and two at least for the angles and the Mach numbers.
        const auto readList = [&](std::int32_t listId, const char* field, bool isAxis)
        {
            std::optional<std::vector<double>> numbers = listNumbers(snapshot, listId);
            if (!numbers)
            {
                problem(base::concatenate({"expected the AeroFactorList ", std::to_string(listId), " of its field ",
                                           field, " among the card tables of the model, found none; add the card"}));
                return std::vector<double>{};
            }
            if (isAxis && (numbers->size() < SMALLEST_LIST || !isIncreasing(*numbers)))
                problem(base::concatenate({"expected two or more increasing numbers in the AeroFactorList ",
                                           std::to_string(listId), " of its field ", field, ", found ",
                                           std::to_string(numbers->size()),
                                           numbers->size() < SMALLEST_LIST ? " numbers" : " numbers out of order"}));
            return std::move(*numbers);
        };
        ControlSchedule schedule;
        schedule.surfaceId = surfaces[row];
        if (angleLists[row] != 0)
            schedule.angles = readList(angleLists[row], "angleOfAttackListId", true);
        if (machLists[row] != 0)
            schedule.machs = readList(machLists[row], "machListId", true);
        schedule.deflections = readList(scheduleLists[row], "scheduleListId", false);
        const std::size_t expected =
            std::max<std::size_t>(1, schedule.angles.size()) * std::max<std::size_t>(1, schedule.machs.size());
        if (isValid && schedule.deflections.size() != expected)
            problem(base::concatenate({"expected ", std::to_string(expected), " deflections in the AeroFactorList ",
                                       std::to_string(scheduleLists[row]),
                                       " (one for each angle of attack and Mach number, the angles varying fastest), "
                                       "found ",
                                       std::to_string(schedule.deflections.size())}));
        if (isValid)
            schedules.push_back(std::move(schedule));
    }
    return schedules;
}

} // namespace oos::aero
