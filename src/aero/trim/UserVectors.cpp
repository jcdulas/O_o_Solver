#include "oos/aero/trim/UserVectors.hpp"

#include "oos/aero/trim/TrimCorrections.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"

#include <algorithm>
#include <cmath>

namespace oos::aero
{

namespace
{

constexpr const char* DOWNWASH_CARD = "AeroDownwash";
constexpr const char* PRESSURE_CARD = "AeroPressureVector";
constexpr const char* FORCE_CARD = "AeroForceVector";
constexpr const char* CONTROL_VECTOR_CARD = "AeroControlVector";
constexpr std::string_view STRUCTURE_MESH = "Structure";

// The word of a card's symmetry field for a symmetry key of AeroStaticParams (+1, 0, −1).
std::string_view symmetryWord(std::int32_t key)
{
    return key > 0 ? "Symmetric" : key < 0 ? "Antisymmetric" : "Asymmetric";
}

base::Diagnostic vectorProblem(const char* card, std::int32_t controlVector, std::string code, std::string message)
{
    base::Diagnostic diagnostic;
    diagnostic.code = std::move(code);
    diagnostic.card = card;
    diagnostic.id = controlVector;
    diagnostic.message = std::move(message);
    return diagnostic;
}

const char* cardOf(std::size_t kind)
{
    constexpr const char* CARDS[]{DOWNWASH_CARD, PRESSURE_CARD, FORCE_CARD};
    return CARDS[kind];
}

} // namespace

void UserVectors::readCards(const input::ModelSnapshot& snapshot, const AeroReference& reference,
                            const AeroBoxes& boxes, const char* card, Kind kind)
{
    const input::CardTable* table = snapshot.findAeroCardTable(card);
    if (table == nullptr)
        return;
    const base::ContractReader& reader = table->reader();
    for (const char* column : {"machNumber", "symmetricXz", "symmetricXy", "matrixName"})
        if (!reader.hasColumn(column))
            throw base::SolverError(base::concatenate(
                {card, ": expected the column ", column, " in the card table, found a table without it; build the "
                                                         "model with a version of O_o_Model that gives the fields "
                                                         "of the card"}));
    const std::span<const std::int32_t> controlVectors = table->ids();
    const std::span<const double> machs = reader.values<double>("machNumber");
    const base::Utf8View symmetriesXz = reader.texts("symmetricXz");
    const base::Utf8View symmetriesXy = reader.texts("symmetricXy");
    const base::Utf8View matrixNames = reader.texts("matrixName");
    for (std::int64_t row = 0; row < table->rowCount(); ++row)
    {
        // A card of other symmetries is of another analysis of the same model.
        if (symmetriesXz[row] != symmetryWord(reference.symmetryXz) ||
            symmetriesXy[row] != symmetryWord(reference.symmetryXy))
            continue;
        const auto index = static_cast<std::size_t>(row);
        Card read;
        read.kind = kind;
        read.mach = machs[index];
        read.controlVector = controlVectors[index];
        const std::string purpose =
            base::concatenate({"the ", card, " of AeroControlVector ", std::to_string(read.controlVector)});
        if (kind == Kind::Force)
        {
            read.isOnStructure = reader.texts("mesh")[row] == STRUCTURE_MESH;
            read.loadSet = reader.values<std::int32_t>("loadSetId")[index];
            read.isPerDynamicPressure = reader.values<std::uint8_t>("perUnitPressure")[index] != 0;
            // On the aerodynamic mesh: loads of the k set, per unit dynamic pressure whatever the card says.
            if (!read.isOnStructure)
                read.values = TrimCorrections::kSetVector(snapshot, boxes, matrixNames[row], purpose);
        }
        else
            read.values = TrimCorrections::boxVector(snapshot, boxes, matrixNames[row], purpose);
        if (kind == Kind::Pressure)
            TrimCorrections::scaleOnBodies(boxes, read.values, purpose);
        m_cards.push_back(std::move(read));
    }
}

std::vector<std::int32_t> UserVectors::structureLoadSets() const
{
    std::vector<std::int32_t> sets; // bounded by the cards
    for (const Card& card : m_cards)
        if (card.kind == Kind::Force && card.isOnStructure)
            sets.push_back(card.loadSet);
    std::sort(sets.begin(), sets.end());
    sets.erase(std::unique(sets.begin(), sets.end()), sets.end());
    return sets;
}

UserVectors::UserVectors(const input::ModelSnapshot& snapshot, const AeroReference& reference, const AeroBoxes& boxes)
{
    readCards(snapshot, reference, boxes, DOWNWASH_CARD, Kind::Downwash);
    readCards(snapshot, reference, boxes, PRESSURE_CARD, Kind::Pressure);
    readCards(snapshot, reference, boxes, FORCE_CARD, Kind::Force);
    const input::CardTable* table = snapshot.findAeroCardTable(CONTROL_VECTOR_CARD);
    if (table == nullptr)
        return;
    const base::ContractReader& reader = table->reader();
    if (!reader.hasColumn("labels") || !reader.hasColumn("values"))
        throw base::SolverError(base::concatenate(
            {CONTROL_VECTOR_CARD, ": expected the columns labels and values in the card table, found a table "
                                  "without them; build the model with a version of O_o_Model that gives the fields "
                                  "of the card"}));
    const std::span<const std::int32_t> ids = table->ids();
    const base::TextListView labels = reader.textLists("labels");
    const base::ListView<double> values = reader.lists<double>("values");
    for (std::int64_t row = 0; row < table->rowCount(); ++row)
    {
        ControlVector vector;
        vector.id = ids[static_cast<std::size_t>(row)];
        // A pair of magnitude zero says nothing of the state the vector is given at.
        const std::span<const double> magnitudes = values[row];
        for (std::int64_t k = 0; k < labels.count(row); ++k)
            if (magnitudes[static_cast<std::size_t>(k)] != 0.0)
            {
                vector.labels.emplace_back(labels.at(row, k));
                vector.values.push_back(magnitudes[static_cast<std::size_t>(k)]);
            }
        m_controlVectors.push_back(std::move(vector));
    }
}

const UserVectors::ControlVector* UserVectors::findControlVector(std::int32_t id) const
{
    for (const ControlVector& vector : m_controlVectors)
        if (vector.id == id)
            return &vector;
    return nullptr;
}

bool UserVectors::names(std::string_view label) const
{
    for (const Card& card : m_cards)
        if (const ControlVector* vector = findControlVector(card.controlVector))
            if (std::find(vector->labels.begin(), vector->labels.end(), label) != vector->labels.end())
                return true;
    return false;
}

std::vector<UserVariableVectors> UserVectors::forCase(const TrimCase& trimCase, base::DiagnosticSink& sink) const
{
    std::vector<UserVariableVectors> found;
    for (const Card& card : m_cards)
    {
        if (std::abs(card.mach - trimCase.mach) > MACH_TOLERANCE)
            continue;
        const char* name = cardOf(static_cast<std::size_t>(card.kind));
        const std::string where = base::concatenate({name, " of AeroControlVector ",
                                                     std::to_string(card.controlVector), " at Mach ",
                                                     std::to_string(card.mach)});
        const ControlVector* vector = findControlVector(card.controlVector);
        // The one variable of the trim case the control vector gives a magnitude to.
        const std::optional<std::size_t> variable =
            vector != nullptr && vector->labels.size() == 1 ? trimCase.find(vector->labels.front()) : std::nullopt;
        if (!variable)
        {
            sink.report(vectorProblem(
                name, card.controlVector, "user-vector-control",
                base::concatenate({where, ": expected its AeroControlVector to give one trim variable of the model a "
                                          "magnitude that is not zero (the vector is the effect of that variable at "
                                          "that value), found ",
                                   vector == nullptr ? std::string("no such AeroControlVector")
                                                     : base::concatenate({std::to_string(vector->labels.size()),
                                                                          " pairs with a magnitude, or a label "
                                                                          "that is no trim variable"}),
                                   "; give one pair of a label and its magnitude"})));
            continue;
        }
        auto entry = std::find_if(found.begin(), found.end(),
                                  [&](const UserVariableVectors& item) { return item.variable == *variable; });
        if (entry == found.end())
        {
            found.push_back({});
            entry = found.end() - 1;
            entry->variable = *variable;
        }
        const double perUnit = 1.0 / vector->values.front();
        // The vectors of two cards of one variable add up; a downwash is minus the normalwash (TrimCorrections).
        const auto addScaled = [&](std::vector<double>& target, double factor)
        {
            target.resize(card.values.size(), 0.0);
            for (std::size_t j = 0; j < card.values.size(); ++j)
                target[j] += factor * card.values[j];
        };
        if (card.kind == Kind::Downwash)
            addScaled(entry->normalwash, -perUnit);
        else if (card.kind == Kind::Pressure)
            addScaled(entry->pressures, perUnit);
        else if (!card.isOnStructure)
            addScaled(entry->centerLoads, perUnit);
        else
            entry->loads.push_back({card.loadSet, perUnit, card.isPerDynamicPressure});
    }
    return found;
}

} // namespace oos::aero
