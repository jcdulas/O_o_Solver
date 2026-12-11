#include "oos/aero/trim/TrimCorrections.hpp"

#include "oos/aero/trim/TrimCase.hpp"
#include "oos/base/errors/ContractError.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/base/errors/UnsupportedCardError.hpp"
#include "oos/input/contract/TableRole.hpp"

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace oos::aero
{

namespace
{

// The fixed names a static aeroelastic solution reads its direct matrix input by (DirectMatrix, DirectMatrixAeroJ,
// DirectMatrixAeroK: the correction factors), O_o_Model's `role` column.
constexpr std::string_view NORMALWASH_ROLE = "DownwashMatrix";
constexpr std::string_view PRESSURE_ROLE = "AeroPressureMatrix";
constexpr std::string_view WEIGHT_ROLE = "AeroWeightingMatrix";
constexpr std::string_view WEIGHT_ALIAS_ROLE = "AeroWeightingFactor";
// The cards of the direct matrix input.
constexpr std::string_view DIRECT_MATRIX_CARD = "DirectMatrix";
constexpr std::string_view DIRECT_MATRIX_AERO_J_CARD = "DirectMatrixAeroJ";
constexpr std::string_view DIRECT_MATRIX_AERO_J_INTERFERENCE_CARD = "DirectMatrixAeroJInterference";
constexpr std::string_view DIRECT_MATRIX_AERO_K_CARD = "DirectMatrixAeroK";
// On a DirectMatrixAeroJ, an AeroLiftingPanel1 box is a point of the js set with the component 3 (its normal motion),
// as is a slender element of a body that moves along z; one that moves along y has the component 2.
constexpr std::int32_t BOX_COMPONENT = 3;
constexpr std::int32_t SIDE_BOX_COMPONENT = 2;
// The k set of an AeroLiftingPanel1 box: its normal force and its pitching moment (T3 and R5 of the box's aerodynamic
// grid point).
constexpr std::size_t K_SET_ROWS_PER_BOX = 2;
// The weight of an identity AeroWeightingMatrix: 1 exactly (the deck gives 1.0; any other value is a weighting).
constexpr double IDENTITY_WEIGHT = 1.0;
// The form of a matrix whose stored terms are one triangle of a symmetric matrix (FORM of a DirectMatrix, IFO of a
// DirectMatrixAeroK).
constexpr std::int32_t SYMMETRIC_FORM = 6;
// On a DirectMatrixAeroK, the force of a box is the component 3 of its aerodynamic grid point and its moment the
// component 5; so are those of an element of a body that moves along z, and the components 2 and 6 those of an
// element that moves along y.
constexpr std::int32_t FORCE_COMPONENT = 3;
constexpr std::int32_t MOMENT_COMPONENT = 5;
constexpr std::int32_t SIDE_FORCE_COMPONENT = 2;
constexpr std::int32_t SIDE_MOMENT_COMPONENT = 6;

// One matrix of directMatrixShapes that the trim reads.
struct MatrixShape
{
    std::string name;
    std::string card;
    std::string role;
    bool isComplex = false;
    std::int64_t rowCount = 0;
    std::int64_t columnCount = 0;
    std::int32_t formCode = 0;
};

std::string labelOf(const MatrixShape& matrix)
{
    return base::concatenate({matrix.card, " ", matrix.name});
}

// The terms of one matrix: its stored rows (the snapshot's directMatricesTable rows of its name and card).
struct MatrixTerms
{
    std::vector<std::int64_t> rows; // the table's rows
};

MatrixTerms termsOf(const base::ContractReader* terms, const MatrixShape& matrix)
{
    MatrixTerms found;
    if (terms == nullptr)
        return found;
    const base::DictionaryView names = terms->dictionaryTexts("name");
    const base::DictionaryView cards = terms->dictionaryTexts("card");
    for (std::int64_t row = 0; row < terms->rowCount(); ++row)
        if (names[row] == matrix.name && cards[row] == matrix.card)
            found.rows.push_back(row);
    return found;
}

// The checks every DownwashMatrix and AeroPressureMatrix takes: a single real column (one vector that applies to every
// subcase), on a card this version reads for the role.
void checkVector(const MatrixShape& matrix)
{
    if (matrix.card == DIRECT_MATRIX_AERO_J_INTERFERENCE_CARD)
        throw base::UnsupportedCardError(base::concatenate(
            {labelOf(matrix),
             ": the direct matrix input of the interference elements of aerodynamic bodies (AeroBody2) by their IDs "
             "is not supported by this version; give the matrix as a DirectMatrix of the j set (the boxes, the "
             "slender elements, then the interference elements, in their order) or a DirectMatrixAeroJ of the "
             "boxes and slender elements"}));
    if (matrix.card != DIRECT_MATRIX_CARD && matrix.card != DIRECT_MATRIX_AERO_J_CARD)
        throw base::UnsupportedCardError(base::concatenate(
            {labelOf(matrix),
             ": expected a DirectMatrix of the j set or a DirectMatrixAeroJ of the AeroLiftingPanel1 boxes for ",
             matrix.role, ", found a ", matrix.card, "; give it as a DirectMatrix or a DirectMatrixAeroJ"}));
    if (matrix.isComplex)
        throw base::SolverError(
            base::concatenate({labelOf(matrix),
                               ": expected a real matrix (a static aeroelastic trim is real), found a complex one "
                               "(DirectMatrix.inputType 3 or 4); give it with DirectMatrix.inputType 1 or 2"}));
    if (matrix.columnCount != 1)
        throw base::SolverError(
            base::concatenate({labelOf(matrix),
                               ": expected one column, a single vector that applies to every subcase (a correction "
                               "factor does not depend on the subcase), found ",
                               std::to_string(matrix.columnCount), " columns; give one column"}));
}

// The box of a term of a DirectMatrixAeroJ on the point `id` with the component `component`: a lifting box, or the
// degree of freedom of a slender element of a body along z or y. Throws SolverError for a point the js set does not
// have (an interference element is in the j set by position only) or a component the point does not take.
std::size_t jsSetPlaceOf(const MatrixShape& matrix, const AeroBoxes& boxes, std::int32_t id, std::int32_t component)
{
    const std::vector<std::size_t> places = boxes.findAll(id);
    if (places.empty() || boxes.isInterferenceDof(places.front()))
        throw base::SolverError(base::concatenate(
            {labelOf(matrix), ": a term on the point ", std::to_string(id),
             ", which is no AeroLiftingPanel1 box nor slender element of an AeroBody2 of the model; give the terms on "
             "the IDs of the boxes and of the slender elements (an interference element by a DirectMatrix of the j "
             "set)"}));
    for (const std::size_t place : places)
    {
        const bool isAlongY = boxes.isSlenderDof(place) && boxes.slenderDofOf(place).isAlongY;
        if (component == (isAlongY ? SIDE_BOX_COMPONENT : BOX_COMPONENT))
            return place;
    }
    throw base::SolverError(base::concatenate(
        {labelOf(matrix), ": the box ", std::to_string(id), " is given the component ", std::to_string(component),
         ", which it does not have: a box and an element of a body that moves along z take 3 (their normal motion), "
         "an element that moves along y 2; give one of these"}));
}

// The values of a DownwashMatrix or AeroPressureMatrix on the boxes, in their order, times `sign`.
void readVector(const MatrixShape& matrix, const base::ContractReader* terms, const AeroBoxes& boxes, double sign,
                std::span<double> values)
{
    checkVector(matrix);
    const MatrixTerms found = termsOf(terms, matrix);
    if (matrix.card == DIRECT_MATRIX_CARD && matrix.rowCount != static_cast<std::int64_t>(boxes.size()))
        throw base::SolverError(base::concatenate(
            {labelOf(matrix), ": expected one row per box of the j set (", std::to_string(boxes.size()),
             ": the AeroLiftingPanel1 boxes in the order of the panels and their boxes, then the slender and the "
             "interference elements of the AeroBody2 bodies), found ",
             std::to_string(matrix.rowCount), " rows; give a row for every box, or a DirectMatrixAeroJ by box ID"}));
    if (found.rows.empty())
        return;
    const std::span<const std::int32_t> rows = terms->values<std::int32_t>("row");
    const std::span<const std::int32_t> rowIds = terms->values<std::int32_t>("rowId");
    const std::span<const std::int32_t> components = terms->values<std::int32_t>("rowComponent");
    const std::span<const double> reals = terms->values<double>("real");
    std::vector<bool> isGiven(boxes.size(), false); // bounded by the boxes
    for (const std::int64_t row : found.rows)
    {
        const auto index = static_cast<std::size_t>(row);
        std::size_t box = static_cast<std::size_t>(rows[index]);
        if (matrix.card == DIRECT_MATRIX_AERO_J_CARD)
            box = jsSetPlaceOf(matrix, boxes, rowIds[index], components[index]);
        if (box >= boxes.size())
            throw base::SolverError(
                base::concatenate({labelOf(matrix), ": a term on the row ", std::to_string(box + 1), " beyond the ",
                                   std::to_string(boxes.size()), " boxes of the j set; give a row for every box"}));
        if (isGiven[box])
            throw base::SolverError(base::concatenate(
                {labelOf(matrix), ": the box ", std::to_string(boxes[box].id), " is given twice; give each box once"}));
        isGiven[box] = true;
        values[box] = sign * reals[index];
    }
}

// The place in the k set of a term of a DirectMatrixAeroK on the point `id` with the component `component`: the force
// or the moment of a lifting box, or of the degree of freedom of an element of a body along z or y. Throws
// SolverError for a point the k set does not have or a component the point does not take.
std::size_t kSetPlaceOf(const MatrixShape& matrix, const AeroBoxes& boxes, std::int32_t id, std::int32_t component)
{
    const std::vector<std::size_t> places = boxes.findAll(id);
    if (places.empty() || boxes.isInterferenceDof(places.front()))
        throw base::SolverError(base::concatenate(
            {labelOf(matrix), ": a term on the point ", std::to_string(id),
             ", which is no AeroLiftingPanel1 box nor slender element of an AeroBody2 of the model (an interference "
             "element carries no load); give the terms on the IDs of the boxes and of the slender elements"}));
    const bool isAlongY = component == SIDE_FORCE_COMPONENT || component == SIDE_MOMENT_COMPONENT;
    const bool isMoment = component == MOMENT_COMPONENT || component == SIDE_MOMENT_COMPONENT;
    if (isAlongY || component == FORCE_COMPONENT || component == MOMENT_COMPONENT)
        for (const std::size_t place : places)
            if ((boxes.isSlenderDof(place) && boxes.slenderDofOf(place).isAlongY) == isAlongY)
                return K_SET_ROWS_PER_BOX * place + (isMoment ? 1 : 0);
    throw base::SolverError(base::concatenate(
        {labelOf(matrix), ": the box ", std::to_string(id), " is given the component ", std::to_string(component),
         ", which it does not have: a box and an element of a body that moves along z take 3 (the force) or 5 (the "
         "moment), an element that moves along y 2 or 6; give one of these"}));
}

// The sign that turns the moment of a component of the k set into the moment that works in the slope of the box (the
// moments of aero::CenterLoads): the component 5 of a box, or of an element of a body that moves along z, is the
// moment about the span s = n × f of the box, which works in the rotation about it, minus the slope (−1); the
// component 6 of an element that moves along y is the moment about z, which is −s for it (+1).
double slopeMomentSignOf(const AeroBoxes& boxes, std::size_t box)
{
    return boxes.isSlenderDof(box) && boxes.slenderDofOf(box).isAlongY ? 1.0 : -1.0;
}

// The values of a force vector on the aerodynamic mesh in the k set (a DirectMatrix of two rows a lifting box and a
// slender degree of freedom of a body, in their order, or a DirectMatrixAeroK by box ID with the components 3 and 5, 2
// and 6 for an element that moves along y), as aero::CenterLoads holds them: `values` has two a box, the force along
// its normal, then the moment that works in its slope (the moment of the component times slopeMomentSignOf).
void readKSetVector(const MatrixShape& matrix, const base::ContractReader* terms, const AeroBoxes& boxes,
                    std::span<double> values)
{
    const std::size_t size = K_SET_ROWS_PER_BOX * boxes.firstInterferenceBox();
    if (matrix.card != DIRECT_MATRIX_CARD && matrix.card != DIRECT_MATRIX_AERO_K_CARD)
        throw base::UnsupportedCardError(base::concatenate(
            {labelOf(matrix), ": expected a DirectMatrix of the k set or a DirectMatrixAeroK of the boxes for ",
             matrix.role, ", found a ", matrix.card, "; give it as a DirectMatrix or a DirectMatrixAeroK"}));
    if (matrix.isComplex)
        throw base::SolverError(base::concatenate(
            {labelOf(matrix), ": expected a real matrix (a static aeroelastic trim is real), found a complex one; "
                              "give it with a real input type"}));
    if (matrix.columnCount != 1)
        throw base::SolverError(base::concatenate(
            {labelOf(matrix), ": expected one column, the loads of the boxes for one state of the trim variables, "
                              "found ",
             std::to_string(matrix.columnCount), " columns; give one column"}));
    const bool isByPosition = matrix.card == DIRECT_MATRIX_CARD;
    if (isByPosition && matrix.rowCount != static_cast<std::int64_t>(size))
        throw base::SolverError(base::concatenate(
            {labelOf(matrix),
             ": expected a column of the k set, two rows a box and a degree of freedom of an element of a body, in the "
             "order of the boxes (",
             std::to_string(size), " rows: the force of each, then its moment), found ",
             std::to_string(matrix.rowCount), " rows; give that size, or a DirectMatrixAeroK by box ID"}));
    const MatrixTerms found = termsOf(terms, matrix);
    if (found.rows.empty())
        return;
    const std::span<const std::int32_t> rows = terms->values<std::int32_t>("row");
    const std::span<const std::int32_t> rowIds = terms->values<std::int32_t>("rowId");
    const std::span<const std::int32_t> rowComponents = terms->values<std::int32_t>("rowComponent");
    const std::span<const double> reals = terms->values<double>("real");
    std::vector<bool> isGiven(size, false); // bounded by the k set
    for (const std::int64_t row : found.rows)
    {
        const auto index = static_cast<std::size_t>(row);
        const std::size_t place = isByPosition ? static_cast<std::size_t>(rows[index])
                                               : kSetPlaceOf(matrix, boxes, rowIds[index], rowComponents[index]);
        if (place >= size)
            throw base::SolverError(base::concatenate({labelOf(matrix), ": a term on the row ",
                                                       std::to_string(place + 1), " beyond the ", std::to_string(size),
                                                       " of the k set; give two rows a box"}));
        const std::size_t box = place / K_SET_ROWS_PER_BOX;
        if (isGiven[place])
            throw base::SolverError(base::concatenate({labelOf(matrix), ": the ", place % 2 == 0 ? "force" : "moment",
                                                       " of the box ", std::to_string(boxes[box].id),
                                                       " is given twice; give each once"}));
        isGiven[place] = true;
        values[place] = place % 2 == 0 ? reals[index] : slopeMomentSignOf(boxes, box) * reals[index];
    }
}

// The stored terms of a AeroWeightingMatrix or AeroWeightingFactor in the k set (two rows a lifting box and a slender
// degree of freedom of a body, in the order of the boxes: its force, then its moment; the interference elements, which
// carry no load, have none); nothing for the identity, which weights nothing.
std::vector<WeightTerm> readWeight(const MatrixShape& matrix, const base::ContractReader* terms,
                                   const AeroBoxes& boxes)
{
    const std::size_t size = K_SET_ROWS_PER_BOX * boxes.firstInterferenceBox();
    if (matrix.card != DIRECT_MATRIX_CARD && matrix.card != DIRECT_MATRIX_AERO_K_CARD)
        throw base::UnsupportedCardError(base::concatenate(
            {labelOf(matrix), ": expected a DirectMatrix of the k set or a DirectMatrixAeroK of the boxes for the "
                              "weighting of the theoretical forces (",
             matrix.role, "), found a ", matrix.card, "; give it as a DirectMatrix or a DirectMatrixAeroK"}));
    if (matrix.isComplex)
        throw base::SolverError(base::concatenate(
            {labelOf(matrix), ": expected a real matrix (a static aeroelastic trim is real), found a complex one; "
                              "give it with a real input type"}));
    const bool isByPosition = matrix.card == DIRECT_MATRIX_CARD;
    if (isByPosition &&
        (matrix.rowCount != static_cast<std::int64_t>(size) || matrix.columnCount != static_cast<std::int64_t>(size)))
        throw base::SolverError(base::concatenate(
            {labelOf(matrix),
             ": expected a square matrix of the k set, two rows a box and a degree of freedom of an element of a body, "
             "in the order of the boxes (",
             std::to_string(size), " rows and columns: the force of each, then its moment), found ",
             std::to_string(matrix.rowCount), " by ", std::to_string(matrix.columnCount),
             "; give that size, or a DirectMatrixAeroK by box ID"}));
    const MatrixTerms found = termsOf(terms, matrix);
    const std::span<const std::int32_t> rows = terms->values<std::int32_t>("row");
    const std::span<const std::int32_t> columns = terms->values<std::int32_t>("column");
    const std::span<const std::int32_t> rowIds = terms->values<std::int32_t>("rowId");
    const std::span<const std::int32_t> rowComponents = terms->values<std::int32_t>("rowComponent");
    const std::span<const std::int32_t> columnIds = terms->values<std::int32_t>("columnId");
    const std::span<const std::int32_t> columnComponents = terms->values<std::int32_t>("columnComponent");
    const std::span<const double> reals = terms->values<double>("real");
    // The position in the k set of a row or a column of a term.
    const auto positionOf = [&](std::int32_t index, std::int32_t id, std::int32_t component) -> std::size_t
    {
        if (isByPosition)
        {
            if (index < 0 || static_cast<std::size_t>(index) >= size)
                throw base::SolverError(base::concatenate(
                    {labelOf(matrix), ": a term on the row or column ", std::to_string(index + 1), " beyond the ",
                     std::to_string(size), " of the k set; give two rows a box"}));
            return static_cast<std::size_t>(index);
        }
        return kSetPlaceOf(matrix, boxes, id, component);
    };
    std::vector<WeightTerm> read;
    for (const std::int64_t row : found.rows)
    {
        const auto index = static_cast<std::size_t>(row);
        const std::size_t r = positionOf(rows[index], rowIds[index], rowComponents[index]);
        const std::size_t c = positionOf(columns[index], columnIds[index], columnComponents[index]);
        read.push_back({r, c, reals[index]});
        if (matrix.formCode == SYMMETRIC_FORM && r != c)
            read.push_back({c, r, reals[index]});
    }
    // The identity: every diagonal term once, each 1.
    std::vector<bool> isOnDiagonal(size, false); // bounded by the k set
    bool isIdentity = read.size() == size;
    for (const WeightTerm& term : read)
    {
        isIdentity = isIdentity && term.row == term.column && term.value == IDENTITY_WEIGHT && !isOnDiagonal[term.row];
        isOnDiagonal[term.row] = true;
    }
    if (isIdentity)
        read.clear();
    else if (read.empty())
        read.push_back({0, 0, 0.0}); // a matrix without a term weights every force to nothing: not the identity
    return read;
}

} // namespace

namespace
{

// The shape of the direct matrix of name `name` in effect (without regard to the case), or nothing.
std::optional<MatrixShape> shapeNamed(const input::ModelSnapshot& snapshot, std::string_view name,
                                      std::string_view purpose)
{
    const auto isSameName = [](std::string_view a, std::string_view b)
    {
        return std::equal(a.begin(), a.end(), b.begin(), b.end(), [](char x, char y)
                          { return std::tolower(static_cast<unsigned char>(x)) ==
                                   std::tolower(static_cast<unsigned char>(y)); });
    };
    if (!snapshot.hasTable(input::TableRole::DirectMatrixShapes))
        return std::nullopt;
    const base::ContractReader& shapes = snapshot.aeroTable(input::TableRole::DirectMatrixShapes);
    for (std::int64_t row = 0; row < shapes.rowCount(); ++row)
    {
        const std::string_view found = shapes.dictionaryTexts("name")[row];
        if (!shapes.booleans("inEffect")[row] || !isSameName(found, name))
            continue;
        const auto index = static_cast<std::size_t>(row);
        return MatrixShape{std::string(found),
                           std::string(shapes.dictionaryTexts("card")[row]),
                           std::string(purpose),
                           shapes.booleans("isComplex")[row],
                           shapes.values<std::int64_t>("rowCount")[index],
                           shapes.values<std::int64_t>("columnCount")[index]};
    }
    return std::nullopt;
}

const base::ContractReader* termsOf(const input::ModelSnapshot& snapshot)
{
    return snapshot.hasTable(input::TableRole::DirectMatrices) ? &snapshot.aeroTable(input::TableRole::DirectMatrices)
                                                               : nullptr;
}

} // namespace

std::vector<double> TrimCorrections::kSetVector(const input::ModelSnapshot& snapshot, const AeroBoxes& boxes,
                                                std::string_view name, std::string_view purpose)
{
    const std::optional<MatrixShape> matrix = shapeNamed(snapshot, name, purpose);
    if (!matrix)
        throw base::SolverError(base::concatenate(
            {purpose, ": expected a DirectMatrix of the k set or a DirectMatrixAeroK of the boxes named ", name,
             ", found none in the model; add the matrix, or correct the name"}));
    std::vector<double> values(K_SET_ROWS_PER_BOX * boxes.size(), 0.0);
    readKSetVector(*matrix, termsOf(snapshot), boxes, values);
    return values;
}

std::vector<double> TrimCorrections::boxVector(const input::ModelSnapshot& snapshot, const AeroBoxes& boxes,
                                               std::string_view name, std::string_view purpose)
{
    const std::optional<MatrixShape> matrix = shapeNamed(snapshot, name, purpose);
    if (!matrix)
        throw base::SolverError(base::concatenate(
            {purpose, ": expected a DirectMatrix of the j set or a DirectMatrixAeroJ of the boxes named ", name,
             ", found none in the model; add the matrix, or correct the name"}));
    std::vector<double> values(boxes.size(), 0.0);
    readVector(*matrix, termsOf(snapshot), boxes, 1.0, values);
    return values;
}

void TrimCorrections::scaleOnBodies(const AeroBoxes& boxes, std::span<double> pressures, std::string_view source)
{
    for (std::size_t j = boxes.liftingCount(); j < pressures.size(); ++j)
    {
        if (pressures[j] == 0.0)
            continue;
        if (boxes.isInterferenceDof(j))
            throw base::SolverError(base::concatenate(
                {source, ": a pressure coefficient is given on the interference element ", std::to_string(boxes[j].id),
                 " of an AeroBody2, which carries no load (its doublets carry the effect of the lifting surfaces on "
                 "the body); give it on the slender elements of the body"}));
        pressures[j] *= boxes.projectedAreaOf(j);
    }
}

TrimCorrections::TrimCorrections(const input::ModelSnapshot& snapshot, const AeroBoxes& boxes,
                                 base::MemoryBudget& budget)
    : m_normalwash(budget, boxes.size(), "DownwashMatrix normalwash"),
      m_pressures(budget, boxes.size(), "AeroPressureMatrix pressures")
{
    if (!snapshot.hasTable(input::TableRole::DirectMatrixShapes))
        return;
    const base::ContractReader& shapes = snapshot.aeroTable(input::TableRole::DirectMatrixShapes);
    const base::ContractReader* terms = snapshot.hasTable(input::TableRole::DirectMatrices)
                                            ? &snapshot.aeroTable(input::TableRole::DirectMatrices)
                                            : nullptr;
    const base::DictionaryView names = shapes.dictionaryTexts("name");
    const base::DictionaryView cards = shapes.dictionaryTexts("card");
    const base::DictionaryView roles = shapes.dictionaryTexts("role", base::NullPolicy::Allow);
    const base::ValidityView hasRole = shapes.validity("role");
    const base::BooleanView isComplex = shapes.booleans("isComplex");
    const base::BooleanView isInEffect = shapes.booleans("inEffect");
    const std::span<const std::int64_t> rowCounts = shapes.values<std::int64_t>("rowCount");
    const std::span<const std::int64_t> columnCounts = shapes.values<std::int64_t>("columnCount");
    for (std::int64_t row = 0; row < shapes.rowCount(); ++row)
    {
        if (!isInEffect[row])
            continue; // a DirectMatrixAeroJ, DirectMatrixAeroJInterference or DirectMatrixAeroK of a name a
                      // DirectMatrix also has: the DirectMatrix takes precedence
        const auto index = static_cast<std::size_t>(row);
        MatrixShape matrix{std::string(names[row]),
                           std::string(cards[row]),
                           hasRole.isValid(row) ? std::string(roles[row]) : std::string(),
                           isComplex[row],
                           rowCounts[index],
                           columnCounts[index],
                           shapes.values<std::int32_t>("formCode")[index]};
        // O_o_Model gives AeroPressureMatrix no role on a DirectMatrixAeroK: a k-set AeroPressureMatrix is ambiguous
        // (the pressure equations act on the j set), so it is named, not guessed.
        if (matrix.role.empty() && matrix.card == DIRECT_MATRIX_AERO_K_CARD && matrix.name == PRESSURE_ROLE)
            throw base::UnsupportedCardError(base::concatenate(
                {labelOf(matrix),
                 ": AeroPressureMatrix as a DirectMatrixAeroK of the k set is not read by this version (the pressure "
                 "correction acts on the j set of the boxes); give AeroPressureMatrix as a DirectMatrix of the j "
                 "set or a DirectMatrixAeroJ of the AeroLiftingPanel1 boxes"}));
        if (matrix.role.empty())
            continue; // a matrix of another name: no solution of O_o_Solver reads it
        if (terms == nullptr)
            throw base::ContractError(
                base::concatenate({labelOf(matrix),
                                   ": the snapshot has the shapes of the direct matrix input but not its terms "
                                   "(directMatricesTable); take the snapshot with both"}));
        if (matrix.role == NORMALWASH_ROLE)
        {
            if (hasNormalwash())
                throw base::SolverError(
                    base::concatenate({labelOf(matrix), ": a second DownwashMatrix in effect beside ",
                                       m_normalwashSource, "; give one"}));
            // DownwashMatrix is a downwash, plus the normal onset flow; O_o_Solver's normalwash is minus it
            // (TrimVariables).
            readVector(matrix, terms, boxes, -1.0, m_normalwash.span());
            m_normalwashSource = labelOf(matrix);
        }
        else if (matrix.role == PRESSURE_ROLE)
        {
            if (hasPressures())
                throw base::SolverError(
                    base::concatenate({labelOf(matrix), ": a second AeroPressureMatrix in effect beside ",
                                       m_pressureSource, "; give one"}));
            readVector(matrix, terms, boxes, 1.0, m_pressures.span());
            m_pressureSource = labelOf(matrix);
            scaleOnBodies(boxes, m_pressures.span(), m_pressureSource);
        }
        else if (matrix.role == WEIGHT_ROLE || matrix.role == WEIGHT_ALIAS_ROLE)
        {
            if (!m_weightSource.empty())
                throw base::SolverError(base::concatenate({labelOf(matrix), ": a second weighting of the theoretical "
                                                                            "forces in effect beside ",
                                                           m_weightSource, "; give one"}));
            m_weightTerms = readWeight(matrix, terms, boxes);
            m_weightSource = labelOf(matrix);
        }
    }
}

} // namespace oos::aero
