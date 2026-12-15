#include "oos/aero/trim/TrimSystem.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/OptimisationError.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/linalg/dense/DenseLu.hpp"
#include "oos/linalg/dense/QuadraticProgram.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>

namespace oos::aero
{

namespace
{

constexpr std::string_view ANGLE_OF_ATTACK = AERODYNAMIC_RIGID_BODY_LABELS[0];
constexpr double INFINITE = std::numeric_limits<double>::infinity();

std::string labelList(const TrimCase& trimCase, const std::vector<std::size_t>& variables)
{
    std::string text;
    for (const std::size_t v : variables)
        text.append(text.empty() ? "" : ", ").append(trimCase.settings[v].label);
    return text.empty() ? std::string("none") : text;
}

std::string nameOf(const TrimCase& trimCase)
{
    return base::concatenate(
        {"AeroTrim ", std::to_string(trimCase.setId), " (subcase ", std::to_string(trimCase.subcase), ")"});
}

// --- The schedules ---------------------------------------------------------------------------------------------------

// A range of the angle of attack on which every schedule is one line; infinite at the two ends of the schedules.
struct AngleInterval
{
    double lower = -INFINITE;
    double upper = INFINITE;

    [[nodiscard]] bool holds(double angle) const noexcept { return angle >= lower && angle <= upper; }
    // An angle inside the interval, to find the line of a schedule on it.
    [[nodiscard]] double sample() const noexcept
    {
        if (std::isfinite(lower) && std::isfinite(upper))
            return 0.5 * (lower + upper);
        if (std::isfinite(lower))
            return lower + 1.0;
        return std::isfinite(upper) ? upper - 1.0 : 0.0;
    }
};

// The intervals between the angles of all the schedules, in increasing order (one unbounded interval without any).
std::vector<AngleInterval> intervalsOf(std::span<const TrimSchedule> schedules)
{
    std::vector<double> angles;
    for (const TrimSchedule& schedule : schedules)
        angles.insert(angles.end(), schedule.angles.begin(), schedule.angles.end());
    std::sort(angles.begin(), angles.end());
    angles.erase(std::unique(angles.begin(), angles.end()), angles.end());
    std::vector<AngleInterval> intervals;
    double lower = -INFINITE;
    for (const double angle : angles)
    {
        intervals.push_back({lower, angle});
        lower = angle;
    }
    intervals.push_back({lower, INFINITE});
    return intervals;
}

// The line of a schedule about `angle`: deflection = intercept + slope·angle, that of the two listed angles around it
// (of the first two, or the last two, beyond the list).
struct ScheduleLine
{
    double intercept = 0.0;
    double slope = 0.0;
};

ScheduleLine lineOf(const TrimSchedule& schedule, double angle)
{
    if (schedule.angles.empty())
        return {schedule.deflections.front(), 0.0};
    std::size_t segment = 0;
    while (segment + 2 < schedule.angles.size() && angle > schedule.angles[segment + 1])
        ++segment;
    const double slope = (schedule.deflections[segment + 1] - schedule.deflections[segment]) /
                         (schedule.angles[segment + 1] - schedule.angles[segment]);
    return {schedule.deflections[segment] - slope * schedule.angles[segment], slope};
}

void checkSchedules(const TrimCase& trimCase, std::span<const TrimSchedule> schedules)
{
    const std::size_t variableCount = trimCase.settings.size();
    std::vector<std::uint8_t> hasSchedule(variableCount, 0);
    for (const TrimSchedule& schedule : schedules)
    {
        const bool hasAngles = !schedule.angles.empty();
        if (schedule.variable >= variableCount || schedule.deflections.empty() ||
            (hasAngles && (schedule.angles.size() < 2 || schedule.angles.size() != schedule.deflections.size())) ||
            !std::is_sorted(schedule.angles.begin(), schedule.angles.end(), std::less_equal<>()))
            throw std::invalid_argument(
                "TrimSystem::solve: a schedule must name a variable of the trim case and give "
                "a deflection at each of two or more increasing angles, or one deflection");
        hasSchedule[schedule.variable] = 1;
    }
    for (std::size_t x = 0; x < variableCount; ++x)
        if (trimCase.settings[x].state == TrimVariableState::Scheduled && hasSchedule[x] == 0)
            throw base::SolverError(base::concatenate(
                {nameOf(trimCase), ": the variable ", trimCase.settings[x].label,
                 " is scheduled, expected an AeroControlSchedule of its AeroControlSurface in the set the subcase "
                 "selects (ControlScheduleSelection), found none; add the card, or fix the variable on the AeroTrim"}));
}

// --- The variables written with the free ones ----------------------------------------------------------------------

// u_x = constants[x] + Σ_f factor(x, f)·u_free[f] for every variable x of the trim case.
struct Dependencies
{
    std::vector<std::size_t> free; // the free variables, increasing
    std::vector<double> constants; // per variable
    std::vector<double> factors;   // variables × free, row-major

    [[nodiscard]] double& factor(std::size_t variable, std::size_t f) noexcept
    {
        return factors[variable * free.size() + f];
    }
    [[nodiscard]] double factor(std::size_t variable, std::size_t f) const noexcept
    {
        return factors[variable * free.size() + f];
    }
};

// The dependencies of the variables of `trimCase`; the scheduled ones on the lines of their schedules about
// `sampleAngle` when the angle of attack is free (at its value when it is fixed, at zero without that variable).
Dependencies dependenciesOf(const TrimCase& trimCase, std::span<const TrimSchedule> schedules, double sampleAngle)
{
    const std::size_t variableCount = trimCase.settings.size();
    Dependencies dependencies;
    for (std::size_t x = 0; x < variableCount; ++x)
        if (trimCase.settings[x].state == TrimVariableState::Free)
            dependencies.free.push_back(x);
    const std::size_t freeCount = dependencies.free.size();
    dependencies.constants.assign(variableCount, 0.0);
    dependencies.factors.assign(variableCount * freeCount, 0.0);
    for (std::size_t x = 0; x < variableCount; ++x)
        if (trimCase.settings[x].state == TrimVariableState::Fixed)
            dependencies.constants[x] = trimCase.settings[x].value;
    for (std::size_t f = 0; f < freeCount; ++f)
        dependencies.factor(dependencies.free[f], f) = 1.0;

    const std::optional<std::size_t> angle = trimCase.find(ANGLE_OF_ATTACK);
    const bool isAngleFree = angle && trimCase.settings[*angle].state == TrimVariableState::Free;
    for (const TrimSchedule& schedule : schedules)
    {
        if (isAngleFree)
        {
            const ScheduleLine line = lineOf(schedule, sampleAngle);
            const auto f = static_cast<std::size_t>(
                std::find(dependencies.free.begin(), dependencies.free.end(), *angle) - dependencies.free.begin());
            dependencies.constants[schedule.variable] = line.intercept;
            dependencies.factor(schedule.variable, f) = line.slope;
            continue;
        }
        const double fixedAngle = angle ? trimCase.settings[*angle].value : 0.0;
        const ScheduleLine line = lineOf(schedule, fixedAngle);
        dependencies.constants[schedule.variable] = line.intercept + line.slope * fixedAngle;
    }
    // The linked variables last: their independent ones may be scheduled.
    for (const AeroLink& link : trimCase.links)
    {
        const std::size_t dependent = *trimCase.find(link.dependent);
        for (const LinkTerm& term : link.terms)
        {
            const std::size_t independent = *trimCase.find(term.label);
            dependencies.constants[dependent] -= term.coefficient * dependencies.constants[independent];
            for (std::size_t f = 0; f < freeCount; ++f)
                dependencies.factor(dependent, f) -= term.coefficient * dependencies.factor(independent, f);
        }
    }
    return dependencies;
}

std::vector<double> valuesOf(const Dependencies& dependencies, std::span<const double> freeValues)
{
    std::vector<double> values = dependencies.constants;
    for (std::size_t x = 0; x < values.size(); ++x)
        for (std::size_t f = 0; f < freeValues.size(); ++f)
            values[x] += dependencies.factor(x, f) * freeValues[f];
    return values;
}

// --- The equations in the free variables -----------------------------------------------------------------------------

// Â·u_F = rhs: Â = A·D (r × free), rhs = −(A·c + b), each row divided by its largest magnitude in Â.
struct ReducedEquations
{
    linalg::DenseMatrix matrix;
    std::vector<double> rhs;
};

ReducedEquations reduce(const linalg::DenseMatrix& equations, std::span<const double> constant,
                        const Dependencies& dependencies, base::MemoryBudget& budget)
{
    const std::size_t rows = equations.rows();
    const std::size_t freeCount = dependencies.free.size();
    ReducedEquations reduced{linalg::DenseMatrix(budget, rows, freeCount, "trim equations"),
                             std::vector<double>(rows, 0.0)};
    for (std::size_t k = 0; k < rows; ++k)
    {
        double sum = constant.empty() ? 0.0 : constant[k];
        for (std::size_t x = 0; x < equations.columns(); ++x)
        {
            sum += equations(k, x) * dependencies.constants[x];
            for (std::size_t f = 0; f < freeCount; ++f)
                reduced.matrix(k, f) += equations(k, x) * dependencies.factor(x, f);
        }
        double largest = 0.0;
        for (std::size_t f = 0; f < freeCount; ++f)
            largest = std::max(largest, std::abs(reduced.matrix(k, f)));
        const double scale = largest > 0.0 ? 1.0 / largest : 1.0;
        for (std::size_t f = 0; f < freeCount; ++f)
            reduced.matrix(k, f) *= scale;
        reduced.rhs[k] = -scale * sum;
    }
    return reduced;
}

[[noreturn]] void throwSingular(const TrimCase& trimCase, const std::vector<std::size_t>& free)
{
    throw base::SolverError(base::concatenate(
        {nameOf(trimCase), ": the free trim variables (", labelList(trimCase, free),
         ") cannot balance the supported rigid-body motions (the trim equations are singular: a variable "
         "without aerodynamic or inertial effect on them, or two with the same, or a FreeBodySupport DOF "
         "holding a "
         "motion none of them acts on); fix one of them on the AeroTrim, or free another, or support the "
         "motions the free variables balance"}));
}

// As many free variables as equations: the LU solve of the system with its columns scaled too.
std::vector<double> solveSquare(const TrimCase& trimCase, const Dependencies& dependencies,
                                const ReducedEquations& reduced, base::MemoryBudget& budget)
{
    const std::size_t rows = reduced.rhs.size();
    std::vector<double> columnScale(rows, 0.0);
    linalg::DenseMatrix system(budget, rows, rows, "trim system");
    linalg::DenseMatrix rightHandSide(budget, rows, 1, "trim right-hand side");
    for (std::size_t f = 0; f < rows; ++f)
    {
        for (std::size_t k = 0; k < rows; ++k)
            columnScale[f] = std::max(columnScale[f], std::abs(reduced.matrix(k, f)));
        columnScale[f] = columnScale[f] > 0.0 ? 1.0 / columnScale[f] : 1.0;
        for (std::size_t k = 0; k < rows; ++k)
            system(k, f) = reduced.matrix(k, f) * columnScale[f];
    }
    for (std::size_t k = 0; k < rows; ++k)
        rightHandSide(k, 0) = reduced.rhs[k];
    const linalg::DenseLu factor(std::move(system), budget);
    if (factor.isSingular() || factor.pivotRatio() < TrimSystem::SINGULAR_PIVOT_RATIO)
        throwSingular(trimCase, dependencies.free);
    factor.solve(rightHandSide.view());
    std::vector<double> freeValues(rows, 0.0);
    for (std::size_t f = 0; f < rows; ++f)
        freeValues[f] = rightHandSide(f, 0) * columnScale[f];
    return freeValues;
}

// --- The redundant trim ----------------------------------------------------------------------------------------------

// The weight of each variable in the objective of a redundant trim: that of the limits, or 1 for every control surface
// without them.
std::vector<double> weightsOf(const TrimCase& trimCase, const TrimLimits* limits)
{
    if (limits != nullptr)
        return limits->weights;
    std::vector<double> weights(trimCase.settings.size(), 0.0);
    for (std::size_t x = 0; x < weights.size(); ++x)
        if (trimCase.settings[x].kind == TrimVariableKind::ControlSurface)
            weights[x] = 1.0;
    return weights;
}

// The free variables once the equations are used: u_F = offsets + map·y, y the values of the variables the equations
// leave to choose (map: free × chosen, row-major).
struct Elimination
{
    std::vector<std::size_t> chosen; // positions among the free variables
    std::vector<double> offsets;
    std::vector<double> map;
};

// Gauss-Jordan elimination of the equations with complete pivoting: each step takes the largest term left as its
// pivot, among the columns of the variables without weight while there are some (so that every one of them is
// eliminated: nothing would choose its value), then among the others.
Elimination eliminate(const TrimCase& trimCase, const Dependencies& dependencies, ReducedEquations& reduced,
                      std::span<const double> weights)
{
    const std::size_t rows = reduced.rhs.size();
    const std::size_t freeCount = dependencies.free.size();
    linalg::DenseMatrix& a = reduced.matrix;
    std::vector<double>& b = reduced.rhs;
    std::vector<std::size_t> unweighted;
    for (std::size_t f = 0; f < freeCount; ++f)
        if (weights[dependencies.free[f]] == 0.0)
            unweighted.push_back(dependencies.free[f]);
    if (unweighted.size() > rows)
        throw base::SolverError(base::concatenate(
            {nameOf(trimCase),
             ": expected at most as many free variables that are not control surfaces as supported "
             "DOFs (",
             std::to_string(rows), "), found ", std::to_string(unweighted.size()), " (",
             labelList(trimCase, unweighted),
             "): a trim with more free variables than equations chooses the smallest deflections of its control "
             "surfaces, and nothing would choose the others; fix some of them on the AeroTrim"}));

    std::vector<std::size_t> pivotColumn(rows, 0);
    std::vector<std::uint8_t> isEliminated(freeCount, 0);
    for (std::size_t step = 0; step < rows; ++step)
    {
        const bool amongUnweighted = step < unweighted.size();
        std::size_t pivotRow = step;
        std::size_t column = freeCount;
        double largest = 0.0;
        for (std::size_t f = 0; f < freeCount; ++f)
        {
            if (isEliminated[f] != 0 || (weights[dependencies.free[f]] == 0.0) != amongUnweighted)
                continue;
            for (std::size_t k = step; k < rows; ++k)
                if (std::abs(a(k, f)) > largest)
                {
                    largest = std::abs(a(k, f));
                    pivotRow = k;
                    column = f;
                }
        }
        if (column == freeCount || largest < TrimSystem::SINGULAR_PIVOT_RATIO)
            throwSingular(trimCase, dependencies.free);
        for (std::size_t f = 0; f < freeCount; ++f)
            std::swap(a(step, f), a(pivotRow, f));
        std::swap(b[step], b[pivotRow]);
        const double pivot = a(step, column);
        for (std::size_t f = 0; f < freeCount; ++f)
            a(step, f) /= pivot;
        b[step] /= pivot;
        for (std::size_t k = 0; k < rows; ++k)
        {
            const double factor = a(k, column);
            if (k == step || factor == 0.0)
                continue;
            for (std::size_t f = 0; f < freeCount; ++f)
                a(k, f) -= factor * a(step, f);
            b[k] -= factor * b[step];
        }
        pivotColumn[step] = column;
        isEliminated[column] = 1;
    }

    // An eliminated variable is its row: b − Σ a·y; a chosen one is itself.
    Elimination elimination;
    for (std::size_t f = 0; f < freeCount; ++f)
        if (isEliminated[f] == 0)
            elimination.chosen.push_back(f);
    const std::size_t chosenCount = elimination.chosen.size();
    elimination.offsets.assign(freeCount, 0.0);
    elimination.map.assign(freeCount * chosenCount, 0.0);
    for (std::size_t c = 0; c < chosenCount; ++c)
        elimination.map[elimination.chosen[c] * chosenCount + c] = 1.0;
    for (std::size_t step = 0; step < rows; ++step)
    {
        elimination.offsets[pivotColumn[step]] = b[step];
        for (std::size_t c = 0; c < chosenCount; ++c)
            elimination.map[pivotColumn[step] * chosenCount + c] = -a(step, elimination.chosen[c]);
    }
    return elimination;
}

// The inequality rows C·y >= d of a quadratic program, each scaled to a normal of length 1, with the name of what it
// bounds.
struct InequalityRows
{
    std::size_t width = 0;
    std::vector<double> normals; // row-major
    std::vector<double> bounds;
    std::vector<std::string> names;

    // normal·y >= bound. A row without a normal bounds nothing that y changes: false when it is violated as it is.
    [[nodiscard]] bool add(std::span<const double> normal, double sign, double bound, const std::string& name)
    {
        double length = 0.0;
        for (const double term : normal)
            length = std::max(length, std::abs(term));
        if (length == 0.0)
            return bound <= 0.0;
        for (const double term : normal)
            normals.push_back(sign * term / length);
        bounds.push_back(bound / length);
        names.push_back(name);
        return true;
    }
};

[[noreturn]] void throwInfeasible(const TrimCase& trimCase, const std::string& what)
{
    throw base::SolverError(
        base::concatenate({nameOf(trimCase),
                           ": no value of the free variables balances the supported rigid-body "
                           "motions within the limits (",
                           what, "); widen the limits, free another control surface, or change the flight condition"}));
}

// More free variables than equations: the smallest weighted deflections within the limits.
std::vector<double> solveRedundant(const TrimCase& trimCase, const Dependencies& dependencies,
                                   ReducedEquations& reduced, const TrimLimits* limits, base::MemoryBudget& budget,
                                   std::vector<std::string>& atLimit)
{
    const std::vector<double> weights = weightsOf(trimCase, limits);
    const Elimination elimination = eliminate(trimCase, dependencies, reduced, weights);
    const std::size_t variableCount = trimCase.settings.size();
    const std::size_t freeCount = dependencies.free.size();
    const std::size_t n = elimination.chosen.size();

    // Every variable with the chosen ones: u = start + rates·y (rates: variables × n, row-major).
    std::vector<double> start = dependencies.constants;
    std::vector<double> rates(variableCount * n, 0.0);
    for (std::size_t x = 0; x < variableCount; ++x)
        for (std::size_t f = 0; f < freeCount; ++f)
        {
            const double factor = dependencies.factor(x, f);
            if (factor == 0.0)
                continue;
            start[x] += factor * elimination.offsets[f];
            for (std::size_t c = 0; c < n; ++c)
                rates[x * n + c] += factor * elimination.map[f * n + c];
        }
    const auto rateOf = [&](std::size_t x) { return std::span<const double>(rates.data() + x * n, n); };

    // The objective ½·Σ w·(start + rates·y)²: G = Σ w·ratesᵀ·rates, a = Σ w·start·rates.
    std::vector<double> hessian(n * n, 0.0);
    std::vector<double> linear(n, 0.0);
    for (std::size_t x = 0; x < variableCount; ++x)
    {
        if (weights[x] == 0.0)
            continue;
        const std::span<const double> rate = rateOf(x);
        for (std::size_t i = 0; i < n; ++i)
        {
            linear[i] += weights[x] * start[x] * rate[i];
            for (std::size_t j = 0; j < n; ++j)
                hessian[i * n + j] += weights[x] * rate[i] * rate[j];
        }
    }

    // The limits: of the variables that the chosen ones move, and of the rows.
    InequalityRows rows;
    rows.width = n;
    if (limits != nullptr)
    {
        for (std::size_t x = 0; x < variableCount; ++x)
        {
            const std::string& label = trimCase.settings[x].label;
            const std::span<const double> rate = rateOf(x);
            const bool isMoved = std::any_of(rate.begin(), rate.end(), [](double term) { return term != 0.0; });
            if (!isMoved)
                continue;
            if (std::isfinite(limits->lower[x]))
                (void)rows.add(rate, 1.0, limits->lower[x] - start[x], label);
            if (std::isfinite(limits->upper[x]))
                (void)rows.add(rate, -1.0, start[x] - limits->upper[x], label);
        }
        std::vector<double> normal(n, 0.0);
        for (std::size_t i = 0; i < limits->rowOffsets.size(); ++i)
        {
            double value = limits->rowOffsets[i];
            std::fill(normal.begin(), normal.end(), 0.0);
            for (std::size_t x = 0; x < variableCount; ++x)
            {
                value += limits->rows(i, x) * start[x];
                for (std::size_t c = 0; c < n; ++c)
                    normal[c] += limits->rows(i, x) * rates[x * n + c];
            }
            const bool isLowerMet = !std::isfinite(limits->rowLower[i]) ||
                                    rows.add(normal, 1.0, limits->rowLower[i] - value, limits->rowNames[i]);
            const bool isUpperMet = !std::isfinite(limits->rowUpper[i]) ||
                                    rows.add(normal, -1.0, value - limits->rowUpper[i], limits->rowNames[i]);
            if (!isLowerMet || !isUpperMet)
                throwInfeasible(trimCase, base::concatenate({limits->rowNames[i],
                                                             " is beyond its limit whatever the "
                                                             "free variables"}));
        }
    }

    linalg::QuadraticProgramSolution solution;
    try
    {
        solution = linalg::QuadraticProgram::solve(hessian, linear, rows.normals, rows.bounds, budget);
    }
    catch (const base::OptimisationError&)
    {
        // The weighted variables left to choose make the objective strictly convex: this is a rounding of a nearly
        // singular set of equations.
        throwSingular(trimCase, dependencies.free);
    }
    if (solution.status != linalg::QuadraticProgramStatus::Optimal)
        throwInfeasible(trimCase, "the position limits of the control surfaces and their hinge moment limits");
    for (const std::size_t row : solution.active)
        if (std::find(atLimit.begin(), atLimit.end(), rows.names[row]) == atLimit.end())
            atLimit.push_back(rows.names[row]);

    std::vector<double> freeValues = elimination.offsets;
    for (std::size_t f = 0; f < freeCount; ++f)
        for (std::size_t c = 0; c < n; ++c)
            freeValues[f] += elimination.map[f * n + c] * solution.x[c];
    return freeValues;
}

// More free variables than equations, the control surfaces along given directions (TrimLimits::directions): the free
// variables without weight and the one factor t of the surfaces solve the equations, a square system. The limits are
// held: while the solution passes some, the one passed the most (by the fraction of the width of its range, or of 1 for
// a one-sided limit) is held at the limit it passes and the system is solved again. A control surface beyond a position
// limit is fixed there, and the others move along their directions. A hinge moment beyond its limit is one more
// equation, and the surfaces move along one more direction with a factor of its own: W⁻¹·h, h the rates of that hinge
// moment in the surfaces and W the weights of the objective (1/δ_max²), the change of smallest weighted size that
// moves it (the stationary point of ½·uᵀ·W·u under the equations: u = W⁻¹·Σ λ_i·a_i). Each limit held takes one
// degree of freedom from the surfaces: when none is left, no trim is within the limits. The limits held are added to
// `atLimit`.
std::vector<double> solveAlongDirections(const TrimCase& trimCase, const Dependencies& dependencies,
                                         const ReducedEquations& reduced, const TrimLimits& limits,
                                         base::MemoryBudget& budget, std::vector<std::string>& atLimit)
{
    const std::size_t rows = reduced.rhs.size();
    const std::size_t freeCount = dependencies.free.size();
    std::vector<std::size_t> plain; // the free variables without weight, by their place among the free ones
    for (std::size_t f = 0; f < freeCount; ++f)
        if (limits.weights[dependencies.free[f]] == 0.0)
            plain.push_back(f);
    if (plain.size() + 1 != rows)
        throw base::SolverError(
            base::concatenate({nameOf(trimCase),
                               ": the model parameter TrimRedundantRule RollMoment moves the free control surfaces "
                               "together, which leaves one equation to them; expected ",
                               std::to_string(rows - 1), " free variable(s) that are not control surfaces for the ",
                               std::to_string(rows), " supported DOF(s), found ", std::to_string(plain.size()),
                               "; fix variables on the AeroTrim, or remove the parameter"}));

    // Each limited row (hinge moment) in the free variables: its rates and its value when they are zero.
    const std::size_t rowCount = limits.rowNames.size();
    std::vector<double> rowRates(rowCount * freeCount, 0.0);
    std::vector<double> rowConstants(limits.rowOffsets.begin(), limits.rowOffsets.end());
    for (std::size_t i = 0; i < rowCount; ++i)
        for (std::size_t x = 0; x < limits.rows.columns(); ++x)
        {
            rowConstants[i] += limits.rows(i, x) * dependencies.constants[x];
            for (std::size_t f = 0; f < freeCount; ++f)
                rowRates[i * freeCount + f] += limits.rows(i, x) * dependencies.factor(x, f);
        }
    const auto rowValueOf = [&](std::size_t i, std::span<const double> freeValues)
    {
        double value = rowConstants[i];
        for (std::size_t f = 0; f < freeCount; ++f)
            value += rowRates[i * freeCount + f] * freeValues[f];
        return value;
    };
    // How far a value is beyond [low, high], as a fraction of the width of the range (of 1 for a one-sided one); zero
    // within it. The bound it passes in `bound`.
    const auto excessOf = [](double value, double low, double high, double& bound)
    {
        const double width = std::isfinite(low) && std::isfinite(high) ? std::max(high - low, 1.0e-300) : 1.0;
        if (value < low)
        {
            bound = low;
            return (low - value) / width;
        }
        if (value > high)
        {
            bound = high;
            return (value - high) / width;
        }
        return 0.0;
    };

    std::vector<std::uint8_t> isMoving(freeCount, 0); // the surfaces that move along the directions
    for (std::size_t f = 0; f < freeCount; ++f)
        isMoving[f] = limits.weights[dependencies.free[f]] != 0.0 ? 1 : 0;
    std::vector<double> fixedValues(freeCount, 0.0); // the surfaces held at a position limit, at it
    std::vector<std::size_t> heldRows;               // the rows held at a limit, and their values
    std::vector<double> heldValues;
    for (;;)
    {
        const bool anyMoving = std::any_of(isMoving.begin(), isMoving.end(), [](std::uint8_t flag) { return flag; });
        if (!anyMoving)
            throwInfeasible(trimCase,
                            "the control surfaces held at their limits leave none to balance the "
                            "supported motions");
        // The moves of the surfaces: along the directions, then along W⁻¹·h of each row held.
        std::vector<std::vector<double>> moves(1 + heldRows.size(), std::vector<double>(freeCount, 0.0));
        for (std::size_t f = 0; f < freeCount; ++f)
        {
            if (isMoving[f] == 0)
                continue;
            const std::size_t x = dependencies.free[f];
            moves[0][f] = limits.directions[x];
            for (std::size_t h = 0; h < heldRows.size(); ++h)
                moves[1 + h][f] = rowRates[heldRows[h] * freeCount + f] / limits.weights[x];
        }
        // The square system: the plain variables and a factor per move; the equations, then the rows held, each row
        // divided by its largest magnitude.
        const std::size_t size = rows + heldRows.size();
        ReducedEquations square{linalg::DenseMatrix(budget, size, size, "trim equations along directions"),
                                std::vector<double>(size, 0.0)};
        const auto fillRow = [&](std::size_t k, const auto& rateOf, double target)
        {
            for (std::size_t f = 0; f < freeCount; ++f)
                if (isMoving[f] == 0 && limits.weights[dependencies.free[f]] != 0.0)
                    target -= rateOf(f) * fixedValues[f];
            for (std::size_t c = 0; c < plain.size(); ++c)
                square.matrix(k, c) = rateOf(plain[c]);
            for (std::size_t move = 0; move < moves.size(); ++move)
                for (std::size_t f = 0; f < freeCount; ++f)
                    square.matrix(k, plain.size() + move) += rateOf(f) * moves[move][f];
            double largest = 0.0;
            for (std::size_t c = 0; c < size; ++c)
                largest = std::max(largest, std::abs(square.matrix(k, c)));
            const double scale = largest > 0.0 ? 1.0 / largest : 1.0;
            for (std::size_t c = 0; c < size; ++c)
                square.matrix(k, c) *= scale;
            square.rhs[k] = scale * target;
        };
        for (std::size_t k = 0; k < rows; ++k)
            fillRow(k, [&](std::size_t f) { return reduced.matrix(k, f); }, reduced.rhs[k]);
        for (std::size_t h = 0; h < heldRows.size(); ++h)
        {
            const std::size_t i = heldRows[h];
            fillRow(
                rows + h, [&](std::size_t f) { return rowRates[i * freeCount + f]; }, heldValues[h] - rowConstants[i]);
        }
        const std::vector<double> solved = solveSquare(trimCase, dependencies, square, budget);
        std::vector<double> freeValues(freeCount, 0.0);
        for (std::size_t c = 0; c < plain.size(); ++c)
            freeValues[plain[c]] = solved[c];
        for (std::size_t f = 0; f < freeCount; ++f)
        {
            if (limits.weights[dependencies.free[f]] == 0.0)
                continue;
            if (isMoving[f] == 0)
            {
                freeValues[f] = fixedValues[f];
                continue;
            }
            for (std::size_t move = 0; move < moves.size(); ++move)
                freeValues[f] += solved[plain.size() + move] * moves[move][f];
        }

        // The limit passed the most: of a moving surface, or of a row not held.
        const std::vector<double> values = valuesOf(dependencies, freeValues);
        double worst = TrimSystem::LIMIT_TOLERANCE;
        std::size_t worstSurface = freeCount;
        std::size_t worstRow = rowCount;
        double worstBound = 0.0;
        for (std::size_t f = 0; f < freeCount; ++f)
        {
            if (isMoving[f] == 0)
                continue;
            const std::size_t x = dependencies.free[f];
            double bound = 0.0;
            const double excess = excessOf(values[x], limits.lower[x], limits.upper[x], bound);
            if (excess > worst)
            {
                worst = excess;
                worstSurface = f;
                worstRow = rowCount;
                worstBound = bound;
            }
        }
        for (std::size_t i = 0; i < rowCount; ++i)
        {
            if (std::find(heldRows.begin(), heldRows.end(), i) != heldRows.end())
                continue;
            double bound = 0.0;
            const double excess = excessOf(rowValueOf(i, freeValues), limits.rowLower[i], limits.rowUpper[i], bound);
            if (excess > worst)
            {
                worst = excess;
                worstSurface = freeCount;
                worstRow = i;
                worstBound = bound;
            }
        }
        if (worstSurface == freeCount && worstRow == rowCount)
            return freeValues;
        if (worstSurface != freeCount)
        {
            isMoving[worstSurface] = 0;
            fixedValues[worstSurface] = worstBound;
            atLimit.push_back(trimCase.settings[dependencies.free[worstSurface]].label);
        }
        else
        {
            heldRows.push_back(worstRow);
            heldValues.push_back(worstBound);
            atLimit.push_back(limits.rowNames[worstRow]);
        }
    }
}

// --- One solve on the lines of the schedules about an angle --------------------------------------------------------

struct IntervalSolution
{
    std::vector<double> values;
    bool isRedundant = false;
    std::vector<std::string> atLimit;
};

IntervalSolution solveAbout(const TrimCase& trimCase, const TrimSystemInputs& inputs, double sampleAngle,
                            base::MemoryBudget& budget)
{
    const Dependencies dependencies = dependenciesOf(trimCase, inputs.schedules, sampleAngle);
    const std::size_t rows = inputs.equations->rows();
    const std::size_t freeCount = dependencies.free.size();
    if (freeCount < rows)
        throw base::SolverError(base::concatenate(
            {nameOf(trimCase),
             ": expected at least as many free trim variables as supported DOFs (FreeBodySupport, "
             "FreeBodySupportSet: ",
             std::to_string(rows), "), found ", std::to_string(freeCount), " (", labelList(trimCase, dependencies.free),
             "); free variables on the AeroTrim, or change the FreeBodySupport"}));
    IntervalSolution solution;
    solution.isRedundant = freeCount > rows;
    std::vector<double> freeValues;
    if (freeCount > 0)
    {
        ReducedEquations reduced = reduce(*inputs.equations, inputs.constant, dependencies, budget);
        const bool followsDirections =
            solution.isRedundant && inputs.limits != nullptr && !inputs.limits->directions.empty();
        if (followsDirections)
            freeValues =
                solveAlongDirections(trimCase, dependencies, reduced, *inputs.limits, budget, solution.atLimit);
        else if (solution.isRedundant)
            freeValues = solveRedundant(trimCase, dependencies, reduced, inputs.limits, budget, solution.atLimit);
        else
            freeValues = solveSquare(trimCase, dependencies, reduced, budget);
    }
    solution.values = valuesOf(dependencies, freeValues);
    return solution;
}

} // namespace

TrimSystemSolution TrimSystem::solve(const TrimCase& trimCase, const TrimSystemInputs& inputs,
                                     base::MemoryBudget& budget)
{
    if (inputs.equations == nullptr)
        throw std::invalid_argument("TrimSystem::solve: expected the trim equations, found none");
    const std::size_t rows = inputs.equations->rows();
    const std::size_t variableCount = trimCase.settings.size();
    if (inputs.equations->columns() != variableCount || (!inputs.constant.empty() && inputs.constant.size() != rows))
        throw std::invalid_argument(
            base::concatenate({"TrimSystem::solve: expected ", std::to_string(variableCount), " columns and ",
                               std::to_string(rows), " constants, found ", std::to_string(inputs.equations->columns()),
                               " and ", std::to_string(inputs.constant.size())}));
    if (inputs.limits != nullptr &&
        (inputs.limits->lower.size() != variableCount || inputs.limits->upper.size() != variableCount ||
         inputs.limits->weights.size() != variableCount ||
         (!inputs.limits->directions.empty() && inputs.limits->directions.size() != variableCount)))
        throw std::invalid_argument(
            "TrimSystem::solve: expected a limit and a weight per variable of the trim case, and a direction each when "
            "the directions are given");
    checkSchedules(trimCase, inputs.schedules);

    // Whether the scheduled deflections follow an angle of attack that the trim solves for.
    const std::optional<std::size_t> angle = trimCase.find(ANGLE_OF_ATTACK);
    const bool hasAngleSchedules = std::any_of(inputs.schedules.begin(), inputs.schedules.end(),
                                               [](const TrimSchedule& schedule) { return !schedule.angles.empty(); });
    if (hasAngleSchedules && angle &&
        (trimCase.settings[*angle].state == TrimVariableState::Linked ||
         trimCase.settings[*angle].state == TrimVariableState::Scheduled))
        throw base::SolverError(
            base::concatenate({nameOf(trimCase),
                               ": the angle of attack is linked or scheduled, and control surfaces are scheduled on "
                               "it: expected it free or fixed; fix it or free it on the AeroTrim"}));
    const bool walksIntervals =
        hasAngleSchedules && angle && trimCase.settings[*angle].state == TrimVariableState::Free;

    IntervalSolution found;
    if (!walksIntervals)
        found = solveAbout(trimCase, inputs, 0.0, budget);
    else
    {
        // From the interval of α = 0 to the one of the α found, until the α found is in the interval it was solved
        // on; then every interval in turn.
        const std::vector<AngleInterval> intervals = intervalsOf(inputs.schedules);
        const auto intervalOf = [&](double value)
        {
            for (std::size_t i = 0; i < intervals.size(); ++i)
                if (intervals[i].holds(value))
                    return i;
            return intervals.size() - 1;
        };
        std::vector<std::uint8_t> isTried(intervals.size(), 0);
        std::optional<std::size_t> current = intervalOf(0.0);
        bool isConsistent = false;
        while (current && !isConsistent)
        {
            isTried[*current] = 1;
            found = solveAbout(trimCase, inputs, intervals[*current].sample(), budget);
            const double solved = found.values[*angle];
            isConsistent = std::isfinite(solved) && intervals[*current].holds(solved);
            if (isConsistent)
                break;
            const std::size_t next = std::isfinite(solved) ? intervalOf(solved) : *current;
            current.reset();
            if (isTried[next] == 0)
                current = next;
            else
                for (std::size_t i = 0; i < intervals.size() && !current; ++i)
                    if (isTried[i] == 0)
                        current = i;
        }
        if (!isConsistent)
            throw base::SolverError(
                base::concatenate({nameOf(trimCase),
                                   ": no angle of attack balances the supported rigid-body motions with the "
                                   "scheduled control surfaces (on each range of their AeroControlSchedule the trim "
                                   "gives an angle outside it); check the schedules, or fix the angle of attack"}));
    }

    TrimSystemSolution solution;
    solution.values = std::move(found.values);
    solution.isRedundant = found.isRedundant;
    solution.atLimit = std::move(found.atLimit);
    const double finalAngle = angle ? solution.values[*angle] : 0.0;
    for (const TrimSchedule& schedule : inputs.schedules)
        if (!schedule.angles.empty() && (finalAngle < schedule.angles.front() || finalAngle > schedule.angles.back()))
            solution.extrapolated.push_back(trimCase.settings[schedule.variable].label);
    return solution;
}

TrimSchedule TrimSchedule::tangentAt(double angle) const
{
    TrimSchedule tangent;
    tangent.variable = variable;
    if (angles.empty())
    {
        tangent.deflections = {0.0};
        return tangent;
    }
    tangent.angles = {0.0, 1.0};
    tangent.deflections = {0.0, lineOf(*this, angle).slope};
    return tangent;
}

std::vector<double> TrimSystem::solve(const TrimCase& trimCase, const linalg::DenseMatrix& equations,
                                      std::span<const double> constant, base::MemoryBudget& budget)
{
    TrimSystemInputs inputs;
    inputs.equations = &equations;
    inputs.constant = constant;
    return solve(trimCase, inputs, budget).values;
}

} // namespace oos::aero
