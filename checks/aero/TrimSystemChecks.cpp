// The checks of the trim system (aero::TrimSystem) on equations written by hand, whose solutions are closed forms: a
// control surface scheduled on the angle of attack, and a trim with more free control surfaces than equations.

#include "CheckRunner.hpp"
#include "oos/aero/trim/TrimCase.hpp"
#include "oos/aero/trim/TrimSystem.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/dense/DenseMatrix.hpp"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

using oos::aero::TrimCase;
using oos::aero::TrimLimits;
using oos::aero::TrimSchedule;
using oos::aero::TrimSetting;
using oos::aero::TrimSystem;
using oos::aero::TrimSystemInputs;
using oos::aero::TrimSystemSolution;
using oos::aero::TrimVariableKind;
using oos::aero::TrimVariableState;
using oos::linalg::DenseMatrix;

namespace
{

constexpr std::uint64_t BUDGET_BYTES = std::uint64_t{1} << 24;
constexpr double EXACT = 1.0e-12;

TrimSetting setting(const char* label, TrimVariableKind kind, TrimVariableState state, double value = 0.0)
{
    return {label, kind, state, value};
}

// One equation Σ coefficients·u + constant = 0 of the variables of `trimCase`.
struct OneEquation
{
    OneEquation(oos::base::MemoryBudget& budget, const std::vector<double>& coefficients, double constantTerm)
        : matrix(budget, 1, coefficients.size(), "check equation"), constant{constantTerm}
    {
        for (std::size_t x = 0; x < coefficients.size(); ++x)
            matrix(0, x) = coefficients[x];
    }

    [[nodiscard]] TrimSystemInputs inputs() const
    {
        TrimSystemInputs result;
        result.equations = &matrix;
        result.constant = constant;
        return result;
    }

    DenseMatrix matrix;
    std::vector<double> constant;
};

// The limits of two control surfaces after one variable that is none: ±first and ±second, their weights 1 / limit².
TrimLimits limitsOf(double first, double second)
{
    TrimLimits limits;
    limits.lower = {-TrimLimits::NONE, -first, -second};
    limits.upper = {TrimLimits::NONE, first, second};
    limits.weights = {0.0, 1.0 / (first * first), 1.0 / (second * second)};
    return limits;
}

template <typename Call>
bool throwsSolverError(Call call)
{
    try
    {
        call();
    }
    catch (const oos::base::SolverError&)
    {
        return true;
    }
    return false;
}

} // namespace

CHECK_CASE("trim system: a scheduled control surface follows the angle of attack the trim finds")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    TrimCase trimCase;
    trimCase.settings = {setting("AngleOfAttack", TrimVariableKind::RigidBody, TrimVariableState::Free),
                         setting("FLAP", TrimVariableKind::ControlSurface, TrimVariableState::Scheduled)};
    // δ(α): 0 at 0, 0.1 at 0.2, 0.5 at 0.4: δ = 0.5·α then 2·α − 0.3.
    const std::vector<TrimSchedule> schedules{{1, {0.0, 0.2, 0.4}, {0.0, 0.1, 0.5}}};

    // 2·α + δ = 1: on the first range α = 0.4, outside it; on the second 4·α − 0.3 = 1, α = 0.325, inside.
    const OneEquation inside(budget, {2.0, 1.0}, -1.0);
    TrimSystemInputs inputs = inside.inputs();
    inputs.schedules = schedules;
    const TrimSystemSolution found = TrimSystem::solve(trimCase, inputs, budget);
    runner.expectNear(found.values[0], 0.325, EXACT, "the angle of attack");
    runner.expectNear(found.values[1], 0.35, EXACT, "the scheduled deflection");
    runner.expect(found.extrapolated.empty() && !found.isRedundant, "inside the schedule, not redundant");

    // 2·α + δ = 3: beyond the last angle the last line goes on, 4·α − 0.3 = 3, α = 0.825, and the solution says so.
    const OneEquation beyond(budget, {2.0, 1.0}, -3.0);
    inputs = beyond.inputs();
    inputs.schedules = schedules;
    const TrimSystemSolution extrapolated = TrimSystem::solve(trimCase, inputs, budget);
    runner.expectNear(extrapolated.values[0], 0.825, EXACT, "the angle of attack beyond the schedule");
    runner.expectNear(extrapolated.values[1], 1.35, EXACT, "the deflection on the last line");
    runner.expect(extrapolated.extrapolated == std::vector<std::string>{"FLAP"}, "the extrapolated surface is named");

    // A fixed angle of attack: the deflection is read at its value, nothing is solved.
    trimCase.settings[0] = setting("AngleOfAttack", TrimVariableKind::RigidBody, TrimVariableState::Fixed, 0.1);
    const DenseMatrix noEquation(budget, 0, 2, "no equation");
    TrimSystemInputs fixedInputs;
    fixedInputs.equations = &noEquation;
    fixedInputs.schedules = schedules;
    runner.expectNear(TrimSystem::solve(trimCase, fixedInputs, budget).values[1], 0.05, EXACT,
                      "the deflection at a fixed angle of attack");

    // A scheduled variable without its schedule is refused.
    runner.expect(throwsSolverError([&] { (void)TrimSystem::solve(trimCase, noEquation, {}, budget); }),
                  "a scheduled variable needs its schedule");
}

CHECK_CASE("trim system: redundant control surfaces take the smallest deflections over their limits")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    TrimCase trimCase;
    trimCase.settings = {setting("AngleOfAttack", TrimVariableKind::RigidBody, TrimVariableState::Fixed, 0.1),
                         setting("IN", TrimVariableKind::ControlSurface, TrimVariableState::Free),
                         setting("OUT", TrimVariableKind::ControlSurface, TrimVariableState::Free)};
    // 4·α + 2·δ1 + δ2 = 1 with α = 0.1: 2·δ1 + δ2 = 0.6.
    const OneEquation equation(budget, {4.0, 2.0, 1.0}, -1.0);

    // Limits ±0.5 and ±1: minimise 4·δ1² + δ2². With the multiplier λ, 8·δ1 = 2·λ and 2·δ2 = λ: δ1 = 0.15, δ2 = 0.3.
    TrimLimits limits = limitsOf(0.5, 1.0);
    TrimSystemInputs inputs = equation.inputs();
    inputs.limits = &limits;
    const TrimSystemSolution free = TrimSystem::solve(trimCase, inputs, budget);
    runner.expect(free.isRedundant, "two free variables for one equation");
    runner.expectNear(free.values[1], 0.15, EXACT, "the first deflection");
    runner.expectNear(free.values[2], 0.3, EXACT, "the second deflection");
    runner.expect(free.atLimit.empty(), "no limit is reached");

    // The second surface stopped at 0.2: the first one gives the rest, δ1 = 0.2.
    limits.upper[2] = 0.2;
    const TrimSystemSolution stopped = TrimSystem::solve(trimCase, inputs, budget);
    runner.expectNear(stopped.values[1], 0.2, EXACT, "the first deflection with the second at its limit");
    runner.expectNear(stopped.values[2], 0.2, EXACT, "the second deflection at its limit");
    runner.expect(stopped.atLimit == std::vector<std::string>{"OUT"}, "the surface at its limit is named");

    // A hinge moment 10·δ1 + 1 held below 2: δ1 = 0.1 and δ2 = 0.4.
    limits = limitsOf(0.5, 1.0);
    limits.rows = DenseMatrix(budget, 1, 3, "check hinge row");
    limits.rows(0, 1) = 10.0;
    limits.rowOffsets = {1.0};
    limits.rowLower = {-TrimLimits::NONE};
    limits.rowUpper = {2.0};
    limits.rowNames = {"the hinge moment of IN"};
    const TrimSystemSolution hinged = TrimSystem::solve(trimCase, inputs, budget);
    runner.expectNear(hinged.values[1], 0.1, EXACT, "the first deflection at its hinge moment limit");
    runner.expectNear(hinged.values[2], 0.4, EXACT, "the second deflection");
    runner.expect(hinged.atLimit == std::vector<std::string>{"the hinge moment of IN"}, "the hinge moment is named");

    // Limits too tight for the equation: at most 2·0.1 + 0.1 = 0.3 for 0.6.
    limits = limitsOf(0.1, 0.1);
    runner.expect(throwsSolverError([&] { (void)TrimSystem::solve(trimCase, inputs, budget); }),
                  "limits that cannot be met are refused");

    // A free angle of attack costs nothing: it balances the equation alone, 4·α = 1, and the surfaces stay at zero.
    limits = limitsOf(0.5, 1.0);
    trimCase.settings[0].state = TrimVariableState::Free;
    const TrimSystemSolution withAngle = TrimSystem::solve(trimCase, inputs, budget);
    runner.expectNear(withAngle.values[0], 0.25, EXACT, "the angle of attack alone");
    runner.expectNear(withAngle.values[1], 0.0, EXACT, "the first surface at rest");
    runner.expectNear(withAngle.values[2], 0.0, EXACT, "the second surface at rest");
}

CHECK_CASE("trim system: more free variables without a weight than equations are refused")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    TrimCase trimCase;
    trimCase.settings = {setting("AngleOfAttack", TrimVariableKind::RigidBody, TrimVariableState::Free),
                         setting("PitchRate", TrimVariableKind::RigidBody, TrimVariableState::Free)};
    const OneEquation equation(budget, {4.0, 2.0}, -1.0);
    runner.expect(throwsSolverError([&] { (void)TrimSystem::solve(trimCase, equation.inputs(), budget); }),
                  "two rigid-body variables for one equation");
    // Fewer free variables than equations too.
    trimCase.settings[0].state = TrimVariableState::Fixed;
    trimCase.settings[1].state = TrimVariableState::Fixed;
    runner.expect(throwsSolverError([&] { (void)TrimSystem::solve(trimCase, equation.inputs(), budget); }),
                  "no free variable for one equation");
}
