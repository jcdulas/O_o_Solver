// The checks of the convergence of the design cycles (design::Convergence): a design that no longer moves, by the
// relative changes of its variables and of its designed properties (CONVDV, CONVPR), ends a run at an infeasible
// design as a best compromise, and makes the optimisation that proposed it a soft convergence; without them, the
// decision rests on the objective and the feasibility alone.

#include "CheckRunner.hpp"
#include "oos/design/optimiser/Convergence.hpp"
#include "oos/design/optimiser/OptimisationParameters.hpp"

#include <string>
#include <utility>
#include <vector>

using oos::design::Convergence;
using oos::design::ConvergenceCriteria;
using oos::design::ConvergenceKind;
using oos::design::DesignCycle;

namespace
{

constexpr double STEADY_OBJECTIVE = 100.0;
constexpr double INFEASIBLE = 0.25; // a largest normalised constraint above every tolerance of the checks
constexpr double CHANGE = 1.0e-3;   // CONVDV and CONVPR of the checks

DesignCycle cycleOf(double objective, double maxConstraint, double variable, double property)
{
    return DesignCycle{objective, maxConstraint, {variable}, {property}};
}

ConvergenceCriteria criteriaWithChanges()
{
    ConvergenceCriteria criteria;
    criteria.consecutiveCycles = 1;
    criteria.designVariableChange = CHANGE;
    criteria.propertyChange = CHANGE;
    return criteria;
}

} // namespace

CHECK_CASE("convergence: a steady objective at an infeasible design that no longer moves is a best compromise")
{
    // the design no longer moves after cycle 1: a best compromise at cycle 2 with CONVDV and CONVPR
    const std::vector<DesignCycle> history = {cycleOf(200.0, -0.5, 2.0, 20.0),
                                              cycleOf(STEADY_OBJECTIVE, INFEASIBLE, 1.0, 10.0),
                                              cycleOf(STEADY_OBJECTIVE, INFEASIBLE, 1.0, 10.0)};
    const oos::design::ConvergenceDecision compromise = Convergence::review(history, criteriaWithChanges());
    runner.expect(compromise.kind == ConvergenceKind::Infeasible, "a best compromise ends the run");
    runner.expect(compromise.cycle == 2, "at the cycle whose design no longer moves");
    runner.expect(compromise.checks.back().isDesignSteady, "the design is steady");
    runner.expect(compromise.checks.back().steadyCompromiseCycles == 1, "one cycle of a steady compromise");

    // without CONVDV and CONVPR the same history goes on: five steady infeasible cycles are needed
    ConvergenceCriteria plain;
    plain.consecutiveCycles = 1;
    const oos::design::ConvergenceDecision goesOn = Convergence::review(history, plain);
    runner.expect(goesOn.kind == ConvergenceKind::NotConverged, "no decision without CONVDV and CONVPR");
    runner.expect(!goesOn.checks.back().isDesignSteady, "a design is never steady when nothing is given");

    // a design that still moves is no compromise
    const std::vector<DesignCycle> moving = {cycleOf(200.0, -0.5, 2.0, 20.0),
                                             cycleOf(STEADY_OBJECTIVE, INFEASIBLE, 1.0, 10.0),
                                             cycleOf(STEADY_OBJECTIVE, INFEASIBLE, 0.9, 9.0)};
    runner.expect(Convergence::review(moving, criteriaWithChanges()).kind == ConvergenceKind::NotConverged,
                  "a design that moves goes on");
}

CHECK_CASE("convergence: an optimisation that proposes a design that does not move is a soft convergence")
{
    const ConvergenceCriteria criteria = criteriaWithChanges();
    const DesignCycle current = cycleOf(STEADY_OBJECTIVE, INFEASIBLE, 1.0, 10.0);
    // the variable within CONVDV, the property within CONVPR
    runner.expect(Convergence::isSoftConverged(current, cycleOf(0.0, 0.0, 1.0005, 10.005), criteria),
                  "changes within CONVDV and CONVPR");
    runner.expect(!Convergence::isSoftConverged(current, cycleOf(0.0, 0.0, 1.0005, 10.5), criteria),
                  "a property that moves");
    runner.expect(!Convergence::isSoftConverged(current, cycleOf(0.0, 0.0, 1.5, 10.0), criteria),
                  "a variable that moves");
    // CONVDV alone tests the variables alone
    ConvergenceCriteria variablesOnly;
    variablesOnly.designVariableChange = CHANGE;
    runner.expect(Convergence::isSoftConverged(current, cycleOf(0.0, 0.0, 1.0, 12.0), variablesOnly),
                  "CONVDV alone does not test the properties");
    runner.expect(!Convergence::isSoftConverged(current, current, ConvergenceCriteria{}),
                  "no soft convergence without CONVDV and CONVPR");
}

CHECK_CASE("convergence: CONVDV and CONVPR of a DesignOptimParams are taken when given, and only then")
{
    const ConvergenceCriteria plain = ConvergenceCriteria::fromParameters(oos::design::OptimisationParameters{});
    runner.expect(!plain.designVariableChange && !plain.propertyChange, "no default");
    const std::vector<std::pair<std::string, oos::design::ParameterValue>> entries = {{"DesignVarConvergence", 0.002},
                                                                                      {"PropertyConvergence", 0.003}};
    const ConvergenceCriteria given =
        ConvergenceCriteria::fromParameters(oos::design::OptimisationParameters::fromEntries(entries));
    runner.expect(given.designVariableChange && *given.designVariableChange == 0.002, "CONVDV given");
    runner.expect(given.propertyChange && *given.propertyChange == 0.003, "CONVPR given");
}
