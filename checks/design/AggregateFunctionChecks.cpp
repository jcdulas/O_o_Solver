// The checks of the built-in functions of an equation response (design::AggregateFunction): their values against
// their definitions, the bounds of the two envelope functions, their first derivatives against differences of the
// values and their second derivatives against differences of the first.

#include "CheckRunner.hpp"
#include "oos/design/responses/BatchCallable.hpp"
#include "oos/design/responses/equation/AggregateFunction.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

using oos::design::AggregateCallable;
using oos::design::AggregateDefinition;
using oos::design::AggregateFunction;
using oos::design::AggregateKind;
using oos::design::BatchArgument;
using oos::design::BatchResult;

namespace
{

// Arguments of both signs and of order 1, two of them close to the largest.
constexpr std::array<double, 7> ARGUMENTS{0.42, -0.31, 0.97, 0.05, 0.955, -0.88, 0.61};
// The step of the differences, and what they are expected to agree within (central differences of smooth functions
// of order 1: an error of the order of the step squared times the third derivatives, which grow with the parameter
// of an envelope function cubed).
constexpr double STEP = 1.0e-5;
constexpr double DIFFERENCE_TOLERANCE = 2.0e-5;
constexpr double EXACT_TOLERANCE = 1.0e-13;

AggregateDefinition definitionOf(AggregateKind kind, double parameter = 0.0, bool isMinimum = false, double scale = 1.0)
{
    AggregateDefinition definition;
    definition.kind = kind;
    definition.parameter = parameter;
    definition.isMinimum = isMinimum;
    definition.scale = scale;
    return definition;
}

// The smooth functions and the settings the derivative checks run on.
std::vector<AggregateDefinition> smoothDefinitions()
{
    return {definitionOf(AggregateKind::Sum),
            definitionOf(AggregateKind::Average),
            definitionOf(AggregateKind::SumOfSquares),
            definitionOf(AggregateKind::RootSumSquare),
            definitionOf(AggregateKind::KreisselmeierSteinhauser, 50.0),
            definitionOf(AggregateKind::KreisselmeierSteinhauser, 20.0, true),
            definitionOf(AggregateKind::KreisselmeierSteinhauser, 30.0, false, 2.5),
            definitionOf(AggregateKind::PNorm, 6.0),
            definitionOf(AggregateKind::PNorm, 2.0)};
}

std::string nameOf(const AggregateDefinition& definition)
{
    return std::string(oos::design::aggregateName(definition.kind)) + (definition.isMinimum ? " minimum" : "") +
           " with parameter " + std::to_string(definition.parameter);
}

double largestOf(std::span<const double> values)
{
    return *std::max_element(values.begin(), values.end());
}

} // namespace

CHECK_CASE("aggregate functions: the functions of the format have the values of their definitions")
{
    const std::vector<double> a(ARGUMENTS.begin(), ARGUMENTS.end());
    double sum = 0.0;
    double squares = 0.0;
    for (const double value : a)
    {
        sum += value;
        squares += value * value;
    }
    const auto valueOf = [&](AggregateKind kind) { return AggregateFunction(definitionOf(kind)).evaluate(a, {}); };
    runner.expect(std::abs(valueOf(AggregateKind::Sum) - sum) < EXACT_TOLERANCE, "Sum");
    runner.expect(std::abs(valueOf(AggregateKind::Average) - sum / 7.0) < EXACT_TOLERANCE, "Average");
    runner.expect(std::abs(valueOf(AggregateKind::SumOfSquares) - squares) < EXACT_TOLERANCE, "SumOfSquares");
    runner.expect(std::abs(valueOf(AggregateKind::RootSumSquare) - std::sqrt(squares)) < EXACT_TOLERANCE,
                  "RootSumSquare");
    runner.expect(valueOf(AggregateKind::Maximum) == 0.97, "Maximum");
    runner.expect(valueOf(AggregateKind::Minimum) == -0.88, "Minimum");
    // The derivative of an extreme is 1 at its argument, 0 elsewhere.
    std::vector<double> gradient(a.size());
    static_cast<void>(AggregateFunction(definitionOf(AggregateKind::Maximum)).evaluate(a, gradient));
    runner.expect(gradient[2] == 1.0 && gradient[4] == 0.0, "the derivative of Maximum");
}

CHECK_CASE("aggregate functions: the envelope functions bound the largest argument from above, within their gap")
{
    const std::vector<double> a(ARGUMENTS.begin(), ARGUMENTS.end());
    const double count = static_cast<double>(a.size());
    const double largest = largestOf(a);
    for (const double rho : {5.0, 50.0, 500.0})
    {
        const double ks = AggregateFunction(definitionOf(AggregateKind::KreisselmeierSteinhauser, rho)).evaluate(a, {});
        runner.expect(ks >= largest && ks <= largest + std::log(count) / rho,
                      "max <= KS <= max + ln(N)/rho at rho " + std::to_string(rho));
        // Its smooth minimum is -KS(-a): never above the smallest argument.
        std::vector<double> opposite(a.size());
        std::transform(a.begin(), a.end(), opposite.begin(), [](double value) { return -value; });
        const double lower =
            AggregateFunction(definitionOf(AggregateKind::KreisselmeierSteinhauser, rho, true)).evaluate(opposite, {});
        runner.expect(std::abs(lower + ks) < EXACT_TOLERANCE, "the smooth minimum of -a is -KS(a)");
    }
    double largestMagnitude = 0.0;
    for (const double value : a)
        largestMagnitude = std::max(largestMagnitude, std::abs(value));
    for (const double p : {2.0, 6.0, 40.0})
    {
        const double norm = AggregateFunction(definitionOf(AggregateKind::PNorm, p)).evaluate(a, {});
        runner.expect(norm >= largestMagnitude && norm <= std::pow(count, 1.0 / p) * largestMagnitude,
                      "max |a| <= PNorm <= N^(1/p) max |a| at p " + std::to_string(p));
    }
}

CHECK_CASE("aggregate functions: the scale of a KS function measures its arguments, and no large argument overflows")
{
    const std::vector<double> a(ARGUMENTS.begin(), ARGUMENTS.end());
    constexpr double ALLOWABLE = 3.5e8;
    std::vector<double> stresses(a.size());
    std::transform(a.begin(), a.end(), stresses.begin(), [](double value) { return ALLOWABLE * value; });
    const double plain = AggregateFunction(definitionOf(AggregateKind::KreisselmeierSteinhauser, 50.0)).evaluate(a, {});
    std::vector<double> gradient(a.size());
    std::vector<double> scaledGradient(a.size());
    static_cast<void>(
        AggregateFunction(definitionOf(AggregateKind::KreisselmeierSteinhauser, 50.0)).evaluate(a, gradient));
    const double scaled = AggregateFunction(definitionOf(AggregateKind::KreisselmeierSteinhauser, 50.0, false, ALLOWABLE))
                              .evaluate(stresses, scaledGradient);
    runner.expect(std::abs(scaled - ALLOWABLE * plain) < 1.0e-12 * ALLOWABLE, "KS(s a) with the scale s is s KS(a)");
    bool isSameGradient = true;
    for (std::size_t i = 0; i < a.size(); ++i)
        isSameGradient = isSameGradient && std::abs(scaledGradient[i] - gradient[i]) < 1.0e-12;
    runner.expect(isSameGradient, "with the derivatives of KS(a)");
    // Without the scale the same stresses give the largest one: every other exponential is zero, none overflows.
    const double unscaled =
        AggregateFunction(definitionOf(AggregateKind::KreisselmeierSteinhauser, 50.0)).evaluate(stresses, {});
    runner.expect(std::isfinite(unscaled) && unscaled == largestOf(stresses), "stresses without a scale give their max");
    const double norm = AggregateFunction(definitionOf(AggregateKind::PNorm, 40.0)).evaluate(stresses, {});
    runner.expect(std::isfinite(norm) && norm >= largestOf(stresses), "a PNorm of stresses is finite");
}

CHECK_CASE("aggregate functions: the first derivatives are the differences of the values")
{
    for (const AggregateDefinition& definition : smoothDefinitions())
    {
        const AggregateFunction function(definition);
        const std::vector<double> a(ARGUMENTS.begin(), ARGUMENTS.end());
        std::vector<double> gradient(a.size());
        static_cast<void>(function.evaluate(a, gradient));
        double worst = 0.0;
        for (std::size_t i = 0; i < a.size(); ++i)
        {
            std::vector<double> above = a;
            std::vector<double> below = a;
            above[i] += STEP;
            below[i] -= STEP;
            const double difference = (function.evaluate(above, {}) - function.evaluate(below, {})) / (2.0 * STEP);
            worst = std::max(worst, std::abs(difference - gradient[i]));
        }
        runner.expect(worst < DIFFERENCE_TOLERANCE, nameOf(definition) + ": worst difference " + std::to_string(worst));
    }
}

CHECK_CASE("aggregate functions: the second derivatives are the differences of the first")
{
    const std::array<double, 7> direction{0.3, -0.7, 0.2, 1.0, -0.4, 0.6, 0.1};
    for (const AggregateDefinition& definition : smoothDefinitions())
    {
        const AggregateFunction function(definition);
        const std::vector<double> a(ARGUMENTS.begin(), ARGUMENTS.end());
        std::vector<double> product(a.size());
        function.hessianVector(a, direction, product);
        std::vector<double> above = a;
        std::vector<double> below = a;
        for (std::size_t i = 0; i < a.size(); ++i)
        {
            above[i] += STEP * direction[i];
            below[i] -= STEP * direction[i];
        }
        std::vector<double> gradientAbove(a.size());
        std::vector<double> gradientBelow(a.size());
        static_cast<void>(function.evaluate(above, gradientAbove));
        static_cast<void>(function.evaluate(below, gradientBelow));
        double worst = 0.0;
        double largest = 0.0;
        for (std::size_t i = 0; i < a.size(); ++i)
        {
            worst = std::max(worst, std::abs((gradientAbove[i] - gradientBelow[i]) / (2.0 * STEP) - product[i]));
            largest = std::max(largest, std::abs(product[i]));
        }
        runner.expect(worst < DIFFERENCE_TOLERANCE * std::max(largest, 1.0),
                      nameOf(definition) + ": worst difference " + std::to_string(worst));
    }
}

CHECK_CASE("aggregate functions: the callable of an equation takes every argument value of an item as an argument")
{
    // Two items; a first argument of three components and a second of one: four arguments of the function an item.
    const std::vector<BatchArgument> arguments{{"stresses", 3, {0.2, 0.9, 0.4, 0.5, 0.1, 0.3}, true},
                                               {"factor", 1, {0.7, 0.95}, true}};
    AggregateCallable callable(definitionOf(AggregateKind::KreisselmeierSteinhauser, 50.0));
    const BatchResult result = callable.evaluateWithPartials(arguments, 2);
    const AggregateFunction function(definitionOf(AggregateKind::KreisselmeierSteinhauser, 50.0));
    const std::array<double, 4> first{0.2, 0.9, 0.4, 0.7};
    const std::array<double, 4> second{0.5, 0.1, 0.3, 0.95};
    std::array<double, 4> gradient{};
    runner.expect(result.outputs == 1 && result.values.size() == 2 && result.partials.size() == 2,
                  "one value an item, the partials of each argument");
    runner.expect(result.values[0] == function.evaluate(first, gradient), "the value of the first item");
    runner.expect(result.partials[0][1] == gradient[1] && result.partials[1][0] == gradient[3],
                  "its partials at their arguments");
    runner.expect(result.values[1] == function.evaluate(second, gradient), "the value of the second item");
    runner.expect(result.partials[0][3] == gradient[0] && result.partials[1][1] == gradient[3],
                  "its partials at their arguments");
}

CHECK_CASE("aggregate functions: settings outside their domain are refused")
{
    const auto isRefused = [](const AggregateDefinition& definition)
    {
        try
        {
            const AggregateFunction function(definition);
        }
        catch (const std::invalid_argument&)
        {
            return true;
        }
        return false;
    };
    runner.expect(isRefused(definitionOf(AggregateKind::KreisselmeierSteinhauser, 0.0)), "a KS parameter of 0");
    runner.expect(isRefused(definitionOf(AggregateKind::KreisselmeierSteinhauser, 50.0, false, 0.0)), "a KS scale of 0");
    runner.expect(isRefused(definitionOf(AggregateKind::PNorm, 1.5)), "a PNorm exponent below 2");
    runner.expect(isRefused(definitionOf(AggregateKind::Sum, 0.0, true)), "the method Minimum with Sum");
    runner.expect(!isRefused(definitionOf(AggregateKind::KreisselmeierSteinhauser, 50.0, true)),
                  "the method Minimum with KS is accepted");
}
