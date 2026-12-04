#include "oos/design/responses/equation/AggregateFunction.hpp"

#include "oos/base/errors/ErrorMessage.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace oos::design
{

namespace
{

constexpr std::array<std::pair<std::string_view, AggregateKind>, 8> NAMES{{
    {"Sum", AggregateKind::Sum},
    {"Average", AggregateKind::Average},
    {"SumOfSquares", AggregateKind::SumOfSquares},
    {"RootSumSquare", AggregateKind::RootSumSquare},
    {"Maximum", AggregateKind::Maximum},
    {"Minimum", AggregateKind::Minimum},
    {"KreisselmeierSteinhauser", AggregateKind::KreisselmeierSteinhauser},
    {"PNorm", AggregateKind::PNorm},
}};

double sumOf(std::span<const double> values)
{
    double sum = 0.0;
    for (const double value : values)
        sum += value;
    return sum;
}

double sumOfSquares(std::span<const double> values)
{
    double sum = 0.0;
    for (const double value : values)
        sum += value * value;
    return sum;
}

double dot(std::span<const double> a, std::span<const double> b)
{
    double sum = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i)
        sum += a[i] * b[i];
    return sum;
}

// The index of the first largest (or smallest) value.
std::size_t firstExtreme(std::span<const double> values, bool isMinimum)
{
    std::size_t extreme = 0;
    for (std::size_t i = 1; i < values.size(); ++i)
        if (isMinimum ? values[i] < values[extreme] : values[i] > values[extreme])
            extreme = i;
    return extreme;
}

// Every argument value of item `item`, argument after argument, into `row`.
void gatherItem(std::span<const BatchArgument> arguments, std::size_t item, std::vector<double>& row)
{
    row.clear();
    for (const BatchArgument& argument : arguments)
        for (std::size_t c = 0; c < argument.components; ++c)
            row.push_back(argument.values[item * argument.components + c]);
}

} // namespace

std::optional<AggregateKind> findAggregateKind(std::string_view name) noexcept
{
    for (const auto& [known, kind] : NAMES)
        if (known == name)
            return kind;
    return std::nullopt;
}

std::string_view aggregateName(AggregateKind kind) noexcept
{
    for (const auto& [name, known] : NAMES)
        if (known == kind)
            return name;
    return {};
}

double defaultParameterOf(AggregateKind kind) noexcept
{
    if (kind == AggregateKind::KreisselmeierSteinhauser)
        return DEFAULT_KS_PARAMETER;
    return kind == AggregateKind::PNorm ? DEFAULT_P_NORM_EXPONENT : 0.0;
}

std::optional<std::string> problemOf(const AggregateDefinition& definition)
{
    const bool isKs = definition.kind == AggregateKind::KreisselmeierSteinhauser;
    if (definition.isMinimum && !isKs)
        return base::concatenate({"the method Minimum is that of KreisselmeierSteinhauser (its smooth minimum), found "
                                  "it with the function ",
                                  aggregateName(definition.kind), "; leave the method blank"});
    if (isKs && !(definition.parameter > 0.0 && std::isfinite(definition.parameter)))
        return base::concatenate({"expected a parameter above 0 for KreisselmeierSteinhauser (constant 1; ",
                                  std::to_string(DEFAULT_KS_PARAMETER), " when blank), found ",
                                  std::to_string(definition.parameter)});
    if (isKs && !(definition.scale > 0.0 && std::isfinite(definition.scale)))
        return base::concatenate({"expected a scale above 0 for KreisselmeierSteinhauser (constant 2: the value its "
                                  "arguments are measured in; 1 when blank), found ",
                                  std::to_string(definition.scale)});
    if (definition.kind == AggregateKind::PNorm &&
        !(definition.parameter >= SMALLEST_P_NORM_EXPONENT && std::isfinite(definition.parameter)))
        return base::concatenate({"expected an exponent of at least ", std::to_string(SMALLEST_P_NORM_EXPONENT),
                                  " for PNorm (constant 1; ", std::to_string(DEFAULT_P_NORM_EXPONENT),
                                  " when blank), found ", std::to_string(definition.parameter)});
    return std::nullopt;
}

AggregateFunction::AggregateFunction(const AggregateDefinition& definition) : m_definition(definition)
{
    if (const std::optional<std::string> problem = problemOf(definition))
        throw std::invalid_argument(base::concatenate({"AggregateFunction: ", *problem}));
}

// KS(a) = m + (s/ρ)·ln Σ exp(ρ·(a_i − m)/s) with m the largest argument; ∂KS/∂a_i = w_i = exp(ρ·(a_i − m)/s) / Σ,
// the weights of a softmax (they sum to 1). The smooth minimum is −KS(−a): the same sums on −a, m its smallest
// argument, the same weights for its derivatives.
double AggregateFunction::evaluateKs(std::span<const double> arguments, std::span<double> gradient) const
{
    const double sign = m_definition.isMinimum ? -1.0 : 1.0;
    const double rate = m_definition.parameter / m_definition.scale;
    const double extreme = arguments[firstExtreme(arguments, m_definition.isMinimum)];
    double sum = 0.0;
    for (const double argument : arguments)
        sum += std::exp(rate * sign * (argument - extreme));
    if (!gradient.empty())
        for (std::size_t i = 0; i < arguments.size(); ++i)
            gradient[i] = std::exp(rate * sign * (arguments[i] - extreme)) / sum;
    return extreme + sign * std::log(sum) / rate;
}

// ‖a‖_p = M·(Σ (|a_i|/M)^p)^(1/p) with M the largest magnitude (no power overflows); ∂‖a‖_p/∂a_i =
// sign(a_i)·(|a_i|/‖a‖_p)^(p−1).
double AggregateFunction::evaluatePNorm(std::span<const double> arguments, std::span<double> gradient) const
{
    const double p = m_definition.parameter;
    double largest = 0.0;
    for (const double argument : arguments)
        largest = std::max(largest, std::abs(argument));
    if (largest == 0.0)
    {
        std::fill(gradient.begin(), gradient.end(), 0.0);
        return 0.0;
    }
    double sum = 0.0;
    for (const double argument : arguments)
        sum += std::pow(std::abs(argument) / largest, p);
    const double norm = largest * std::pow(sum, 1.0 / p);
    if (!gradient.empty())
        for (std::size_t i = 0; i < arguments.size(); ++i)
            gradient[i] = std::copysign(std::pow(std::abs(arguments[i]) / norm, p - 1.0), arguments[i]);
    return norm;
}

double AggregateFunction::evaluate(std::span<const double> arguments, std::span<double> gradient) const
{
    if (arguments.empty() || (!gradient.empty() && gradient.size() != arguments.size()))
        throw std::invalid_argument(
            base::concatenate({"AggregateFunction::evaluate: ", std::to_string(arguments.size()), " arguments and ",
                               std::to_string(gradient.size()),
                               " derivatives; give at least one argument, and as many derivatives or none"}));
    const auto count = static_cast<double>(arguments.size());
    switch (m_definition.kind)
    {
    case AggregateKind::Sum:
        std::fill(gradient.begin(), gradient.end(), 1.0);
        return sumOf(arguments);
    case AggregateKind::Average:
        std::fill(gradient.begin(), gradient.end(), 1.0 / count);
        return sumOf(arguments) / count;
    case AggregateKind::SumOfSquares:
        for (std::size_t i = 0; i < gradient.size(); ++i)
            gradient[i] = 2.0 * arguments[i];
        return sumOfSquares(arguments);
    case AggregateKind::RootSumSquare:
    {
        const double root = std::sqrt(sumOfSquares(arguments));
        for (std::size_t i = 0; i < gradient.size(); ++i)
            gradient[i] = root > 0.0 ? arguments[i] / root : 0.0;
        return root;
    }
    case AggregateKind::Maximum:
    case AggregateKind::Minimum:
    {
        const std::size_t extreme = firstExtreme(arguments, m_definition.kind == AggregateKind::Minimum);
        std::fill(gradient.begin(), gradient.end(), 0.0);
        if (!gradient.empty())
            gradient[extreme] = 1.0;
        return arguments[extreme];
    }
    case AggregateKind::KreisselmeierSteinhauser:
        return evaluateKs(arguments, gradient);
    case AggregateKind::PNorm:
        return evaluatePNorm(arguments, gradient);
    }
    return 0.0;
}

// The second derivatives, with g the gradient and f the value:
// - SumOfSquares: 2·I;
// - RootSumSquare: (I − g·gᵀ)/f;
// - KreisselmeierSteinhauser: ±(ρ/s)·(diag(w) − w·wᵀ), + for the smooth maximum, − for the smooth minimum;
// - PNorm: ((p − 1)/f)·(diag((|a_i|/f)^(p−2)) − g·gᵀ);
// - Sum, Average, Maximum, Minimum: none (piecewise linear).
void AggregateFunction::hessianVector(std::span<const double> arguments, std::span<const double> direction,
                                      std::span<double> product) const
{
    if (direction.size() != arguments.size() || product.size() != arguments.size())
        throw std::invalid_argument(
            base::concatenate({"AggregateFunction::hessianVector: ", std::to_string(arguments.size()), " arguments, ",
                               std::to_string(direction.size()), " direction values and ",
                               std::to_string(product.size()), " product values; give the three one size"}));
    std::fill(product.begin(), product.end(), 0.0);
    const std::size_t count = arguments.size();
    std::vector<double> gradient(count); // bounded by the arguments of one item
    const double value = evaluate(arguments, gradient);
    const double along = dot(gradient, direction);
    switch (m_definition.kind)
    {
    case AggregateKind::SumOfSquares:
        for (std::size_t i = 0; i < count; ++i)
            product[i] = 2.0 * direction[i];
        return;
    case AggregateKind::RootSumSquare:
        for (std::size_t i = 0; i < count && value > 0.0; ++i)
            product[i] = (direction[i] - gradient[i] * along) / value;
        return;
    case AggregateKind::KreisselmeierSteinhauser:
    {
        const double rate = (m_definition.isMinimum ? -1.0 : 1.0) * m_definition.parameter / m_definition.scale;
        for (std::size_t i = 0; i < count; ++i)
            product[i] = rate * gradient[i] * (direction[i] - along);
        return;
    }
    case AggregateKind::PNorm:
    {
        const double p = m_definition.parameter;
        for (std::size_t i = 0; i < count && value > 0.0; ++i)
            product[i] = (p - 1.0) / value *
                         (std::pow(std::abs(arguments[i]) / value, p - 2.0) * direction[i] - gradient[i] * along);
        return;
    }
    default:
        return;
    }
}

BatchResult AggregateCallable::run(std::span<const BatchArgument> arguments, std::size_t items,
                                   bool withPartials) const
{
    BatchResult result;
    result.outputs = 1;
    result.values.resize(items);
    if (withPartials)
        for (const BatchArgument& argument : arguments)
            result.partials.emplace_back(items * argument.components);
    std::vector<double> row;      // bounded by the argument values of one item
    std::vector<double> gradient; // the same
    for (std::size_t item = 0; item < items; ++item)
    {
        gatherItem(arguments, item, row);
        gradient.assign(withPartials ? row.size() : 0, 0.0);
        result.values[item] = m_function.evaluate(row, gradient);
        std::size_t next = 0;
        for (std::size_t a = 0; withPartials && a < arguments.size(); ++a)
            for (std::size_t c = 0; c < arguments[a].components; ++c)
                result.partials[a][item * arguments[a].components + c] = gradient[next++];
    }
    return result;
}

BatchResult AggregateCallable::evaluate(std::span<const BatchArgument> arguments, std::size_t items)
{
    return run(arguments, items, false);
}

BatchResult AggregateCallable::evaluateWithPartials(std::span<const BatchArgument> arguments, std::size_t items)
{
    return run(arguments, items, true);
}

std::vector<std::vector<double>> AggregateCallable::hessianVector(std::span<const BatchArgument> arguments,
                                                                  std::size_t items, std::size_t outputs,
                                                                  std::span<const double> weights,
                                                                  std::span<const BatchArgument> directions)
{
    if (outputs != 1 || weights.size() != items || directions.size() != arguments.size())
        throw std::invalid_argument(base::concatenate(
            {"AggregateCallable::hessianVector: ", std::to_string(outputs), " outputs, ", std::to_string(weights.size()),
             " weights for ", std::to_string(items), " items and ", std::to_string(directions.size()),
             " directions for ", std::to_string(arguments.size()),
             " arguments; a built-in function has one output, one weight an item and one direction an argument"}));
    std::vector<std::vector<double>> products;
    for (const BatchArgument& argument : arguments)
        products.emplace_back(items * argument.components);
    std::vector<double> row;       // bounded by the argument values of one item
    std::vector<double> direction; // the same
    std::vector<double> product;   // the same
    for (std::size_t item = 0; item < items; ++item)
    {
        gatherItem(arguments, item, row);
        gatherItem(directions, item, direction);
        product.assign(row.size(), 0.0);
        m_function.hessianVector(row, direction, product);
        std::size_t next = 0;
        for (std::size_t a = 0; a < arguments.size(); ++a)
            for (std::size_t c = 0; c < arguments[a].components; ++c)
                products[a][item * arguments[a].components + c] = weights[item] * product[next++];
    }
    return products;
}

} // namespace oos::design
