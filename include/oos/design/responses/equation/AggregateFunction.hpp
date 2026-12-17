#pragma once

#include "oos/design/responses/BatchCallable.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace oos::design
{

// The built-in functions a DesignRespCombined may name in the place of a DesignEquation (its `function` field): one
// value from all its argument values, however many (the variadic functions of a DesignEquation stop at 96 arguments).
// Sum, Average, SumOfSquares, RootSumSquare, Maximum and Minimum are those of the input format; the last two are
// envelope functions for the constraints of an optimisation, an extension of O_o_Solver:
//
// - KreisselmeierSteinhauser (Kreisselmeier and Steinhauser, "Systematic control design by optimizing a vector
//   performance index", IFAC Symposium on Computer Aided Design of Control Systems, Zurich, 1979; in structural
//   optimisation: Wrenn, "An indirect method for numerical optimization using the Kreisselmeier-Steinhauser
//   function", NASA CR-4220, 1989), with ρ its parameter, s its scale and m the largest argument:
//       KS(a) = m + (s/ρ)·ln Σ_i exp(ρ·(a_i − m)/s),            max a ≤ KS(a) ≤ max a + s·ln(N)/ρ.
//   Subtracting m before the exponentials is Wrenn's form: no exponential overflows. It is smooth and never below
//   the largest argument: one constraint KS(a) ≤ bound holds every a_i ≤ bound. Its smooth minimum is −KS(−a),
//   never above the smallest argument (a lower bound on the buckling factors of several modes).
// - PNorm: ‖a‖_p = (Σ_i |a_i|^p)^(1/p),                          max |a| ≤ ‖a‖_p ≤ N^(1/p)·max |a|.
//
// Both tend to the maximum as their parameter grows, and their curvature grows with it: the parameter trades the
// distance to the maximum against the conditioning of the optimisation.
enum class AggregateKind : std::uint8_t
{
    Sum,
    Average,
    SumOfSquares,
    RootSumSquare,
    Maximum,
    Minimum,
    KreisselmeierSteinhauser,
    PNorm
};

// The parameter ρ of a KreisselmeierSteinhauser function when none is given: with arguments of order 1 (failure
// indices, strength ratios, load factors, stresses over their allowable through the scale) it is within ln(N)/50 of
// the maximum, 0.14 for a thousand arguments.
inline constexpr double DEFAULT_KS_PARAMETER = 50.0;
// The exponent p of a PNorm when none is given: within N^(1/6) of the maximum.
inline constexpr double DEFAULT_P_NORM_EXPONENT = 6.0;
// The smallest exponent of a PNorm: below 2 its second derivatives are infinite at an argument equal to zero.
inline constexpr double SMALLEST_P_NORM_EXPONENT = 2.0;

// A built-in function with its settings (the `function`, `methodName`, `constant1` and `constant2` fields of a
// DesignRespCombined).
struct AggregateDefinition
{
    AggregateKind kind = AggregateKind::Sum;
    // KreisselmeierSteinhauser: its smooth minimum (methodName Minimum) in the place of its smooth maximum.
    bool isMinimum = false;
    // KreisselmeierSteinhauser: ρ > 0. PNorm: p ≥ SMALLEST_P_NORM_EXPONENT. Unused by the others.
    double parameter = DEFAULT_KS_PARAMETER;
    // KreisselmeierSteinhauser: the value s > 0 its arguments are measured in (stresses: their allowable), so that ρ
    // applies to numbers of order 1; KS(a) with the scale s is s·KS(a/s) without it. Unused by the others.
    double scale = 1.0;
};

// The function of a name of the model format ("Sum", "KreisselmeierSteinhauser"...); nothing for another name.
[[nodiscard]] std::optional<AggregateKind> findAggregateKind(std::string_view name) noexcept;
[[nodiscard]] std::string_view aggregateName(AggregateKind kind) noexcept;
// The parameter a function takes when its definition gives none (DEFAULT_KS_PARAMETER, DEFAULT_P_NORM_EXPONENT; 0 for
// a function without parameter).
[[nodiscard]] double defaultParameterOf(AggregateKind kind) noexcept;
// What is wrong with the settings of a definition, in a sentence; nothing when they are valid.
[[nodiscard]] std::optional<std::string> problemOf(const AggregateDefinition& definition);

// A built-in function of its argument values.
//
// Thread-safety: immutable. Ownership: a value.
class AggregateFunction
{
public:
    // Throws std::invalid_argument for settings problemOf() refuses.
    explicit AggregateFunction(const AggregateDefinition& definition);

    // The value at `arguments` (one or more values), with its partial derivatives when `gradient` has their size
    // (empty: none). Maximum and Minimum give the derivative 1 to their first extreme argument (a subgradient where
    // two arguments tie); RootSumSquare and PNorm the derivative 0 where every argument is zero.
    [[nodiscard]] double evaluate(std::span<const double> arguments, std::span<double> gradient) const;
    // ∇²f·direction at `arguments`, into `product` (the three of one size).
    void hessianVector(std::span<const double> arguments, std::span<const double> direction,
                       std::span<double> product) const;

private:
    [[nodiscard]] double evaluateKs(std::span<const double> arguments, std::span<double> gradient) const;
    [[nodiscard]] double evaluatePNorm(std::span<const double> arguments, std::span<double> gradient) const;

    AggregateDefinition m_definition;
};

// A built-in function as the callable of an equation response: every argument value of an item, in the order of the
// arguments, is one argument of the function (a DesignRespStructural of a thousand items gives a thousand).
//
// Thread-safety: immutable (its calls change nothing). Ownership: a value.
class AggregateCallable final : public BatchCallable
{
public:
    explicit AggregateCallable(const AggregateDefinition& definition) : m_function(definition) {}

    [[nodiscard]] BatchResult evaluate(std::span<const BatchArgument> arguments, std::size_t items) override;
    [[nodiscard]] BatchResult evaluateWithPartials(std::span<const BatchArgument> arguments,
                                                   std::size_t items) override;
    [[nodiscard]] bool hasGradient() const noexcept override { return true; }
    [[nodiscard]] std::vector<std::vector<double>> hessianVector(std::span<const BatchArgument> arguments,
                                                                 std::size_t items, std::size_t outputs,
                                                                 std::span<const double> weights,
                                                                 std::span<const BatchArgument> directions) override;
    [[nodiscard]] bool hasHessianVector() const noexcept override { return true; }

private:
    [[nodiscard]] BatchResult run(std::span<const BatchArgument> arguments, std::size_t items, bool withPartials) const;

    AggregateFunction m_function;
};

} // namespace oos::design
