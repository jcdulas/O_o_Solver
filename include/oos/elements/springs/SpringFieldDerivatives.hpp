#pragma once

#include "oos/elements/core/DesignFieldUse.hpp"
#include "oos/elements/core/ElementFamily.hpp"
#include "oos/elements/core/ElementMatrixBlock.hpp"
#include "oos/elements/core/ElementResultBlock.hpp"
#include "oos/elements/core/RecoverySlopes.hpp"
#include "oos/elements/core/ScalarConnection.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace oos::elements
{

// A scalar spring has K = k s s^T, force = k delta, stress = S k delta and strain = S delta, where delta = s^T u:
// the stress coefficient S of the card turns the force into a stress and the relative displacement into a strain.
// These helpers share the values and the exact rates of that formulation across the four spring card families.
enum class SpringField
{
    Other,
    Stiffness,
    StressCoefficient
};

[[nodiscard]] inline SpringField springFieldOf(const DesignedField& field, std::string_view card,
                                               bool hasStressCoefficient)
{
    if (field.card != card || field.item != -1)
        return SpringField::Other;
    if (field.column == "stiffness")
        return SpringField::Stiffness;
    if (hasStressCoefficient && field.column == "stressCoefficient")
        return SpringField::StressCoefficient;
    return SpringField::Other;
}

inline bool appendSpringStiffnessRate(std::int64_t row, const ScalarConnection& connection, SpringField field,
                                      ElementMatrixBlock& block)
{
    if (field != SpringField::Stiffness)
        return false;
    appendScalarMatrix(block, row, connection, 1.0);
    return true;
}

// The column of each output of a spring: its force, its stress, its strain.
[[nodiscard]] inline std::vector<std::string> springOutputColumns(ElementOutput output)
{
    switch (output)
    {
    case ElementOutput::Forces:
        return {"springForce"};
    case ElementOutput::Stresses:
        return {"springStress"};
    case ElementOutput::Strains:
        return {"springStrain"};
    case ElementOutput::StrainCurvatures:
        break;
    }
    return {};
}

// What multiplies the relative displacement delta in an output: k (force), S k (stress), S (strain).
[[nodiscard]] inline double springOutputFactor(ElementOutput output, double stiffness, double stressCoefficient)
{
    if (output == ElementOutput::Forces)
        return stiffness;
    return output == ElementOutput::Stresses ? stressCoefficient * stiffness : stressCoefficient;
}

// The rate of that factor along the spring rate or along the stress coefficient.
[[nodiscard]] inline double springRecoveryFactor(SpringField field, ElementOutput output, double stiffness,
                                                 double stressCoefficient)
{
    if (field == SpringField::Stiffness)
    {
        if (output == ElementOutput::Forces)
            return 1.0;
        return output == ElementOutput::Stresses ? stressCoefficient : 0.0;
    }
    if (output == ElementOutput::Forces)
        return 0.0;
    return output == ElementOutput::Stresses ? stiffness : 1.0;
}

inline bool appendSpringRecoveryRate(const ElementBatchView& view, std::int64_t row, const ScalarConnection& connection,
                                     SpringField field, ElementOutput output, const NodalDisplacements& displacements,
                                     double stiffness, double stressCoefficient, ElementResultBlock& rates)
{
    if (field == SpringField::Other)
        return false;
    rates.reset(springOutputColumns(output));
    const double factor = springRecoveryFactor(field, output, stiffness, stressCoefficient);
    const std::array<double, 1> value{factor * connection.relativeMotion(displacements)};
    rates.append(row, view.elementId(row), value);
    return true;
}

inline bool appendSpringSlopeRate(const ScalarConnection& connection, SpringField field, ElementOutput output,
                                  double stiffness, double stressCoefficient, RecoverySlopes& rates)
{
    if (field == SpringField::Other)
        return false;
    rates.reset(connection.presentDofs(), 1);
    const std::size_t row = rates.appendRow({});
    const double factor = springRecoveryFactor(field, output, stiffness, stressCoefficient);
    for (std::size_t dof = 0; dof < connection.count; ++dof)
        rates.slopes(row, 0)[dof] = factor * connection.signs[dof];
    return true;
}

inline bool appendSpringRecoveryMixedRate(const ElementBatchView& view, std::int64_t row,
                                          const ScalarConnection& connection, SpringField first, SpringField second,
                                          ElementOutput output, const NodalDisplacements& displacements,
                                          ElementResultBlock& rates)
{
    if (first == SpringField::Other || second == SpringField::Other)
        return false;
    const bool isCrossTerm = (first == SpringField::Stiffness && second == SpringField::StressCoefficient) ||
                             (second == SpringField::Stiffness && first == SpringField::StressCoefficient);
    rates.reset(springOutputColumns(output));
    const std::array<double, 1> values{
        isCrossTerm && output == ElementOutput::Stresses ? connection.relativeMotion(displacements) : 0.0};
    rates.append(row, view.elementId(row), values);
    return true;
}

inline bool appendSpringRecoverySecondRate(const ElementBatchView& view, std::int64_t row, SpringField field,
                                           ElementOutput output, ElementResultBlock& rates)
{
    if (field == SpringField::Other)
        return false;
    rates.reset(springOutputColumns(output));
    const std::array<double, 1> zero{0.0};
    rates.append(row, view.elementId(row), zero);
    return true;
}

} // namespace oos::elements
