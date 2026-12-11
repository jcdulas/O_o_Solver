#pragma once

#include "oos/aero/geometry/AeroBoxes.hpp"
#include "oos/base/math/Vec3.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <vector>

namespace oos::output
{

// A MonitorChordNormalCoeffs as O_o_Model gives it (aeroMonitorPointsTable, kind "chordNormalCoeffs"): its panels
// resolved to their boxes.
struct ChordCoefficientsDefinition
{
    static constexpr double DEFAULT_MOMENT_CHORD_FRACTION = 0.25;

    std::string name;
    std::string label;
    double momentChordFraction = DEFAULT_MOMENT_CHORD_FRACTION; // MREF: where along the chord the moment is taken
    std::vector<std::int32_t> boxIds;                           // every box of its AeroLiftingPanel1 panels
};

// One chordwise strip: boxes one behind the other, each one's leading edge the trailing edge of the one before (the
// boxes of a panel at one span station, continued by those of a panel behind it whose edges meet them).
struct ChordStrip
{
    std::vector<std::size_t> boxes; // positions in AeroBoxes, from the leading to the trailing edge
    std::vector<std::int32_t> boxIds;
    base::Vec3 leadingEdge; // the middle of its leading edge, in the aerodynamic frame
    double chord = 0.0;     // Σ of the chords of its boxes along the flow at mid span
    double area = 0.0;      // Σ of their areas
    base::Vec3 momentPoint; // the leading edge moved by MREF·chord along the flow
};

// The normal force and pitching moment coefficients of the chordwise strips of panels (MonitorChordNormalCoeffs):
//
//   Cn = Σ F_j / (q·A),  Cm = Σ (F_j·(x_m − x_j) + M_j) / (q·A·c),
//
// over the boxes j of a strip of area A and chord c, F_j the normal force of a box at its center x_j and M_j its moment
// there (the box loads of the results, AEROF: positive for a force ahead of the center), x_m the moment point at the
// fraction MREF of the chord from the leading edge; the arms are along the flow, so that Cm is positive nose up.
//
// Thread-safety: immutable. Ownership: owns its data.
class ChordStripCoefficients
{
public:
    // The strips of the boxes of `definition`. Throws SolverError for a box the model does not have.
    ChordStripCoefficients(const ChordCoefficientsDefinition& definition, const aero::AeroBoxes& boxes);

    [[nodiscard]] const ChordCoefficientsDefinition& definition() const noexcept { return m_definition; }
    [[nodiscard]] const std::vector<ChordStrip>& strips() const noexcept { return m_strips; }

    // Cn and Cm of each strip, two values a strip in the order of `strips`, of the loads at the centers of the boxes
    // (`centerForces`, `centerMoments`: one per box of AeroBoxes) at the dynamic pressure q.
    [[nodiscard]] std::vector<double> coefficientsOf(std::span<const double> centerForces,
                                                     std::span<const double> centerMoments,
                                                     double dynamicPressure) const;

private:
    ChordCoefficientsDefinition m_definition;
    const aero::AeroBoxes* m_boxes;
    std::vector<ChordStrip> m_strips;
};

} // namespace oos::output
