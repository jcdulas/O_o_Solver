#pragma once

#include "oos/aero/geometry/AeroBoxes.hpp"
#include "oos/aero/trim/ForceWeighting.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace oos::aero
{

// The direct matrix input of a static aeroelastic trim (the correction factors of the format): the matrices of the
// fixed names DownwashMatrix and AeroPressureMatrix that O_o_Model's directMatricesTable gives, read on the boxes of
// the doublet lattice.
//
// - DownwashMatrix is the initial downwash w_j^g (incidence, camber, twist): radians of downwash at each box's control
// point.
//   A downwash is plus the normal component of the onset flow, O_o_Solver's normalwash (TrimVariables) minus it, so
//   the box's normalwash is w_0 = −DownwashMatrix: a positive DownwashMatrix is a positive incidence (a DownwashMatrix
//   of 0.17453 on every box gives 0.17453 times the derivatives of AngleOfAttack).
// - AeroPressureMatrix is f_j^e / q, experimental pressure coefficients added to the theoretical ones, Δcp_e =
//   AeroPressureMatrix (a positive pressure coefficient lifts its box along its normal). On a slender element of a
//   body it acts on the area of the element seen along its motion and pushes it along z or y (scaleOnBodies); an
//   interference element, which carries no load, takes none.
// - Each is a single vector that applies to every subcase: one column, whatever the Mach number.
// - A DirectMatrix is in the j set: its row i (from 1) is the box at position i of AeroBoxes (the order of the j set),
//   its row count the number of boxes. A DirectMatrixAeroJ is in the js set: each term's row is a box ID with the
//   component 3 (an AeroLiftingPanel1 box, or a slender element of a body that moves along z), or 2 (a slender
//   element that moves along y).
// - AeroWeightingMatrix (or AeroWeightingFactor, its other name) is the weighting W_kk of the theoretical forces in the
//   k set, two rows a box: the force of the box, then its moment (aero::ForceWeighting). The k set is that of the
//   lifting boxes and of the slender degrees of freedom of the bodies; the interference elements, which carry no load,
//   are not in it. A DirectMatrix has its rows and columns in the order of the boxes; a DirectMatrixAeroK names them by
//   box ID with the component 3 (the force) or 5 (the moment), 2 or 6 for an element of a body that moves along y. A
//   symmetric form gives one triangle. The identity is read as no weighting.
//
// Only the matrices O_o_Model marks in effect are read (a DirectMatrixAeroJ, DirectMatrixAeroJInterference or
// DirectMatrixAeroK of a name a DirectMatrix also has is not). What cannot be read unambiguously is refused, naming the
// matrix: several columns, a complex matrix, a DirectMatrix whose rows are not the boxes, a DirectMatrixAeroJ row on a
// box the model lacks or on another component or given twice, a DirectMatrixAeroJInterference (bodies), a pressure on
// an interference element, a
// DirectMatrixAeroK AeroPressureMatrix (a k-set AeroPressureMatrix is ambiguous, the pressure correction acting on the
// j set), a weighting that is complex, not of the size of the k set, or on a point or a component the k set does not
// have (SolverError for a matrix that contradicts the model, UnsupportedCardError for a form this version does not
// take).
//
// Thread-safety: immutable. Ownership: its own copies of the values.
class TrimCorrections
{
public:
    // The corrections of the snapshot's direct matrix tables (none when it has no directMatrixShapes).
    TrimCorrections(const input::ModelSnapshot& snapshot, const AeroBoxes& boxes, base::MemoryBudget& budget);

    [[nodiscard]] bool hasNormalwash() const noexcept { return !m_normalwashSource.empty(); }
    [[nodiscard]] bool hasPressures() const noexcept { return !m_pressureSource.empty(); }
    [[nodiscard]] bool isEmpty() const noexcept { return !hasNormalwash() && !hasPressures(); }

    // w_0 of each box (O_o_Solver's sign, −DownwashMatrix), in the order of AeroBoxes; zeros without a DownwashMatrix.
    [[nodiscard]] std::span<const double> normalwash() const noexcept { return m_normalwash.span(); }
    // Δcp_e of each box (AeroPressureMatrix), Δcp_e·S on a slender element of a body (scaleOnBodies); zeros without an
    // AeroPressureMatrix.
    [[nodiscard]] std::span<const double> pressures() const noexcept { return m_pressures.span(); }

    // The matrices read, for messages: "DirectMatrix DownwashMatrix", "DirectMatrixAeroJ AeroPressureMatrix"; empty
    // when none.
    [[nodiscard]] const std::string& normalwashSource() const noexcept { return m_normalwashSource; }
    // The values on the boxes, in their order, of the direct matrix of name `name` (without regard to the case), read
    // as DownwashMatrix and AeroPressureMatrix are: a DirectMatrix of the j set or a DirectMatrixAeroJ of the boxes,
    // one real column; `purpose` says what reads it in the messages ("the AeroDownwash of AeroControlVector 3").
    // Throws SolverError when the model has no such matrix in effect, and what the two fixed names throw.
    [[nodiscard]] static std::vector<double> boxVector(const input::ModelSnapshot& snapshot, const AeroBoxes& boxes,
                                                       std::string_view name, std::string_view purpose);
    // The loads on the boxes of the direct matrix of name `name`, a force vector on the aerodynamic mesh: one real
    // column of the k set, a DirectMatrix of two rows a lifting box and a slender degree of freedom of a body in the
    // order of the boxes, or a DirectMatrixAeroK by box ID with the components 3 (the force along the normal) and 5
    // (the moment about the span of the box, n × f), 2 and 6 (about z) for an element of a body that moves along y; an
    // interference element, which carries no load, has none. Gives two values a box of AeroBoxes, its force and the
    // moment that works in its slope (aero::CenterLoads, interleaved: 2·b and 2·b + 1). Throws SolverError when the
    // model has no such matrix in effect, for a matrix that is complex, of several columns, of another size, or with a
    // term on a point or a component the k set does not have, or given twice; UnsupportedCardError for another card.
    [[nodiscard]] static std::vector<double> kSetVector(const input::ModelSnapshot& snapshot, const AeroBoxes& boxes,
                                                        std::string_view name, std::string_view purpose);
    // Brings pressure coefficients given on the boxes (AeroPressureMatrix, an AeroPressureVector) to the boxes of the
    // bodies, whose area is 1: a value Δcp_e on a slender element of a body becomes Δcp_e·S, S the area of the element
    // seen along its motion (AeroBoxes::projectedAreaOf), so that its force is q·Δcp_e·S as a box's is q·Δcp_e·A.
    // Throws SolverError for a value on an interference element, which carries no load, naming `source`.
    static void scaleOnBodies(const AeroBoxes& boxes, std::span<double> pressures, std::string_view source);
    [[nodiscard]] const std::string& pressureSource() const noexcept { return m_pressureSource; }
    // The stored terms of the weighting of the theoretical forces (aero::ForceWeighting); empty without a weighting
    // matrix, or with the identity. Its matrix, for messages; empty when the model has none.
    [[nodiscard]] const std::vector<WeightTerm>& weightTerms() const noexcept { return m_weightTerms; }
    [[nodiscard]] const std::string& weightSource() const noexcept { return m_weightSource; }

private:
    base::BudgetedBuffer<double> m_normalwash;
    base::BudgetedBuffer<double> m_pressures;
    std::string m_normalwashSource;
    std::string m_pressureSource;
    std::vector<WeightTerm> m_weightTerms; // bounded by the terms of the matrix
    std::string m_weightSource;
};

} // namespace oos::aero
