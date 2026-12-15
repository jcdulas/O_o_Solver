#pragma once

#include "oos/aero/trim/TrimCase.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/dense/DenseMatrix.hpp"

#include <cstddef>
#include <limits>
#include <span>
#include <string>
#include <vector>

namespace oos::aero
{

// The schedule of a control surface at the Mach number of a trim case (aero::ControlSchedules): its deflection as a
// function of the angle of attack, linear between the angles listed and beyond the first and the last of them (the
// line of the two nearest ones goes on).
struct TrimSchedule
{
    std::size_t variable = 0;        // the scheduled variable, an index of TrimCase::settings
    std::vector<double> angles;      // increasing, two at least; empty: the deflection does not depend on the angle
    std::vector<double> deflections; // at each angle; one value without angles

    // What a small change of the angle of attack about `angle` changes the deflection by: the line through zero with
    // the slope of the interval that holds `angle` (of the interval below a listed angle), for the derivatives of a
    // trimmed state; zero without angles.
    [[nodiscard]] TrimSchedule tangentAt(double angle) const;
};

// What bounds a trim with redundant control surfaces, and what it minimises.
struct TrimLimits
{
    static constexpr double NONE = std::numeric_limits<double>::infinity();

    // Per variable of the trim case: its lowest and highest value (−NONE, NONE without), and its weight in the
    // objective Σ w·u² (1 / δ_max² for a control surface of largest allowed deflection δ_max, 0 for the others).
    std::vector<double> lower;
    std::vector<double> upper;
    std::vector<double> weights;
    // Empty, or per variable of the trim case the direction of the free control surfaces of a redundant trim
    // (RedundantTrimRule::RollMoment): they deflect as t·directions, the one factor t found from the equation, in
    // place of the smallest weighted deflections, the limits held as TrimSystem says. The variables without weight are
    // not in it.
    std::vector<double> directions;
    // Quantities linear in the variables that have limits (the hinge moments): row i is
    //     rowLower_i <= Σ_x rows(i, x)·u_x + rowOffsets_i <= rowUpper_i.
    linalg::DenseMatrix rows;
    std::vector<double> rowOffsets;
    std::vector<double> rowLower;
    std::vector<double> rowUpper;
    std::vector<std::string> rowNames; // for the messages: "the hinge moment of ELEV"
};

// What TrimSystem::solve takes beside the trim case.
struct TrimSystemInputs
{
    // Column x: the equilibrium of the supported motions for a unit value of variable x (r × settings).
    const linalg::DenseMatrix* equations = nullptr;
    std::span<const double> constant;        // r values, or empty for zeros: what does not depend on the variables
    std::span<const TrimSchedule> schedules; // of the scheduled variables of the case, one each
    const TrimLimits* limits = nullptr;      // null: no limit, and every free control surface weighs the same
};

struct TrimSystemSolution
{
    std::vector<double> values; // of every variable of the trim case, in its order
    // Whether the free variables were more than the equations: the values are then those of smallest weighted
    // deflections, or along TrimLimits::directions, within the limits.
    bool isRedundant = false;
    // The limits the solution of a redundant trim sits on: the labels of the variables at a position limit, the names
    // of the rows at theirs (along TrimLimits::directions, in the order they were held).
    std::vector<std::string> atLimit;
    // The scheduled variables whose deflection was read beyond the angles of their schedule.
    std::vector<std::string> extrapolated;
};

// The trim of a static aeroelastic subcase: the equilibrium of the supported rigid-body motions (one equation per
// r-set DOF of FreeBodySupport) is linear in the trim variables,
//     Σ_x A_kx·u_x + b_k = 0,    k = 1 ... r.
//
// Every variable is first written with the free ones, u_x = c_x + Σ_f D_xf·u_f: a fixed variable is its value; an
// AeroTrimLink makes its dependent variable −Σ C_i·u_i of its independent ones (aero::AeroLink); a scheduled control
// surface (TrimSchedule) is a_j + b_j·α on the interval j of the angle of attack α. The equations become
// Â·u_F = −(A·c + b) in the free variables alone.
//
// - As many free variables as equations: the square system is solved by linalg::DenseLu on its rows and columns scaled
//   to a largest magnitude of 1 (forces and moments, angles and accelerations are not of one size).
// - More free variables than equations, a trim with redundant control surfaces: the equations leave n − r of them to
//   choose, and the choice made is the smallest weighted sum of squares Σ w·u² (TrimLimits::weights: the deflections of
//   the control surfaces over their largest allowed ones) within the position limits of the variables and the limits
//   of the rows (the hinge moments). r variables are eliminated by Gauss-Jordan elimination with complete pivoting, the
//   variables without weight first, and the others solve a strictly convex quadratic program (linalg::
//   QuadraticProgram, the dual method of Goldfarb and Idnani). This objective is a convention of this solver: a least
//   deflection trim (see docs/static-aeroelasticity.md). With TrimLimits::directions the free control surfaces move
//   together along them instead, with one factor: the free variables without weight and that factor must then be as
//   many as the equations. The limits are held one at a time, the one passed the most first: a control surface beyond
//   a position limit is fixed at it; a hinge moment beyond its limit is held at it by one more equation, the surfaces
//   moving along one more direction, W⁻¹·h (h its rates, W the weights), with a factor of its own.
// - Fewer: refused, naming the variables.
//
// A schedule makes the equations piecewise linear in α. When α is fixed the scheduled deflections are read at its
// value. When it is free, the trim is solved on one interval of the schedules at a time, starting from the one that
// holds α = 0 and moving to the one that holds the α found, until the α found is in the interval it was solved on;
// when that walk comes back on its steps every interval is tried in turn, and a trim that no interval satisfies is
// refused.
//
// Thread-safety: stateless.
class TrimSystem
{
public:
    // The pivot ratio of the scaled system below which the free variables are taken as unable to balance the supported
    // motions: the scaled system has terms of order 1, and a ratio near the rounding of a double (1e-16) is singular;
    // 1e-12 leaves four digits of margin for the rounding of the equations themselves.
    static constexpr double SINGULAR_PIVOT_RATIO = 1.0e-12;
    // A value within this fraction of the width of a limit's range (or of 1 for a one-sided limit) is at the limit.
    static constexpr double LIMIT_TOLERANCE = 1.0e-9;

    // The value of every variable of `trimCase`: the fixed ones as given, the free ones solved, the linked ones from
    // their AeroTrimLink, the scheduled ones from their schedule. Throws SolverError when the free variables are fewer
    // than the equations (naming them) or cannot balance them (a singular system), when a redundant trim has more free
    // variables without a weight than equations, or no solution within its limits, when no interval of the schedules
    // holds its own solution, or when a scheduled variable has no schedule; std::invalid_argument for sizes that do
    // not agree.
    [[nodiscard]] static TrimSystemSolution solve(const TrimCase& trimCase, const TrimSystemInputs& inputs,
                                                  base::MemoryBudget& budget);

    // The same without schedules nor limits: the values alone (a trim case without scheduled variables).
    [[nodiscard]] static std::vector<double> solve(const TrimCase& trimCase, const linalg::DenseMatrix& equations,
                                                   std::span<const double> constant, base::MemoryBudget& budget);
};

} // namespace oos::aero
