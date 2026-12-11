#pragma once

#include "oos/aero/geometry/AeroBoxes.hpp"
#include "oos/aero/geometry/AeroReference.hpp"
#include "oos/aero/trim/TrimCase.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace oos::aero
{

// What the user gives of one trim variable, for a unit value of it, beside what the doublet lattice computes: the
// vectors of the AeroDownwash, AeroPressureVector and AeroForceVector cards that go with it.
struct UserVariableVectors
{
    // A load set of the structure that is the force of the variable: `factor` times its loads, times the dynamic
    // pressure when `isPerDynamicPressure`.
    struct Load
    {
        std::int32_t loadSet = 0;
        double factor = 1.0;
        bool isPerDynamicPressure = false;
    };

    std::size_t variable = 0;       // an index of TrimCase::settings
    std::vector<double> normalwash; // per box, O_o_Solver's sign (minus the downwash); empty: none
    std::vector<double> pressures;  // Δcp per box, Δcp·S on an element of a body (TrimCorrections); empty: none
    std::vector<Load> loads;        // bounded by the AeroForceVector cards of the variable
    // The loads of the AeroForceVector cards on the aerodynamic mesh, per unit dynamic pressure: two a box, its force
    // along the normal and the moment that works in its slope (aero::CenterLoads, interleaved, as
    // TrimCorrections::kSetVector gives them); empty: none.
    std::vector<double> centerLoads;
};

// The user-defined aerodynamics of the trim variables: the AeroDownwash, AeroPressureVector and AeroForceVector cards,
// each a vector given for one state of the trim variables, its AeroControlVector, at one Mach number and one pair of
// symmetries.
//
// How they are read (a linear reading, which this solver defines: see docs/static-aeroelasticity.md):
// - a card applies to a trim case of its Mach number (to MACH_TOLERANCE) on a model of its symmetries (AeroStaticParams
//   SYMXZ and SYMXY: Symmetric for +1, Asymmetric for 0, Antisymmetric for −1);
// - its AeroControlVector must give one trim variable a magnitude u that is not zero: the vector is the effect of that
//   variable at the value u, and the effect of a unit value is the vector over u (the trim is linear). The pairs of
//   magnitude zero say nothing (a perturbation is often written with the intercept at zero) and are left out. A
//   control vector with several variables at a magnitude, with the same one several times, or with the intercept at
//   one, describes a point of a nonlinear data base, which is not read;
// - an AeroDownwash is a downwash (radians at the control point of each box, a positive one a positive incidence, as
//   DownwashMatrix) added to the normalwash of the variable; an AeroPressureVector is pressure coefficients added to
//   those the lattice computes (as AeroPressureMatrix); an AeroForceVector on the structure is a load set, the force of
//   the variable, absolute or per unit dynamic pressure; on the aerodynamic mesh it is a matrix of the k set, a force
//   and a moment on each box per unit dynamic pressure (its PERQ field is not read: TrimCorrections::kSetVector).
//
// Thread-safety: immutable. Ownership: its own copies.
class UserVectors
{
public:
    // Two Mach numbers nearer than this are the same (the cards and the trim write the same number).
    static constexpr double MACH_TOLERANCE = 1.0e-6;

    // The cards of the snapshot (none without their card tables). Throws SolverError for a card table without its
    // fields (an O_o_Model that gives the cards by one field only) and what TrimCorrections::boxVector throws.
    UserVectors(const input::ModelSnapshot& snapshot, const AeroReference& reference, const AeroBoxes& boxes);

    [[nodiscard]] bool isEmpty() const noexcept { return m_cards.empty(); }
    // Whether a card of the model names the variable `label` (at any Mach number): such a variable acts through them.
    [[nodiscard]] bool names(std::string_view label) const;
    // The vectors of the variables of `trimCase`, one entry per variable that has some. Reports to `sink` (error
    // `user-vector-control`): a card of the case whose control vector is not one variable of the trim case with a
    // magnitude.
    [[nodiscard]] std::vector<UserVariableVectors> forCase(const TrimCase& trimCase, base::DiagnosticSink& sink) const;
    // The load sets of the AeroForceVector cards on the structure, increasing, each once.
    [[nodiscard]] std::vector<std::int32_t> structureLoadSets() const;

private:
    enum class Kind : std::uint8_t
    {
        Downwash,
        Pressure,
        Force
    };
    // One card of the model's symmetries.
    struct Card
    {
        Kind kind = Kind::Downwash;
        double mach = 0.0;
        std::int32_t controlVector = 0;
        std::vector<double> values; // per box: the downwash or the pressures; two a box: the loads of the k set
        bool isOnStructure = true;  // a force: a load set of the structure, or loads of the k set
        std::int32_t loadSet = 0;
        bool isPerDynamicPressure = false;
    };
    // The pairs of an AeroControlVector whose magnitude is not zero.
    struct ControlVector
    {
        std::int32_t id = 0;
        std::vector<std::string> labels;
        std::vector<double> values;
    };

    void readCards(const input::ModelSnapshot& snapshot, const AeroReference& reference, const AeroBoxes& boxes,
                   const char* card, Kind kind);
    [[nodiscard]] const ControlVector* findControlVector(std::int32_t id) const;

    std::vector<Card> m_cards;                   // bounded by the cards of the model
    std::vector<ControlVector> m_controlVectors; // bounded by the AeroControlVector cards
};

} // namespace oos::aero
