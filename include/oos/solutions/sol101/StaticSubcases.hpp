#pragma once

#include "oos/assembly/loads/TemperatureField.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/ids/EntityId.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"
#include "oos/input/tables/PointIndex.hpp"

#include <compare>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <string_view>
#include <vector>

namespace oos::solutions
{

// The results of a deck without SUBCASE are numbered as subcase 1; O_o_Model gives its selections as the global
// section, subcase 0 of kind GLOBAL, and lists that section as the one subcase of the deck in the tables that name
// the subcases of a selection (the subcases of a design constraint).
inline constexpr base::EntityId GLOBAL_SUBCASE = 0;
inline constexpr base::EntityId SUBCASE_OF_A_DECK_WITHOUT_SUBCASES = 1;

// Additional concentrated loads for one static case, in structural g-set coordinates.
struct AppliedCaseLoads
{
    struct Entry { base::DofIndex dof; double value; };
    base::EntityId subcase = 0;
    std::span<const Entry> entries;
};

// What makes the initial strains of a subcase: its TEMPERATURE(LOAD), TEMPERATURE(INITIAL) and DEFORM sets.
// Two subcases of the same key have the same initial strains (their thermal and deformation loads, the strains their
// recovery subtracts).
struct InitialStrainKey
{
    std::optional<base::EntityId> temperatureLoad;
    std::optional<base::EntityId> temperatureInitial;
    std::optional<base::EntityId> deformation;

    [[nodiscard]] bool isEmpty() const noexcept { return !temperatureLoad && !deformation; }
    auto operator<=>(const InitialStrainKey&) const = default;
};

// One term of the initial strains of a SUBCOM: those of a key, times the coefficient of the subcases that have it.
struct CombinedInitialStrains
{
    double factor = 1.0;
    InitialStrainKey key;
};

// One subcase of a static analysis (Case Control SUBCASE, SUBCOM): the ID its results carry, the row of
// subcasesTable its selections come from (0 for the global section of a deck without SUBCASE), its selections, and
// for a SUBCOM the subcases it combines with their coefficients (SUBSEQ).
struct StaticSubcase
{
    base::EntityId label = 1;
    base::EntityId tableId = 0;
    std::optional<base::EntityId> spc;
    std::optional<base::EntityId> mpc;
    std::optional<base::EntityId> load;
    std::optional<base::EntityId> temperatureLoad;
    std::optional<base::EntityId> temperatureInitial;
    // DEFORM: the element deformation set of the subcase (Case Control DEFORM), an initial strain as the
    // temperatures are (assembly::TemperatureField).
    std::optional<base::EntityId> deformation;
    std::optional<base::EntityId> contact; // BCONTACT: the contact table of the subcase, glued contact
    std::optional<base::EntityId> nonStructuralMass;
    // DivergenceSelection: the AeroDivergence set of a static aeroelastic subcase (solutions::TrimSolution).
    std::optional<base::EntityId> divergence;
    // ComplexEigenMethodSelection: the ComplexEigenMethod whose number of roots the divergence finds (data contract
    // 79).
    std::optional<base::EntityId> complexMethod;
    // ControlScheduleSelection: the AeroControlSchedule set of a trim subcase.
    std::optional<base::EntityId> controlSchedule;
    bool isCombination = false;
    std::vector<base::EntityId> combined; // bounded by the subcases of the deck
    std::vector<double> coefficients;
    // The initial strains of a SUBCOM: those of the subcases it combines, each times its coefficient, one term per
    // key (staticSubcasesOf). Its element results subtract them, so that they are the combination of those of its
    // subcases, as its displacements are; the temperature and deformation sets it selects itself are not read.
    std::vector<CombinedInitialStrains> combinedStrains; // bounded by the subcases of the deck

    // Whether the subcase has initial strains: a thermal load (TEMPERATURE(LOAD)) or element deformations (DEFORM).
    [[nodiscard]] bool hasInitialStrains() const noexcept
    {
        return temperatureLoad.has_value() || deformation.has_value();
    }
    // The selections that make its initial strains, no longer any (a case solved without its loads: a mode).
    void dropInitialStrains() noexcept
    {
        temperatureLoad.reset();
        temperatureInitial.reset();
        deformation.reset();
    }
};

[[nodiscard]] InitialStrainKey initialStrainKeyOf(const StaticSubcase& subcase);

// Whether rigid elements of the model grow under the temperatures of the subcase: its displacements are then not those
// of its loads alone, as with an enforced displacement (assembly::RigidGrowth).
[[nodiscard]] bool hasRigidGrowth(const input::ModelSnapshot& snapshot, const StaticSubcase& subcase);

// The initial strains of a key (assembly::TemperatureField: its temperatures and its element deformations), or null
// for an empty key. Its problems go to `sink`.
[[nodiscard]] std::unique_ptr<assembly::TemperatureField> initialStrainsOf(const input::ModelSnapshot& snapshot,
                                                                           const input::PointIndex& points,
                                                                           const InitialStrainKey& key,
                                                                           base::MemoryBudget& budget,
                                                                           base::DiagnosticSink& sink);
// The initial strains of a subcase (initialStrainsOf its key; of a SUBCOM, those of its combinedStrains, each times
// its factor), or null without.
[[nodiscard]] std::unique_ptr<assembly::TemperatureField> initialStrainsOf(const input::ModelSnapshot& snapshot,
                                                                           const input::PointIndex& points,
                                                                           const StaticSubcase& subcase,
                                                                           base::MemoryBudget& budget,
                                                                           base::DiagnosticSink& sink);

// The subcases of a static analysis, in the order of the Case Control (SUBCASE, SUBCOM, SUBSEQ):
// - SUBCASE rows are solved (a deck without SUBCASE is solved as subcase 1, its selections those of the global
//   section, subcase 0 of O_o_Model's subcasesTable);
// - a SUBCOM is the linear combination of the results of the subcases it names with its SUBSEQ coefficients
//   (combined_subcases and coefficients of subcasesTable, as O_o_Model gives them): its displacements, SPC and MPC
//   forces and applied loads are combined, and its element results recovered from the combined displacements with the
//   temperatures of its own TEMPERATURE(LOAD) and the element deformations of its own DEFORM (in the
//   input format, the thermal strains and element deformations of a combination come from the SUBCOM's own commands,
//   none without them);
// - SYM, SYMCOM and REPCASE are refused with a diagnostic (symmetric half models and repeated output requests are not
//   supported).
// `asked` (the options of the run): the subcases to solve or combine, in that order; empty for every one. The subcases
// a SUBCOM asked for combines are solved with it. An ID the Case Control does not have throws std::invalid_argument.
[[nodiscard]] std::vector<StaticSubcase> staticSubcasesOf(const input::ModelSnapshot& snapshot,
                                                          const std::vector<base::EntityId>& asked,
                                                          base::DiagnosticSink& sink);

// An error Diagnostic ("unsupported-selection") for each of `subcases` that selects a non-structural mass set
// (NonStructMassSelection), for an analysis that forms its mass without the selected sets: `where` names it ("an
// analysis with superelements"), and ends the sentence "... is not implemented for".
void refuseSelectedMassSets(std::span<const StaticSubcase> subcases, std::string_view where,
                            base::DiagnosticSink& sink);

} // namespace oos::solutions
