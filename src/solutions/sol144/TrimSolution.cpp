#include "oos/solutions/sol144/TrimSolution.hpp"

#include "TrimStructure.hpp"
#include "oos/aero/divergence/DivergenceSystem.hpp"
#include "oos/aero/dlm/BodyInterference.hpp"
#include "oos/aero/dlm/SlenderBodyTheory.hpp"
#include "oos/aero/geometry/AeroBodies.hpp"
#include "oos/aero/supersonic/ConstantPressurePanels.hpp"
#include "oos/aero/supersonic/SupersonicBodies.hpp"
#include "oos/aero/trim/ControlSchedules.hpp"
#include "oos/aero/trim/RedundantTrimRule.hpp"
#include "oos/aero/trim/TrimCorrections.hpp"
#include "oos/aero/trim/UserVectors.hpp"
#include "oos/assembly/constraints/FormulationConstraints.hpp"
#include "oos/assembly/constraints/RigidGrowth.hpp"
#include "oos/base/errors/UnsupportedCardError.hpp"
#include "oos/solutions/common/AutomaticSupports.hpp"

#include <array>
#include <functional>
#include <map>

namespace oos::solutions
{

using namespace trim;

std::size_t TrimResults::loadIndex(base::EntityId id, bool hinge) const
{
    if (hinge)
    {
        const auto found = std::find_if(surfaceDefinitions.begin(), surfaceDefinitions.end(),
                                        [id](const auto& surface) { return surface.id == id; });
        if (found != surfaceDefinitions.end())
            return static_cast<std::size_t>(found - surfaceDefinitions.begin());
    }
    else
    {
        const auto found = std::find(boxIds.begin(), boxIds.end(), id);
        if (found != boxIds.end())
            return static_cast<std::size_t>(found - boxIds.begin());
    }
    throw std::invalid_argument(std::string("unknown trim ") + (hinge ? "control surface " : "box ") +
                                std::to_string(id));
}

namespace
{

// The output requests a trim answers in results of its own: the monitor points of integrated loads, whose loads every
// subcase gives (TrimSubcaseResult::monitorLoads), and the loads of the trimmed state on the grid points (a nodal
// table of kind "trimLoads", output::OutputPlan::trimLoads).
constexpr std::array<std::string_view, 2> GIVEN_BY_TRIM = {"MonitorPointOutput", "TrimLoadOutput"};
constexpr std::string_view TRIM_LOADS_KIND = "trimLoads";
// The load of a hinge moment monitor point that is its hinge moment: the moment about the y axis of its system, the
// hinge line (fx, fy, fz, mx, my, mz).
constexpr std::size_t HINGE_MOMENT_AXIS = 4;

// The counter of a new stage of the run ("assembly", "aerodynamics", "condensation", "factorisation", "flexibility",
// "trim"), or null without a monitor.
base::ProgressCounter* beginStage(ProgressMonitor* monitor, const char* stage, std::uint64_t total)
{
    return monitor == nullptr ? nullptr : &monitor->beginStage(stage, total);
}

void advance(base::ProgressCounter* counter) noexcept
{
    if (counter != nullptr)
        counter->advance();
}

// The limits of the trim of a subcase and the weights of its objective when its control surfaces are redundant
// (aero::TrimLimits): the position limits of each AeroControlSurface at the dynamic pressure of the case (those of its
// tables, ControlSurface::positionLimitsAt), its weight 1 / δ_max² (δ_max the larger of its two limits in magnitude),
// and a row per surface with a hinge moment limit: its moment for a unit value of each variable (`momentsOfVariable`:
// the hinge moments of every surface for the variable of an index of the case) and the part of it that does not depend
// on the variables (`fixedMoments`, one per surface).
aero::TrimLimits limitsOf(const aero::TrimCase& trimCase, const aero::TrimVariables& variables,
                          const std::function<std::vector<double>(std::size_t)>& momentsOfVariable,
                          std::span<const double> fixedMoments, base::MemoryBudget& budget)
{
    const std::size_t variableCount = trimCase.settings.size();
    const std::vector<aero::TrimVariables::ControlSurface>& surfaces = variables.controlSurfaces();
    aero::TrimLimits limits;
    limits.lower.assign(variableCount, -aero::TrimLimits::NONE);
    limits.upper.assign(variableCount, aero::TrimLimits::NONE);
    limits.weights.assign(variableCount, 0.0);
    std::vector<std::size_t> limited; // the surfaces with a hinge moment limit, bounded by the surfaces
    for (std::size_t s = 0; s < surfaces.size(); ++s)
    {
        const std::optional<std::size_t> x = trimCase.find(surfaces[s].label);
        if (!x)
            continue;
        const auto [lower, upper] = surfaces[s].positionLimitsAt(trimCase.dynamicPressure);
        limits.lower[*x] = lower;
        limits.upper[*x] = upper;
        const double largest = std::max(std::abs(lower), std::abs(upper));
        limits.weights[*x] = largest > 0.0 ? 1.0 / (largest * largest) : 1.0;
        if (surfaces[s].hingeMomentLower || surfaces[s].hingeMomentUpper)
            limited.push_back(s);
    }
    if (limited.empty())
        return limits;
    limits.rows = linalg::DenseMatrix(budget, limited.size(), variableCount, "hinge moment limits");
    for (std::size_t x = 0; x < variableCount; ++x)
    {
        const std::vector<double> moments = momentsOfVariable(x);
        for (std::size_t i = 0; i < limited.size(); ++i)
            limits.rows(i, x) = moments[limited[i]];
    }
    for (const std::size_t s : limited)
    {
        limits.rowOffsets.push_back(fixedMoments[s]);
        limits.rowLower.push_back(surfaces[s].hingeMomentLower.value_or(-aero::TrimLimits::NONE));
        limits.rowUpper.push_back(surfaces[s].hingeMomentUpper.value_or(aero::TrimLimits::NONE));
        limits.rowNames.push_back(base::concatenate({"the hinge moment of ", surfaces[s].label}));
    }
    return limits;
}

// The aerodynamic models of a run (trim::SideTable): those of the Mach numbers of its trim and divergence cases, one
// for each Mach number above 1 when a slender body of the model has an interference tube (its loads depend on the
// Mach number there: aero::SupersonicBodies::forceTerms).
SideTable sidesOfRun(const std::vector<std::optional<aero::TrimCase>>& trimCases,
                     const std::vector<std::optional<aero::DivergenceCase>>& divergenceCases,
                     const input::ModelSnapshot& snapshot, const aero::AeroReference& reference)
{
    std::vector<double> machs; // bounded by the cases
    for (const std::optional<aero::TrimCase>& trimCase : trimCases)
        if (trimCase)
            machs.push_back(trimCase->mach);
    for (const std::optional<aero::DivergenceCase>& divergence : divergenceCases)
        if (divergence)
            machs.insert(machs.end(), divergence->machs.begin(), divergence->machs.end());
    const aero::AeroBodies bodies(snapshot, reference);
    const bool hasTube = std::any_of(bodies.bodies().begin(), bodies.bodies().end(),
                                     [](const aero::AeroBody& body) { return body.hasInterference(); });
    return SideTable(machs, hasTube);
}

// The boxes of the flow regime of a Mach number and the slopes of a constraint set under unit pressures on them.
struct BoxSlopes
{
    const aero::AeroBoxes* boxes = nullptr;
    const linalg::DenseMatrix* slopes = nullptr;
};

// The divergence analysis of a subcase: at each Mach number of its AeroDivergence, the lowest divergence dynamic
// pressures of the structure whose slopes under unit box pressures are those `slopesAt` gives for the flow regime of
// the Mach number (E of its constraint set). A Mach number without a divergence, or with fewer roots than the card
// asks for, is said to `sink`.
DivergenceSubcaseResult divergenceOf(const aero::DivergenceCase& divergence,
                                     const std::function<BoxSlopes(double)>& slopesAt,
                                     const aero::AeroReference& reference, base::MemoryBudget& budget,
                                     base::DiagnosticSink& sink)
{
    DivergenceSubcaseResult result;
    result.subcase = divergence.subcase;
    result.divergenceSet = divergence.setId;
    result.rootCount = divergence.rootCount;
    result.extractedCount = divergence.extractedCount;
    result.methodId = divergence.methodId;
    result.methodName = divergence.methodName;
    for (const double mach : divergence.machs)
    {
        const aero::AeroBoxes& boxes = *slopesAt(mach).boxes;
        const linalg::DenseMatrix& slopes = *slopesAt(mach).slopes;
        const std::string where =
            base::concatenate({"AeroDivergence ", std::to_string(divergence.setId), ", Mach ", std::to_string(mach)});
        const linalg::DenseLu factor(
            aero::steadyNormalwashFactors(boxes, mach, reference.symmetryXz, reference.symmetryXy, budget), budget);
        if (factor.isSingular())
            throw base::SolverError(base::concatenate(
                {where, ": the aerodynamic influence matrix is singular at box row ",
                 std::to_string(factor.singularColumn()),
                 ": two boxes are at the same place or a box has no area; check the AeroLiftingPanel1 panels for "
                 "overlaps"}));
        aero::DivergenceRoots roots =
            aero::DivergenceSystem::solve(factor, slopes, divergence.rootCount, divergence.extractedCount, budget);
        const std::size_t found = std::min(roots.dynamicPressures.size(), divergence.rootCount);
        if (!roots.isComplete)
            sink.report(subcaseProblem(
                divergence.subcase, base::Severity::Warning, "divergence-search-stopped",
                base::concatenate({where, ": the search of the divergence roots stopped before they were all settled; ",
                                   std::to_string(found), " of the ", std::to_string(divergence.rootCount),
                                   " asked for are given, and a root may be missing; ask for fewer roots"})));
        else if (found == 0)
            sink.report(subcaseProblem(
                divergence.subcase, base::Severity::Information, "divergence-none",
                base::concatenate({where,
                                   ": the structure does not diverge: no dynamic pressure, however high, "
                                   "makes the aerodynamic loads of a deformation hold that deformation"})));
        else if (found < divergence.rootCount)
            sink.report(
                subcaseProblem(divergence.subcase, base::Severity::Information, "divergence-fewer-roots",
                               base::concatenate({where, ": the structure has ", std::to_string(found),
                                                  " divergence dynamic pressures, fewer than the ",
                                                  std::to_string(divergence.rootCount), " the card asks for"})));
        // the divergence pressures: the first rootCount roots
        std::vector<double> divergencePressures(roots.dynamicPressures.begin(),
                                                roots.dynamicPressures.begin() + static_cast<std::ptrdiff_t>(found));
        result.machs.push_back({mach, std::move(divergencePressures), std::move(roots.roots), roots.isComplete});
    }
    return result;
}

// The force map of a model with slender bodies: the forces of the lifting boxes as they are, those of the slender
// elements (aero::SlenderBodyTheory) and what the lifting surfaces give the bodies: through the images of the boxes
// below Mach 1 (aero::BodyInterference), by the pressure on the tubes at the Mach number `mach` above
// (aero::SupersonicBodies, for a model of its own: SideTable).
std::vector<aero::WeightTerm> bodyForceTerms(const aero::AeroBoxes& boxes, aero::SymmetryKeys keys,
                                             std::optional<double> mach, base::MemoryBudget& budget)
{
    std::vector<aero::WeightTerm> terms = aero::SlenderBodyTheory::forceTerms(boxes, keys);
    const std::vector<aero::WeightTerm> interference =
        mach ? aero::SupersonicBodies::forceTerms(boxes, *mach, keys, budget)
             : aero::BodyInterference::forceTerms(boxes, keys);
    terms.insert(terms.end(), interference.begin(), interference.end());
    return terms;
}

// Adds `more` to `values`, term by term.
template <typename Values, typename More>
void addTo(Values& values, const More& more)
{
    for (std::size_t k = 0; k < values.size(); ++k)
        values[k] += more[k];
}

// The IDs of the bodies whose interference with the lifting surfaces is not computed, as a list for a message; empty
// when it is computed for all.
std::string bodiesWithoutInterference(const aero::AeroBoxes& boxes)
{
    std::string ids;
    for (const aero::AeroBody& body : boxes.bodies().bodies())
        if (!body.hasInterference())
            ids += (ids.empty() ? "" : ", ") + std::to_string(body.id);
    return ids;
}

// The aerodynamic model of a run for the flow regime `regime` (trim::AeroSide), but for its monitor points; `mach`,
// that of a model above Mach 1 built for its Mach number (SideTable). `keepsLinearisation`: the run keeps its parts
// for design derivatives (the splines keep what their rate along a shape needs). Throws what its parts throw, and
// SolverError or UnsupportedCardError for what the trim does not take.
std::unique_ptr<AeroSide> aeroSideOf(aero::FlowRegime regime, std::optional<double> mach,
                                     const input::ModelSnapshot& snapshot, const aero::AeroReference& reference,
                                     bool keepsLinearisation, base::MemoryBudget& budget)
{
    auto side = std::make_unique<AeroSide>();
    side->boxes = std::make_unique<const aero::AeroBoxes>(snapshot, reference, budget, regime);
    const aero::AeroBoxes& boxes = *side->boxes;
    side->variables = std::make_unique<const aero::TrimVariables>(snapshot, reference, boxes);
    side->splines = std::make_unique<const aero::SplineMatrix>(snapshot, reference, boxes, budget, keepsLinearisation);
    const std::size_t n = boxes.size();
    // The direct matrix input: DownwashMatrix's normalwash and AeroPressureMatrix's pressures, a fixed trim variable
    // INTERCEPT of value 1; nothing is computed without them. Their design derivatives are the linearisation's as
    // built: w_0 and Δcp_e do not depend on the structure, so they drop out of the differentiated trim equations, taken
    // at the trimmed state, which holds their part.
    side->corrections = std::make_unique<const aero::TrimCorrections>(snapshot, boxes, budget);
    const aero::TrimCorrections& corrections = *side->corrections;
    // The weighting of the theoretical forces (AeroWeightingMatrix): the loads of the boxes on the structure, their
    // resultants and their hinge moments are those of the weighted forces. The slender bodies give their forces
    // through the same map (aero::SlenderBodyTheory::forceTerms): the box of a slender element holds its normalwash,
    // and its force is that of the slender body theory. With both, the weighting acts on the forces of the map, those
    // of the boxes and of the slender elements: the map is W·B (aero::weightedMap). Neither depends on the structure:
    // the design derivatives take the map as it is (TrimLinearisation).
    std::vector<aero::WeightTerm> terms = corrections.weightTerms();
    side->weightingName = corrections.weightSource();
    if (boxes.hasBodies())
    {
        const std::vector<aero::WeightTerm> bodyTerms =
            bodyForceTerms(boxes, {reference.symmetryXz, reference.symmetryXy}, mach, budget);
        side->weightingName = terms.empty() ? std::string("the slender bodies of the model (AeroBody2)")
                                            : base::concatenate({side->weightingName,
                                                                 " on the slender bodies of the "
                                                                 "model (AeroBody2)"});
        terms = terms.empty() ? bodyTerms : aero::weightedMap(terms, bodyTerms);
    }
    side->weighting = std::make_unique<const aero::ForceWeighting>(boxes, std::move(terms));
    const aero::ForceWeighting& weighting = *side->weighting;
    // The pressures given beside the lattice's (AeroPressureMatrix, an AeroPressureVector) are not theoretical: a
    // weighting, and the force map of the slender bodies, leave them as they are. With one they stay apart from the
    // pressures the lattice computes: their forces q·Δcp_e·A at the force points of their boxes load the structure
    // through the splines as loads of their own, and join the resultants, the hinge moments, the monitor points and
    // the box forces of the results unweighted. Without one the two are the same thing, and are summed.
    side->noWeighting = std::make_unique<const aero::ForceWeighting>(boxes, std::vector<aero::WeightTerm>{});
    side->hinges = std::make_unique<const aero::HingeMoments>(boxes, *side->variables, &weighting);
    side->plainHinges = std::make_unique<const aero::HingeMoments>(boxes, *side->variables);
    side->userAerodynamics = std::make_unique<const aero::UserVectors>(snapshot, reference, boxes);
    const base::Vec3 origin = reference.referenceOriginInAeroFrame();
    side->boxResultant = linalg::DenseMatrix(budget, 6, n, "box resultants");
    std::vector<double> unitForces(weighting.isIdentity() ? 0 : n, 0.0); // bounded by the boxes
    for (std::size_t j = 0; j < n; ++j)
    {
        if (weighting.isIdentity())
        {
            const base::Vec3 force = boxes[j].area * boxes[j].normal;
            storeResultant({force, base::cross(boxes[j].forcePoint - origin, force)}, side->boxResultant, j);
            continue;
        }
        unitForces[j] = boxes[j].area;
        storeResultant(weighting.resultantOf(weighting.centerLoadsOf(unitForces), origin), side->boxResultant, j);
        unitForces[j] = 0.0;
    }
    return side;
}

// A constraint set in the space of the boxes of one flow regime (trim::GroupSide): the flexibility of `structure`
// under the loads of the boxes of `side`, and with supports E_R = E − (S·K⁻¹·M·D_r)·m_rr⁻¹·(D_rᵀ·T), the slopes of the
// relieved loads, with m_rr⁻¹·(D_rᵀ·T) kept for the inertia of the free body. `subcase`: the first subcase of the set,
// for messages. Throws SolverError when the supports move no mass.
std::unique_ptr<GroupSide> groupSideOf(TrimStructure& structure, const AeroSide& side, const assembly::DofMap& dofMap,
                                       const aero::AeroReference& reference, const assembly::RigidBodyModes& rigidModes,
                                       base::EntityId subcase, const base::CancellationToken* cancellation,
                                       base::MemoryBudget& budget)
{
    auto groupSide = std::make_unique<GroupSide>();
    groupSide->flexibility = flexibilityOf(structure, dofMap, reference, *side.boxes, *side.splines, *side.weighting,
                                           rigidModes, cancellation, budget);
    const BoxFlexibility& flexibility = groupSide->flexibility;
    const std::size_t n = side.boxes->size();
    const std::size_t r = structure.supportCount();
    if (r == 0)
        return groupSide;
    linalg::DenseMatrix copy(budget, r, r, "support mass factor");
    for (std::size_t j = 0; j < r; ++j)
        for (std::size_t i = 0; i < r; ++i)
            copy(i, j) = flexibility.supportMass(i, j);
    groupSide->supportMass = std::make_unique<linalg::DenseLu>(std::move(copy), budget);
    if (groupSide->supportMass->isSingular())
        throw base::SolverError(base::concatenate({"subcase ", std::to_string(subcase),
                                                   ": the FreeBodySupport DOFs move no mass (D_rᵀ·M·D_r is "
                                                   "singular); support the rigid-body motions at "
                                                   "DOFs whose motion moves the mass of the model"}));
    linalg::DenseMatrix& supportAccelerationsOfBoxes = groupSide->supportAccelerationsOfBoxes;
    supportAccelerationsOfBoxes = linalg::DenseMatrix(budget, r, n, "support accelerations of boxes");
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t k = 0; k < r; ++k)
            supportAccelerationsOfBoxes(k, j) = flexibility.supportLoads(k, j);
    groupSide->supportMass->solve(supportAccelerationsOfBoxes.view());
    groupSide->relievedSlopes = linalg::DenseMatrix(budget, n, n, "relieved slopes E_R");
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t i = 0; i < n; ++i)
        {
            double correction = 0.0;
            for (std::size_t k = 0; k < r; ++k)
                correction += flexibility.inertialSlopes(i, k) * supportAccelerationsOfBoxes(k, j);
            groupSide->relievedSlopes(i, j) = flexibility.slopes(i, j) - correction;
        }
    return groupSide;
}

} // namespace

TrimResults TrimSolution::run(base::MemoryBudget& budget) const
{
    const input::ModelSnapshot& snapshot = *m_snapshot;
    // How a trim with redundant control surfaces chooses their deflections (the model parameter TrimRedundantRule).
    const aero::RedundantTrimRule redundantRule = aero::redundantTrimRuleOf(snapshot);
    const base::CancellationToken* cancellation = m_options.cancellation;
    base::ThreadPool* pool = m_options.pool;
    ProgressMonitor* monitor = m_options.monitor;
    advance(beginStage(monitor, "assembly", 1));
    TrimResults results;
    Stopwatch watch;
    base::DiagnosticSink sink;
    // The parts of the run, kept by a TrimLinearisation when the options ask for it, dropped at the return
    // otherwise.
    auto kept = std::make_unique<TrimLinearisation::State>();

    // 1. The support check, the elements, the subcases and their trim cases (every problem named in one pass); the DOF
    // map and the connectivity (AnalysisModel).
    std::vector<StaticSubcase>& subcases = kept->staticSubcases;
    std::vector<std::optional<aero::TrimCase>> trimCases;
    std::vector<std::optional<aero::DivergenceCase>> divergenceCases; // per subcase: its DivergenceSelection
    std::vector<std::vector<aero::ControlSchedule>> controlSchedules; // per subcase: its ControlScheduleSelection
    std::vector<output::OutputPlan>& plans = kept->outputPlans;       // bounded by the subcases
    AnalysisModelOptions modelOptions;
    modelOptions.index = m_options.snapshotIndex;
    modelOptions.checkCases = [&](base::DiagnosticSink& caseSink)
    {
        subcases = staticSubcasesOf(snapshot, m_options.subcases, caseSink);
        for (const StaticSubcase& subcase : subcases)
        {
            trimCases.emplace_back();
            divergenceCases.emplace_back();
            controlSchedules.emplace_back();
            plans.push_back(output::OutputPlan::forSubcase(snapshot, subcase.tableId, caseSink, m_options.cornerResults,
                                                           GIVEN_BY_TRIM));
            plans.back().addRequired(m_options.requiredOutputs);
            if (subcase.isCombination)
            {
                caseSink.report(
                    subcaseProblem(subcase.label, base::Severity::Error, "trim-subcase-combination",
                                   "a SubcaseCombination has no meaning in a static aeroelastic analysis (SOL 144); "
                                   "remove it"));
                continue;
            }
            // Case Control DEFORM: element deformations apply to SOLs 101, 105, 114 and 200 only (an error in the
            // other solution sequences).
            if (subcase.deformation)
                caseSink.report(
                    subcaseProblem(subcase.label, base::Severity::Error, "trim-applied-loads",
                                   "element deformations in a trim subcase (DeformationLoadSelection) are not "
                                   "applied in a static aeroelastic analysis "
                                   "(DeformationLoadSelection is for SOL 101, 105, 114 and 200 "
                                   "only); remove the DeformationLoadSelection selection"));
            trimCases.back() =
                aero::TrimCase::forSubcase(snapshot, subcase.label, subcase.tableId, m_options.links, caseSink);
            if (trimCases.back() && subcase.controlSchedule)
                controlSchedules.back() =
                    aero::ControlSchedules::forSet(snapshot, subcase.label, *subcase.controlSchedule, caseSink);
            if (subcase.divergence)
                divergenceCases.back() = aero::DivergenceCase::forSet(snapshot, subcase.label, *subcase.divergence,
                                                                      subcase.complexMethod, caseSink);
            if (!trimCases.back() && !subcase.divergence)
                caseSink.report(subcaseProblem(subcase.label, base::Severity::Error, "trim-missing",
                                               "a static aeroelastic subcase needs a TrimSelection or a "
                                               "DivergenceSelection selection in its Case Control (TrimSelection = n, "
                                               "DivergenceSelection = n), found neither"));
        }
    };
    // The volume of the requested structural outputs, before any element matrix is computed.
    modelOptions.checkBeforeConnectivity = [&](const assembly::ElementSet& elementSet, const assembly::DofMap& dofMap)
    {
        output::OutputVolumeEstimate estimate(elementSet, dofMap);
        const bool hasMset =
            snapshot.hasTable(input::TableRole::RigidElements) ||
            (snapshot.hasTable(input::TableRole::Spc) && snapshot.constraints().mpcReader().rowCount() > 0);
        for (const output::OutputPlan& plan : plans)
            estimate.addCase(plan, hasMset, [](const std::string&) { return true; });
        estimate.requireWithin(m_options.outputLimitBytes.value_or(
            static_cast<std::uint64_t>(OUTPUT_BUDGET_FRACTION * static_cast<double>(budget.available()))));
    };
    kept->model = std::make_unique<const AnalysisModel>(snapshot, AnalysisKind::StaticAeroelastic, budget, pool,
                                                        cancellation, sink, modelOptions);
    const AnalysisModel& model = *kept->model;
    const output::NodalResultBuilder tableBuilder(model.dofMap());
    const output::ElementResultBuilder elementTableBuilder(model.elementSet(), model.dofMap());
    const output::StiffnessRecovery stiffnessRecovery(model.elementSet(), model.dofMap(), pool);
    const assembly::ElementSet& elementSet = model.elementSet();
    const assembly::DofMap& dofMap = model.dofMap();
    const input::ParamTable* params = model.params();
    const auto gSize = static_cast<std::size_t>(dofMap.gSetSize());
    results.gSetSize = dofMap.gSetSize();
    const linalg::DenseKernels kernels(m_options.kernel, linalg::DenseKernelOptions{pool});

    // The aerodynamic model: the AeroStaticParams, the boxes, the trim variables, the splines and the hinge lines.
    advance(beginStage(monitor, "aerodynamics", 1));
    kept->reference = aero::AeroReference::read(snapshot);
    const aero::AeroReference& reference = kept->reference;
    // The aerodynamic models of the run (trim::AeroSide, trim::SideTable): the boxes laid out for the doublet lattice
    // below Mach 1 and for the panels of constant pressure above, with the trim variables, the splines, the hinge
    // lines and the direct matrix input read on them. The subcases of all of them share the structure: its assembly,
    // its factorisation and its results.
    kept->sideTable = sidesOfRun(trimCases, divergenceCases, snapshot, reference);
    const SideTable& sideTable = kept->sideTable;
    for (std::size_t index = 0; index < sideTable.size(); ++index)
        kept->sides.push_back(aeroSideOf(sideTable.regimeOf(index), sideTable.machOf(index), snapshot, reference,
                                         m_options.keepsLinearisation, budget));
    // What does not depend on the regime (the IDs of the boxes, the control surfaces, the bodies) is read on one.
    const AeroSide& anySide = *kept->sides.front();
    // The bodies whose interference with the lifting surfaces is left out (aero::BodyInterference).
    if (const std::string left = bodiesWithoutInterference(*anySide.boxes); !left.empty())
        sink.report(subcaseProblem(
            subcases.empty() ? 1 : subcases.front().label, base::Severity::Warning, "body-interference-not-computed",
            base::concatenate(
                {"the effect of the lifting surfaces on the slender bodies (AeroBody2) ", left,
                 " is not computed: it needs interference elements (AeroBody2.interferenceElemCount) and their "
                 "angles (AeroBodyProp2.angleListId1); these bodies carry their own forces and act on the lifting "
                 "surfaces, but the lift a wing carries over to them is missing"})));
    for (std::size_t j = 0; j < anySide.boxes->size(); ++j)
        results.boxIds.push_back((*anySide.boxes)[j].id);
    for (std::size_t s = 0; s < anySide.hinges->surfaceCount(); ++s)
        results.surfaces.push_back(anySide.hinges->labelOf(s));
    results.surfaceDefinitions = anySide.variables->controlSurfaces();
    results.referenceChord = reference.chord;
    results.referenceSpan = reference.span;
    results.referenceArea = reference.area;
    results.symmetryXz = reference.symmetryXz;
    results.symmetryXy = reference.symmetryXy;
    // {X}_REF = Rᵀ·({X}_BAS − o), R the axes of RCSID (columns) and o its origin.
    results.basicToReference = reference.referenceFrame.axes.transposed();
    results.referenceOffset = -1.0 * (results.basicToReference * reference.referenceFrame.origin);

    // The monitor points: the caller's MonitorIntegratedLoad1, then its own: the whole vehicle about the RCSID origin
    // in its axes (structural: every grid point; aerodynamic: every box), and the hinge moment of each component of
    // each AeroControlSurface about the origin of its system, the moment about its y axis: of its boxes, and of the
    // structural grid points of its AeroControlSurfaceNodes list, which carry its inertia.
    results.configuration = m_options.configuration;
    results.monitorPoints = m_options.monitorPoints;
    for (const bool isAerodynamic : {false, true})
    {
        output::MonitorPoint1Definition vehicle;
        vehicle.name = m_options.configuration;
        vehicle.label = "Full Vehicle Integrated Loads";
        vehicle.pointClass = "vehicleCoefficients";
        vehicle.isAerodynamic = isAerodynamic;
        vehicle.positionFrameId = reference.rigidBodyFrameId;
        vehicle.displacementFrameId = reference.rigidBodyFrameId;
        if (isAerodynamic)
            vehicle.ids = results.boxIds;
        else
            for (std::int32_t row = 0; row < dofMap.gridCount(); ++row)
                vehicle.ids.push_back(dofMap.gridId(row));
        results.monitorPoints.push_back(std::move(vehicle));
    }
    // The structural hinge moment points of each control surface (the places of `results.monitorPoints`), whose
    // inertia the hinge moments of the surface take away.
    std::vector<std::vector<std::size_t>> surfaceStructurePoints(anySide.variables->controlSurfaces().size());
    for (std::size_t s = 0; s < anySide.variables->controlSurfaces().size(); ++s)
    {
        const aero::TrimVariables::ControlSurface& surface = anySide.variables->controlSurfaces()[s];
        if (!surface.hasAllStructureNodes)
            sink.report(subcaseProblem(
                subcases.empty() ? 1 : subcases.front().label, base::Severity::Warning, "monitor-unresolved",
                base::concatenate({"an AeroControlSurfaceNodes of the control surface ", surface.label,
                                   " names an IdListSet1 that the model does not have; the inertia of the grid points "
                                   "of its lists that exist is in the hinge moment, that of the missing list is not: "
                                   "correct the card"})));
        // Per component, both named after the surface: the point of its boxes, and the point of the grid points of
        // its AeroControlSurfaceNodes list when it has one.
        for (const std::int32_t component : {1, 2})
        {
            const bool ofSecond = component == 2;
            const std::int32_t frameId = ofSecond ? surface.frameId2 : surface.frameId1;
            output::MonitorPoint1Definition hinge;
            hinge.name = surface.label;
            hinge.label = surface.label + "   - Control Surface Hinge Moment" + (ofSecond ? " (Second Axis)" : "");
            hinge.pointClass = "hingeMoment";
            hinge.axes = 5; // the moment about the hinge line, the y axis of the component's system
            hinge.positionFrameId = frameId;
            hinge.displacementFrameId = frameId;
            hinge.surfaceComponent = component;
            if (!ofSecond || surface.hasSecondComponent())
            {
                output::MonitorPoint1Definition boxes = hinge;
                const std::int32_t listId = ofSecond ? surface.aeroListId2 : surface.aeroListId1;
                boxes.component = std::to_string(listId != 0 ? listId : surface.id);
                boxes.isAerodynamic = true;
                const std::size_t begin = ofSecond ? surface.secondBegin : 0;
                const std::size_t end = ofSecond ? surface.boxes.size() : surface.secondBegin;
                for (std::size_t position = begin; position < end; ++position)
                    boxes.ids.push_back((*anySide.boxes)[surface.boxes[position]].id);
                results.monitorPoints.push_back(std::move(boxes));
            }
            const std::vector<std::int32_t>& nodes = ofSecond ? surface.structureNodes2 : surface.structureNodes1;
            if (nodes.empty())
                continue;
            const std::int32_t setId = ofSecond ? surface.structureSetId2 : surface.structureSetId1;
            hinge.component = setId != 0 ? std::to_string(setId) : std::string();
            hinge.ids = nodes;
            surfaceStructurePoints[s].push_back(results.monitorPoints.size());
            results.monitorPoints.push_back(std::move(hinge));
        }
        results.hasSurfaceStructure = results.hasSurfaceStructure || !surfaceStructurePoints[s].empty();
    }
    kept->surfaceStructurePoints = surfaceStructurePoints;
    // The MonitorDisplacement and the strips of the MonitorChordNormalCoeffs.
    results.monitorDisplacements = m_options.monitorDisplacements;
    for (const std::unique_ptr<AeroSide>& side : kept->sides)
    {
        if (!side)
            continue;
        for (std::size_t point = 0; point < results.monitorPoints.size(); ++point)
            side->monitors.emplace_back(results.monitorPoints[point], snapshot, dofMap, reference, *side->boxes);
        for (const output::MonitorDisplacementDefinition& definition : results.monitorDisplacements)
            side->displacementMonitors.emplace_back(definition, snapshot, dofMap, reference, *side->boxes);
        for (const output::ChordCoefficientsDefinition& definition : m_options.chordCoefficients)
            side->chordStrips.emplace_back(definition, *side->boxes);
    }
    for (const output::ChordStripCoefficients& strips : anySide.chordStrips)
        results.chordStrips.push_back({strips.definition(), strips.strips()});
    // A component the displacement of a monitor point does not fix in every direction it reports.
    for (const output::MonitorDisplacementPoint& point : anySide.displacementMonitors)
    {
        std::string undetermined;
        for (std::size_t component = 0; component < 6; ++component)
            if (point.reports(component) && !point.isDetermined(component))
                undetermined += std::to_string(component + 1);
        if (!undetermined.empty())
            sink.report(subcaseProblem(
                subcases.empty() ? 1 : subcases.front().label, base::Severity::Warning,
                "monitor-displacement-undetermined",
                base::concatenate({"the components ", undetermined, " of the MonitorDisplacement ",
                                   point.definition().name,
                                   " are not fixed by the sampled components of its points (one point off the "
                                   "monitor point, points on a line, boxes that only plunge); they are NaN: add "
                                   "points or components to the sample (INDDOF), or leave them out of AXES"})));
    }
    // The MonitorNodeForceSum3: the grid point forces of their elements and the loads TemperatureLoadFlag keeps at
    // their grid points, in the trimmed state (output::MonitorPoint3).
    results.monitorPoints3 = m_options.monitorPoints3;
    std::vector<output::MonitorPoint3> monitors3; // bounded by the monitor points
    for (const output::MonitorPoint3Definition& definition : results.monitorPoints3)
        monitors3.emplace_back(definition, snapshot, elementSet, dofMap);
    // The variables of each trim case, on the model of its Mach number.
    for (const std::optional<aero::TrimCase>& trimCase : trimCases)
        if (trimCase)
        {
            const AeroSide& side = *kept->sides[sideTable.indexOf(trimCase->mach)];
            checkVariables(*trimCase, *side.variables, *side.userAerodynamics, sink);
        }
    const bool hasUserVectors =
        std::any_of(kept->sides.begin(), kept->sides.end(),
                    [](const std::unique_ptr<AeroSide>& side) { return side && !side->userAerodynamics->isEmpty(); });

    // The SPC forces (K·u − P − the MPC forces on the s and r sets: the reactions of the SPCs, zero at the supports to
    // round-off) and the MPC forces of the element forces K·u and of the loads P acting at the grid points; the
    // element formulation's supports reported at their grid points, its relations left out of the MPC forces (they
    // are no card of the model).
    const auto constraintForcesOf = [&](const TrimStructure& structure, std::span<const double> elementForces,
                                        std::span<const double> acting, std::span<double> spcForces,
                                        std::span<double> mpcForces)
    {
        structure.gm().computeMpcForces(elementForces, acting, mpcForces);
        const std::span<const std::uint8_t> isConstrained = structure.isConstrained();
        for (std::size_t dof = 0; dof < gSize; ++dof)
            spcForces[dof] = isConstrained[dof] != 0 ? elementForces[dof] - acting[dof] - mpcForces[dof] : 0.0;
        structure.carryDerivedReactions(spcForces);
        if (structure.gm().hasFormulationRows())
            structure.gm().computeMpcForces(elementForces, acting, mpcForces,
                                            assembly::RigidElimination::Rows::OfCards);
    };

    // The forces the automatic constraint of singular degrees of freedom takes, told once for the run.
    AutomaticSupports automaticSupports(dofMap, dofMap.extent());
    // The structural results of a trimmed state (the tables its output plan asks for): the displacements, the applied
    // loads (the aerodynamic loads on the structure and the inertial loads, whose resultant is
    // zero in the supported directions), the SPC forces, the MPC forces, the element results, the grid point forces
    // and the strain energy.
    const auto recoverStructure =
        [&](base::EntityId subcase, const output::OutputPlan& plan, std::span<const double> displacements,
            std::span<const double> applied, std::span<const double> thermalLoads,
            const elements::ElementTemperatures* temperatures, std::span<const double> supportAccelerations,
            const TrimStructure& structure, std::span<const CondensedStatics::CaseWeight> cases,
            std::span<const std::vector<elements::ElementLineLoad>> lineLoads, base::MemoryBudget& recoveryBudget,
            output::ResultArrays& arrays, std::vector<std::array<double, 6>>& monitor3Loads)
    {
        base::BudgetedBuffer<double> elementForces(recoveryBudget, gSize, "trimmed K u");
        std::vector<output::StiffnessRecovery::UnitRow> unitRows; // the condensed path's units not recovered
        structure.elementForces(displacements, supportAccelerations, cases, elementForces.span(), unitRows,
                                recoveryBudget);
        // What acts on the grid points beside the elements' K·u: the applied loads, and with temperatures their
        // equivalent loads (the forces of the elements are K·u − P_T), which no output shows as a load.
        base::BudgetedBuffer<double> withThermal(recoveryBudget, thermalLoads.empty() ? 0 : gSize,
                                                 "trimmed loads with the thermal ones");
        for (std::size_t dof = 0; dof < withThermal.size(); ++dof)
            withThermal[dof] = applied[dof] + thermalLoads[dof];
        const std::span<const double> acting = thermalLoads.empty() ? applied : withThermal.span();
        base::BudgetedBuffer<double> mpcForces(recoveryBudget, gSize, "trimmed MPC forces");
        base::BudgetedBuffer<double> spcForces(recoveryBudget, gSize, "trimmed SPC forces");
        constraintForcesOf(structure, elementForces.span(), acting, spcForces.span(), mpcForces.span());
        const std::span<const std::uint8_t> isConstrained = structure.isConstrained();
        automaticSupports.observe(subcase, acting, spcForces.span(), structure.isHeld(), structure.spcSet(), {});
        const bool hasMset = structure.gm().rowCount() > 0;
        // The MonitorNodeForceSum3 sum the rows appliedLoad, singlePointConstrForce and multiPointConstrForce of the
        // grid point forces with the element rows.
        const output::MonitorNodalLoads nodal{
            applied, spcForces.span(), hasMset ? std::span<const double>(mpcForces.span()) : std::span<const double>()};
        for (const output::MonitorPoint3& monitor : monitors3)
            monitor3Loads.push_back(monitor.loadsOf(elementSet, displacements, nodal, temperatures));
        const auto addNodal = [&](output::OutputKind kind, std::span<const double> values)
        {
            const output::OutputRequestPlan& request = plan.of(kind);
            if (!request.isRequested)
                return;
            arrays.nodalTables.push_back(tableBuilder.build(std::string(output::tableKindOf(kind)), subcase, values,
                                                            recoveryBudget, request.isAll, request.members));
        };
        addNodal(output::OutputKind::Displacement, displacements);
        addNodal(output::OutputKind::AppliedLoads, applied);
        // The loads of the trimmed state (TRIMF): the same loads, asked for apart (the aerodynamic loads of the
        // elastic restrained state, the applied loads and the inertial loads, P = P_aero + P_applied − M·a).
        if (plan.trimLoads().isRequested)
            arrays.nodalTables.push_back(tableBuilder.build(std::string(TRIM_LOADS_KIND), subcase, applied,
                                                            recoveryBudget, plan.trimLoads().isAll,
                                                            plan.trimLoads().members));
        addNodal(output::OutputKind::SpcForces, spcForces.span());
        if (hasMset)
            addNodal(output::OutputKind::MpcForces, mpcForces.span());
        const output::ElementOutputSelection selection = output::elementSelectionOf(plan);
        elementTableBuilder.build(subcase, displacements, lineLoads, recoveryBudget, arrays.elementTables, pool,
                                  cancellation, temperatures, &selection);
        if (plan.of(output::OutputKind::StrainEnergy).isRequested)
            stiffnessRecovery.strainEnergy(subcase, displacements, plan.of(output::OutputKind::StrainEnergy),
                                           recoveryBudget, arrays.elementTables, cancellation);
        if (plan.of(output::OutputKind::GridPointForces).isRequested)
        {
            output::StiffnessRecovery::NodalState nodal;
            nodal.displacements = displacements;
            nodal.appliedLoads = applied;
            nodal.spcForces = spcForces.span();
            nodal.mpcForces = mpcForces.span();
            nodal.isConstrained = isConstrained;
            nodal.temperatures = temperatures;
            nodal.spc = structure.spcSet();
            nodal.relations = &structure.gm();
            const output::OutputRequestPlan& request = plan.of(output::OutputKind::GridPointForces);
            const std::optional<output::StiffnessRecovery::CondensedUnits> units = structure.condensedUnits(unitRows);
            arrays.gridPointForceTables.push_back(
                units ? stiffnessRecovery.gridPointForces(subcase, nodal, request, *units, recoveryBudget, cancellation)
                      : stiffnessRecovery.gridPointForces(subcase, nodal, request, recoveryBudget, cancellation));
        }
    };
    // The loads of each MonitorNodeForceSum3 under one part of the trimmed loads alone: the loads P (g set; empty:
    // none) and the support accelerations a (r; empty: none) on the structure held at its supports,
    // u = K_ll⁻¹·(P − M·D_r·a), the loads acting at the grid points P − M·D_r·a and the constraint forces of u. The
    // full path only: the condensed one solves loads at its interface points, not those inside its units.
    const auto freeBodyLoadsOf = [&](TrimStructure& structure, std::span<const double> loads,
                                     std::span<const double> accelerations, base::MemoryBudget& solveBudget)
    {
        const std::size_t r = structure.supportCount();
        const bool isAccelerated = !accelerations.empty() && r > 0;
        linalg::DenseMatrix column(solveBudget, gSize, 1, "free body loads");
        for (std::size_t dof = 0; dof < loads.size(); ++dof)
            column(dof, 0) = loads[dof];
        linalg::DenseMatrix motion(solveBudget, r, isAccelerated ? 1 : 0, "free body accelerations");
        base::BudgetedBuffer<double> acting(solveBudget, gSize, "free body acting loads");
        for (std::size_t dof = 0; dof < gSize; ++dof)
            acting[dof] = column(dof, 0);
        if (isAccelerated)
            for (std::size_t k = 0; k < r; ++k)
            {
                motion(k, 0) = accelerations[k];
                for (std::size_t dof = 0; dof < gSize; ++dof)
                    acting[dof] -= structure.massModes()(dof, k) * accelerations[k];
            }
        linalg::DenseMatrix displacements(solveBudget, gSize, 1, "free body displacements");
        structure.solve(column.view(), motion.view(), displacements.view(), true, solveBudget);
        const std::span<const double> solved(&displacements(0, 0), gSize);
        base::BudgetedBuffer<double> elementForces(solveBudget, gSize, "free body K u");
        std::vector<output::StiffnessRecovery::UnitRow> unitRows; // none on the full path
        structure.elementForces(solved, isAccelerated ? accelerations : std::span<const double>(), {},
                                elementForces.span(), unitRows, solveBudget);
        base::BudgetedBuffer<double> mpcForces(solveBudget, gSize, "free body MPC forces");
        base::BudgetedBuffer<double> spcForces(solveBudget, gSize, "free body SPC forces");
        constraintForcesOf(structure, elementForces.span(), acting.span(), spcForces.span(), mpcForces.span());
        const output::MonitorNodalLoads nodal{
            acting.span(), spcForces.span(),
            structure.gm().rowCount() > 0 ? std::span<const double>(mpcForces.span()) : std::span<const double>()};
        std::vector<std::array<double, 6>> sums; // bounded by the monitor points
        for (const output::MonitorPoint3& monitor : monitors3)
            sums.push_back(monitor.loadsOf(elementSet, solved, nodal, nullptr));
        return sums;
    };

    const base::Vec3 origin = reference.referenceOriginInAeroFrame();
    kept->rigidModes =
        std::make_unique<const assembly::RigidBodyModes>(dofMap, reference.referenceFrame.origin, budget);
    const assembly::RigidBodyModes& rigidModes = *kept->rigidModes;

    // The constraint sets of the subcases and their supports: one assembly and factorisation per set.
    const input::ConstraintTable* constraints =
        snapshot.hasTable(input::TableRole::Spc) ? &snapshot.constraints() : nullptr;
    std::vector<std::vector<base::DofIndex>> supports(subcases.size());
    for (std::size_t s = 0; s < subcases.size(); ++s)
        supports[s] = assembly::supportDofsOf(snapshot, dofMap, subcases[s].tableId, sink);
    // The enforced motions a subcase's load set brings (EnforcedMotionConstr): their DOFs join the constrained ones,
    // so that two subcases share a constraint set only with the same ones. Both paths apply them and the enforced
    // values of the SPC cards (the condensed path with the subcase's own loads, CondensedStatics::solveCases), with or
    // without design derivatives: the trimmed state holds Y on its constrained DOFs, so that the design's −∂K·u of an
    // element there carries −∂K_fs·Y, and Y does not move with the design.
    const std::vector<base::EntityId> enforcedSets = assembly::SpcSet::enforcedSetIds(constraints);
    std::vector<std::vector<input::LoadTerm>> enforcedTerms(subcases.size());
    for (std::size_t s = 0; s < subcases.size(); ++s)
        enforcedTerms[s] = assembly::SpcSet::enforcedTermsOf(snapshot.findLoads(), enforcedSets, subcases[s].load);
    stopOnErrors(sink, "the trim cases");
    const auto hasSameEnforcedTerms = [&](std::size_t a, std::size_t b)
    {
        return std::equal(enforcedTerms[a].begin(), enforcedTerms[a].end(), enforcedTerms[b].begin(),
                          enforcedTerms[b].end(), [](const input::LoadTerm& x, const input::LoadTerm& y)
                          { return x.set == y.set && x.factor == y.factor; });
    };
    std::vector<std::vector<std::size_t>> groups; // bounded by the subcases
    for (std::size_t s = 0; s < subcases.size(); ++s)
    {
        bool isPlaced = false;
        for (std::vector<std::size_t>& group : groups)
        {
            const StaticSubcase& first = subcases[group.front()];
            if (first.spc == subcases[s].spc && first.mpc == subcases[s].mpc && first.contact == subcases[s].contact &&
                supports[group.front()] == supports[s] && hasSameEnforcedTerms(group.front(), s))
            {
                group.push_back(s);
                isPlaced = true;
                break;
            }
        }
        if (!isPlaced)
            groups.push_back({s});
    }
    results.timings.setup += watch.lap();

    // The condensed path: the units of the plan condensed once for every constraint set, with
    // their six inertial patterns when a set has supports (the inertial loads of the trim are rigid-body accelerations,
    // CondensedStructure), the units whose outputs are asked for and those of the elements of a MonitorNodeForceSum3
    // recovered.
    kept->plan = m_options.condensation;
    std::unique_ptr<assembly::LoadVectorBuilder>& loadBuilder = kept->loadBuilder;
    if (!m_options.condensation &&
        (hasUserVectors || std::any_of(subcases.begin(), subcases.end(), [](const StaticSubcase& subcase)
                                       { return subcase.load || subcase.temperatureLoad; })))
        loadBuilder = std::make_unique<assembly::LoadVectorBuilder>(elementSet, dofMap, budget);
    std::vector<assembly::SpcSet>& spcSets = kept->spcSets; // per subcase
    std::vector<std::size_t>& solved = kept->solved;        // bounded by the subcases
    std::unique_ptr<CondensedStatics>& condensed = kept->condensed;
    std::vector<output::OutputPlan> condensedPlans; // per subcase
    // On the condensed path the forces of the trim variables on the structure (AeroForceVector) are load cases of
    // their own, solved as the subcases' own loads are (CondensedStatics::solveCases) so that loads on the interiors of
    // the units act too: a subcase for each load set and each constraint set with trim subcases (`forceCases`), with
    // the label, the constraints and the contact of the set's first subcase, the loads of the set alone and no output.
    // Its constraint set is the first subcase's without enforced values: the full path takes the loads of the set
    // only.
    std::vector<std::map<std::int32_t, std::size_t>> forceCases(groups.size()); // per group: load set → subcase
    if (m_options.condensation)
    {
        loadBuilder = std::make_unique<assembly::LoadVectorBuilder>(elementSet, dofMap, budget);
        spcSets.reserve(subcases.size());
        for (std::size_t s = 0; s < subcases.size(); ++s)
        {
            // With the supports the element formulation derives on its edges and faces (none for most).
            spcSets.push_back(
                assembly::withFormulationSupports(assembly::SpcSet(constraints, snapshot.findLoads(), dofMap,
                                                                   subcases[s].spc, subcases[s].load, budget, sink),
                                                  dofMap, model.formulation(), model.layoutKind(), budget, sink));
            solved.push_back(s);
        }
        for (std::size_t g = 0; g < groups.size(); ++g)
        {
            std::vector<std::int32_t> loadSets; // bounded by the AeroForceVector cards
            for (const std::size_t s : groups[g])
                if (trimCases[s])
                {
                    const std::vector<std::int32_t> sets =
                        kept->sides[sideTable.indexOf(trimCases[s]->mach)]->userAerodynamics->structureLoadSets();
                    loadSets.insert(loadSets.end(), sets.begin(), sets.end());
                }
            std::sort(loadSets.begin(), loadSets.end());
            loadSets.erase(std::unique(loadSets.begin(), loadSets.end()), loadSets.end());
            const std::size_t first = groups[g].front();
            // The load case of a force vector would hold the DOFs of these enforced motions in no subcase, which the
            // units then do not hold everywhere.
            if (!loadSets.empty() && !enforcedTerms[first].empty())
                sink.report(subcaseProblem(
                    subcases[first].label, base::Severity::Error, "trim-enforced",
                    "the forces of trim variables on the structure (AeroForceVector) beside enforced displacements of "
                    "the load set (EnforcedMotionConstr in the StaticLoadSelection set) are taken on the full path "
                    "only in this version; give the enforced displacements on the SinglePointConstr cards, or solve "
                    "without a condensation plan"));
            for (const std::int32_t loadSet : loadSets)
            {
                StaticSubcase forceCase;
                forceCase.label = subcases[first].label;
                forceCase.tableId = subcases[first].tableId;
                forceCase.spc = subcases[first].spc;
                forceCase.mpc = subcases[first].mpc;
                forceCase.contact = subcases[first].contact;
                forceCase.load = loadSet;
                forceCases[g][loadSet] = subcases.size();
                spcSets.push_back(spcSets[first].withoutEnforcedValues(loadSet, budget));
                solved.push_back(subcases.size());
                subcases.push_back(std::move(forceCase));
                plans.push_back(output::OutputPlan{});
            }
        }
        stopOnErrors(sink, "the constraints");
        CondensedStatics::Inputs condensedInputs;
        condensedInputs.snapshot = &snapshot;
        condensedInputs.model = &model;
        condensedInputs.plan = m_options.condensation.get();
        condensedInputs.loads = loadBuilder.get();
        condensedInputs.subcases = subcases;
        condensedInputs.spcSets = spcSets;
        condensedInputs.solved = solved;
        condensedInputs.plans = plans;
        condensedInputs.recoveredUnits = m_options.recoveredUnits;
        for (const output::MonitorPoint3Definition& definition : m_options.monitorPoints3)
            condensedInputs.elementsToRecover.insert(condensedInputs.elementsToRecover.end(),
                                                     definition.elements.begin(), definition.elements.end());
        std::sort(condensedInputs.elementsToRecover.begin(), condensedInputs.elementsToRecover.end());
        // The grid points of a structural MonitorDisplacement, whose displacements the point reads (those of an
        // aerodynamic one move the boxes through the splines, whose points stay on the boundaries).
        for (const output::MonitorDisplacementDefinition& definition : m_options.monitorDisplacements)
            if (!definition.isAerodynamic)
                condensedInputs.pointsToRecover.insert(condensedInputs.pointsToRecover.end(), definition.ids.begin(),
                                                       definition.ids.end());
        std::sort(condensedInputs.pointsToRecover.begin(), condensedInputs.pointsToRecover.end());
        condensedInputs.hasInertiaRelief = std::any_of(
            supports.begin(), supports.end(), [](const std::vector<base::DofIndex>& set) { return !set.empty(); });
        condensedInputs.kernels = &kernels;
        condensedInputs.pool = pool;
        condensedInputs.cancellation = cancellation;
        condensedInputs.cache = m_options.cache;
        condensedInputs.cacheModelTag = m_options.cacheModelTag;
        condensedInputs.plansOnly = m_options.plansCondensedMemory;
        advance(beginStage(monitor, "condensation", 1));
        condensed = std::make_unique<CondensedStatics>(condensedInputs, budget, sink);
        if (m_options.plansCondensedMemory)
        {
            results.path = AnalysisPath::Condensed;
            results.condensed = condensed->record();
            results.diagnostics = sink.diagnostics();
            return results;
        }
        for (const output::OutputPlan& plan : plans)
            condensedPlans.push_back(condensed->outputPlanOf(plan));
        results.path = AnalysisPath::Condensed;
        results.timings.assembly += watch.lap();
    }

    for (std::size_t groupIndex = 0; groupIndex < groups.size(); ++groupIndex)
    {
        const std::vector<std::size_t>& group = groups[groupIndex];
        checkCancelled(cancellation);
        advance(beginStage(monitor, "factorisation", 1));
        const StaticSubcase& first = subcases[group.front()];
        const std::vector<base::DofIndex>& supportDofs = supports[group.front()];
        if (supportDofs.size() > assembly::MAX_SUPPORT_DOFS)
            sink.report(subcaseProblem(
                first.label, base::Severity::Error, "trim-too-many-supports",
                base::concatenate({"the trim takes at most six FreeBodySupport DOFs (a statically "
                                   "determinate support), found ",
                                   std::to_string(supportDofs.size()), "; keep one DOF per rigid-body motion"})));
        kept->groups.push_back(std::make_unique<TrimGroup>());
        TrimGroup& keptGroup = *kept->groups.back();
        keptGroup.sides.resize(sideTable.size());
        std::optional<assembly::SpcSet>& groupSpc = keptGroup.spc;
        // With the supports the element formulation derives from them (its edges and faces), and the enforced
        // motions of the load set of the group's subcases (the same for all of them).
        if (!condensed)
            groupSpc.emplace(assembly::withFormulationSupports(
                assembly::SpcSet(constraints, snapshot.findLoads(), dofMap, first.spc,
                                 enforcedTerms[group.front()].empty() ? std::nullopt : first.load, budget, sink),
                dofMap, model.formulation(), model.layoutKind(), budget, sink));
        const assembly::SpcSet& spc = condensed ? spcSets[group.front()] : *groupSpc;
        // The enforced displacements Y of the set on the g set (the m set from Gm), and what a displacement field of
        // the full path gains from them: Y on its constrained DOFs, and its m set again (the condensed path's load
        // cases hold them already).
        const std::span<const assembly::EnforcedDisplacement> enforcedValues = spc.enforcedDisplacements();
        const auto addEnforced = [&](const TrimStructure& structure, std::span<double> displacements)
        {
            for (const assembly::EnforcedDisplacement& value : enforcedValues)
                displacements[static_cast<std::size_t>(value.dof)] = value.value;
            structure.gm().expandToG(displacements);
        };
        stopOnErrors(sink, "the assembly");

        const ConstraintSelection selection{first.label, first.spc, first.mpc, std::nullopt, first.contact};
        std::optional<ConstrainedSystem>& system = keptGroup.system;
        std::optional<linalg::BlockSparseMatrix>& mass = keptGroup.mass;
        std::optional<FsetSolver>& solver = keptGroup.solver;
        std::unique_ptr<TrimStructure>& structure = keptGroup.structure;
        CondensedStructure* condensedStructure = nullptr; // the condensed path's structure (null on the full path)
        if (condensed)
        {
            // The interface problem of the set with its supports held (CondensedStatics::prepareLoadGroup).
            CondensedStatics::GroupInputs groupInputs;
            groupInputs.constraintSet = static_cast<std::int32_t>(groupIndex);
            groupInputs.cases = group;
            groupInputs.spc = &spc;
            groupInputs.supports = supportDofs;
            groupInputs.selection = selection;
            groupInputs.pivotPolicy = pivotPolicyOf(params, first.label, sink);
            groupInputs.singularity = assembly::SingularityOptions::fromParams(params, first.label, sink);
            groupInputs.referencePoint = reference.referenceFrame.origin;
            CondensedStatics::LoadGroup loadGroup = condensed->prepareLoadGroup(groupInputs, budget, sink);
            if (!loadGroup.singularityTable.empty())
                results.singularityTables.push_back(loadGroup.singularityTable);
            results.largestLsetSize =
                std::max<std::int64_t>(results.largestLsetSize, loadGroup.interface->equationCount());
            results.timings.factorisation += watch.lap();
            auto made = std::make_unique<CondensedStructure>(*condensed, std::move(loadGroup), spc, supportDofs,
                                                             rigidModes, reference.referenceFrame.axes, budget);
            condensedStructure = made.get();
            structure = std::move(made);
        }
        else
        {
            ConstrainedSystemOptions systemOptions;
            systemOptions.spc = &spc;
            systemOptions.supportDofs = supportDofs;
            system.emplace(model, selection, budget, pool, cancellation, sink, systemOptions);
            if (!system->singularityTable().empty())
                results.singularityTables.push_back(system->singularityTable());
            stopOnErrors(sink, "the assembly");
            mass.emplace(system->pattern(), budget, "mass Mgg");
            const assembly::NonStructuralMassShares shares(elementSet);
            assembly::MassAssembler(elementSet, dofMap, shares,
                                    assembly::MassAssemblyOptions::fromParams(params, first.label, sink))
                .assemble(*mass, pool, cancellation);
            results.timings.assembly += watch.lap();

            FsetSolverOptions solverOptions;
            solverOptions.pivotPolicy = pivotPolicyOf(params, first.label, sink);
            solverOptions.cancellation = cancellation;
            solverOptions.unreducedStiffness = system->kgg();
            solver.emplace(system->knn(), system->graph(), dofMap, system->solveSets(), kernels, solverOptions, budget,
                           pool);
            results.largestLsetSize = std::max<std::int64_t>(results.largestLsetSize, solver->equationCount());
            results.timings.factorisation += watch.lap();
            structure = std::make_unique<FullStructure>(*system, *solver, *mass, rigidModes,
                                                        reference.referenceFrame.axes, cancellation, budget);
        }

        // The set in the space of the boxes of each flow regime its subcases are in (trim::GroupSide).
        advance(beginStage(monitor, "flexibility", 1));
        const std::size_t r = structure->supportCount();
        const auto requireSide = [&](double mach)
        {
            const std::size_t index = sideTable.indexOf(mach);
            if (!keptGroup.sides[index])
                keptGroup.sides[index] = groupSideOf(*structure, *kept->sides[index], dofMap, reference, rigidModes,
                                                     first.label, cancellation, budget);
        };
        for (const std::size_t s : group)
        {
            if (trimCases[s])
                requireSide(trimCases[s]->mach);
            for (const double mach : divergenceCases[s] ? divergenceCases[s]->machs : std::vector<double>{})
                requireSide(mach);
        }
        results.timings.flexibility += watch.lap();
        // The condensed path's load cases of the force vectors on the set, each solved once (with its units recovered:
        // its displacements join the trimmed state's) when a subcase first reads it.
        std::map<std::int32_t, CondensedStatics::CaseLoads> forceCaseLoads; // by load set
        const auto forceCaseOf = [&](std::int32_t loadSet) -> const CondensedStatics::CaseLoads&
        {
            auto found = forceCaseLoads.find(loadSet);
            if (found == forceCaseLoads.end())
            {
                const std::array<std::size_t, 1> cases{forceCases[groupIndex].at(loadSet)};
                found = forceCaseLoads.emplace(loadSet, condensedStructure->solveCases(cases, true, budget)).first;
            }
            return found->second;
        };

        base::ProgressCounter* trimmed = beginStage(monitor, "trim", group.size());
        for (const std::size_t s : group)
        {
            checkCancelled(cancellation);
            advance(trimmed);
            if (divergenceCases[s])
            {
                results.divergence.push_back(divergenceOf(
                    *divergenceCases[s],
                    [&](double mach)
                    {
                        const std::size_t index = sideTable.indexOf(mach);
                        return BoxSlopes{kept->sides[index]->boxes.get(), &keptGroup.sides[index]->flexibility.slopes};
                    },
                    reference, budget, sink));
                // What the derivatives of its roots read (TrimLinearisation::divergenceDirections).
                if (m_options.keepsLinearisation)
                    kept->divergences.push_back({subcases[s].label, groupIndex, results.divergence.back().machs});
                results.timings.divergence += watch.lap();
            }
            if (!trimCases[s])
                continue;
            const aero::TrimCase& trimCase = *trimCases[s];
            // The aerodynamic model of the flow regime of the case, and the set in the space of its boxes.
            const std::size_t sideIndex = sideTable.indexOf(trimCase.mach);
            const AeroSide& side = *kept->sides[sideIndex];
            GroupSide& groupSide = *keptGroup.sides[sideIndex];
            const aero::AeroBoxes& boxes = *side.boxes;
            const std::size_t n = boxes.size();
            const aero::TrimVariables& variables = *side.variables;
            const aero::SplineMatrix& splines = *side.splines;
            const aero::TrimCorrections& corrections = *side.corrections;
            const bool hasIntercept = !corrections.isEmpty();
            const aero::ForceWeighting& weighting = *side.weighting;
            const aero::ForceWeighting& noWeighting = *side.noWeighting;
            // With a weighting, the pressures given beside the lattice's stay apart from those it computes.
            const bool keepsGivenApart = !weighting.isIdentity();
            const aero::HingeMoments& hinges = *side.hinges;
            const aero::HingeMoments& plainHinges = *side.plainHinges;
            const aero::UserVectors& userAerodynamics = *side.userAerodynamics;
            const std::vector<output::MonitorPoint1>& monitors = side.monitors;
            const linalg::DenseMatrix& boxResultant = side.boxResultant;
            const BoxFlexibility& flexibility = groupSide.flexibility;
            const linalg::DenseMatrix& relievedSlopes = groupSide.relievedSlopes;
            const linalg::DenseMatrix& supportAccelerationsOfBoxes = groupSide.supportAccelerationsOfBoxes;
            const std::unique_ptr<linalg::DenseLu>& supportMass = groupSide.supportMass;
            std::optional<double>& factorMach = groupSide.factorMach;
            linalg::DenseMatrix& normalwash = groupSide.normalwash;
            // The hinge moment of the inertial loads M·D_r of a unit acceleration of each FreeBodySupport DOF on the
            // structural grid points of each control surface (its structural hinge moment points, each component about
            // its own hinge line): surfaces × r, zero for a surface without AeroControlSurfaceNodes. The hinge moment
            // of a surface is that of the air on its boxes less that of its inertia, the mass times the acceleration
            // (the balance of the monitor points): what turns it about its hinge line in the accelerated vehicle.
            std::vector<double> inertialHinges(hinges.surfaceCount() * r, 0.0);
            {
                std::vector<double> massMode(gSize, 0.0); // M·D_r of one support DOF
                for (std::size_t k = 0; k < r; ++k)
                {
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        massMode[dof] = structure->massModes()(dof, k);
                    for (std::size_t surface = 0; surface < surfaceStructurePoints.size(); ++surface)
                        for (const std::size_t point : surfaceStructurePoints[surface])
                            inertialHinges[surface * r + k] +=
                                monitors[point].loadsOfStructure(massMode)[HINGE_MOMENT_AXIS];
                }
            }
            // The inertial hinge moment of each surface for the support accelerations `supportAcceleration` (r).
            const auto inertialHingesOf = [&](std::span<const double> supportAcceleration)
            {
                std::vector<double> moments(hinges.surfaceCount(), 0.0);
                for (std::size_t surface = 0; surface < moments.size(); ++surface)
                    for (std::size_t k = 0; k < r; ++k)
                        moments[surface] += inertialHinges[surface * r + k] * supportAcceleration[k];
                return moments;
            };
            // The hinge moments of pressures of the lattice (`lattice`, weighted with the forces) and of pressures
            // given beside them and kept apart (`beside`, empty: none), by `momentsOf` (HingeMoments::momentsOf at a
            // dynamic pressure, or coefficientsOf).
            const auto hingesOf =
                [&](std::span<const double> lattice, std::span<const double> beside, const auto& momentsOf)
            {
                std::vector<double> moments = momentsOf(hinges, lattice);
                if (!beside.empty())
                    addTo(moments, momentsOf(plainHinges, beside));
                return moments;
            };
            // With the loads given at the centers of the boxes per unit q, `center` (empty: none), as they are.
            const auto hingeCoefficientsOf =
                [&](std::span<const double> lattice, std::span<const double> beside, std::span<const double> center)
            {
                std::vector<double> coefficients =
                    hingesOf(lattice, beside, [](const aero::HingeMoments& of, std::span<const double> pressures)
                             { return of.coefficientsOf(pressures); });
                if (!center.empty())
                    addTo(coefficients, plainHinges.coefficientsOf(centerLoadsOf(center, 1.0)));
                return coefficients;
            };
            const double q = trimCase.dynamicPressure;
            const double feedback = trimCase.aeqr;
            const std::size_t m = trimCase.settings.size();
            const double aunits =
                assembly::findRealParam(params, "AccelUnitsFactor", subcases[s].label, sink).value_or(1.0);
            if (aunits <= 0.0)
                throw base::SolverError(
                    base::concatenate({"PARAM AccelUnitsFactor: expected a positive real number (1/g in the "
                                       "units of the model), found ",
                                       std::to_string(aunits), "; set PARAM AccelUnitsFactor to 1/g, or remove it"}));
            if (!factorMach || *factorMach != trimCase.mach)
            {
                normalwash = aero::steadyNormalwashFactors(boxes, trimCase.mach, reference.symmetryXz,
                                                           reference.symmetryXy, budget);
                factorMach = trimCase.mach;
            }

            // The normalwash of each variable and the support accelerations of each rigid acceleration (divided by
            // PARAM AccelUnitsFactor, the accelerations of the TRIM in units of g).
            linalg::DenseMatrix rigid(budget, n, m, "rigid pressures");
            linalg::DenseMatrix accelerations(budget, r, m, "support accelerations of the variables");
            bool hasAcceleration = false;
            for (std::size_t x = 0; x < m; ++x)
            {
                const aero::TrimSetting& setting = trimCase.settings[x];
                if (const std::optional<std::size_t> axis = indexIn(ACCELERATION_LABELS, setting.label))
                {
                    for (std::size_t k = 0; k < r; ++k)
                        accelerations(k, x) = structure->referenceMotion()(k, *axis) / aunits;
                    hasAcceleration =
                        hasAcceleration || setting.state != aero::TrimVariableState::Fixed || setting.value != 0.0;
                    continue;
                }
                bool isAerodynamic = indexIn(AERODYNAMIC_LABELS, setting.label).has_value();
                for (const aero::TrimVariables::ControlSurface& surface : variables.controlSurfaces())
                    isAerodynamic = isAerodynamic || surface.label == setting.label;
                if (isAerodynamic)
                    variables.normalwashOf(setting.label, std::span<double>(&rigid(0, x), n));
            }
            // The user-defined aerodynamics of the variables (aero::UserVectors), for a unit value of each: a
            // normalwash added to the lattice's, pressures Δcp_e added to those it computes, and loads P on the
            // structure, with the slopes S·K_ll⁻¹·P of the structure they deform and their resultant D_rᵀ·P on the
            // supported motions.
            const std::vector<aero::UserVariableVectors> userVectors = userAerodynamics.forCase(trimCase, sink);
            // The loads on the structure beside the forces of the lattice, a column each: those of a variable (its
            // AeroForceVector loads on the structure and on the aerodynamic mesh, and, kept apart, the forces of its
            // AeroPressureVector), and the forces of the pressures of AeroPressureMatrix kept apart, which the
            // intercept carries.
            std::vector<std::size_t> loadColumnOf(m, NO_COLUMN); // per variable: its column of the user loads
            std::size_t userLoadCount = 0;
            bool hasForceVectors = false;
            bool hasGivenOfVariables = false;  // the pressures of a variable are kept apart
            bool hasCenterOfVariables = false; // a variable has loads given on the aerodynamic mesh
            for (const aero::UserVariableVectors& user : userVectors)
            {
                const bool isApart = keepsGivenApart && !user.pressures.empty();
                hasForceVectors = hasForceVectors || !user.loads.empty();
                hasGivenOfVariables = hasGivenOfVariables || isApart;
                hasCenterOfVariables = hasCenterOfVariables || !user.centerLoads.empty();
                if (!user.loads.empty() || isApart || !user.centerLoads.empty())
                    loadColumnOf[user.variable] = userLoadCount++;
            }
            const std::size_t interceptLoadColumn =
                keepsGivenApart && corrections.hasPressures() ? userLoadCount++ : NO_COLUMN;
            // The design derivatives solve the loads of a force vector with those of the lattice, which the condensed
            // path takes at the interface points only.
            if (hasForceVectors && condensed && m_options.keepsLinearisation)
                sink.report(subcaseProblem(subcases[s].label, base::Severity::Error, "trim-applied-loads",
                                           "the design derivatives of a trim whose variables have forces on the "
                                           "structure (AeroForceVector) are taken on the full path only in this "
                                           "version; solve the design without a condensation plan"));
            stopOnErrors(sink, "the user aerodynamic vectors");
            linalg::DenseMatrix userLoads(budget, userLoadCount > 0 ? gSize : 0, userLoadCount, "user loads");
            linalg::DenseMatrix userLoadSlopes(budget, n, userLoadCount, "slopes of the user loads");
            linalg::DenseMatrix userSupportLoads(budget, r, userLoadCount, "user loads on the supports");
            linalg::DenseMatrix userSupportAccelerations(budget, r, userLoadCount, "accelerations of the user loads");
            // For the design derivatives along the dynamic pressure: the part of each column proportional to q, over
            // q (TrimSubcaseState::userLoadRates).
            const bool keepsRates = m_options.keepsLinearisation;
            linalg::DenseMatrix userLoadRates(budget, keepsRates ? userLoads.rows() : 0, keepsRates ? userLoadCount : 0,
                                              "rates of the user loads");
            // The loads of pressures kept apart, at the dynamic pressure of the case: their forces q·Δcp_e·A at the
            // force points of their boxes, through the splines and without the weighting.
            const auto addGivenLoads = [&](std::span<const double> pressures, std::size_t column)
            {
                std::vector<double> boxForces(n, 0.0); // bounded by the boxes
                for (std::size_t j = 0; j < n; ++j)
                    boxForces[j] = pressures[j] * boxes[j].area;
                const std::vector<aero::SplineMatrix::PointLoad> unitLoads =
                    structuralLoadsOf(splines, noWeighting, boxForces);
                if (keepsRates)
                    addPointLoads(unitLoads, dofMap, std::span<double>(&userLoadRates(0, column), gSize));
                for (std::size_t j = 0; j < n; ++j)
                    boxForces[j] *= q;
                addPointLoads(structuralLoadsOf(splines, noWeighting, boxForces), dofMap,
                              std::span<double>(&userLoads(0, column), gSize));
            };
            // The loads given at the centers of the boxes (a force vector on the aerodynamic mesh, per unit q) at the
            // dynamic pressure of the case: through the splines, as they are (no weighting).
            const auto addCenterLoads = [&](std::span<const double> kSet, std::size_t column)
            {
                const aero::CenterLoads unit = centerLoadsOf(kSet, 1.0);
                if (keepsRates)
                    addPointLoads(splines.structuralLoads(unit.forces, unit.moments), dofMap,
                                  std::span<double>(&userLoadRates(0, column), gSize));
                const aero::CenterLoads loads = centerLoadsOf(kSet, q);
                addPointLoads(splines.structuralLoads(loads.forces, loads.moments), dofMap,
                              std::span<double>(&userLoads(0, column), gSize));
            };
            // The loads given at the centers of each variable, per unit q (two rows a box).
            linalg::DenseMatrix givenCenter(budget, hasCenterOfVariables ? 2 * n : 0, m, "given center loads");
            const auto centerOf = [&](std::size_t x)
            {
                return hasCenterOfVariables ? std::span<const double>(&givenCenter(0, x), 2 * n)
                                            : std::span<const double>();
            };
            if (interceptLoadColumn != NO_COLUMN)
                addGivenLoads(corrections.pressures(), interceptLoadColumn);
            for (const aero::UserVariableVectors& user : userVectors)
            {
                for (std::size_t j = 0; j < user.normalwash.size(); ++j)
                    rigid(j, user.variable) += user.normalwash[j];
                const std::size_t column = loadColumnOf[user.variable];
                if (keepsGivenApart && !user.pressures.empty())
                    addGivenLoads(user.pressures, column);
                if (!user.centerLoads.empty())
                {
                    addCenterLoads(user.centerLoads, column);
                    for (std::size_t k = 0; k < user.centerLoads.size(); ++k)
                        givenCenter(k, user.variable) = user.centerLoads[k];
                }
                if (user.loads.empty() || condensed)
                    continue;
                base::BudgetedBuffer<double> loads(budget, gSize, "user load set");
                for (const aero::UserVariableVectors::Load& load : user.loads)
                {
                    // The design derivatives take the loads of a force vector as constants: inertial loads, which
                    // move with the mass of a design, are refused there.
                    if (keepsRates && loadBuilder->hasFamilyLoads(load.loadSet, assembly::LoadFamily::Inertial))
                        throw base::SolverError(base::concatenate(
                            {"subcase ", std::to_string(subcases[s].label), ": the load set ",
                             std::to_string(load.loadSet), " of the AeroForceVector of the trim variable ",
                             trimCase.settings[user.variable].label,
                             " has inertial loads, which a design moves with its mass; the design derivatives take "
                             "the loads of a force vector as constants: give them without GravityLoad or "
                             "RotationalForceLoad, or leave the subcase out of the design"}));
                    std::fill(loads.data(), loads.data() + gSize, 0.0);
                    loadBuilder->addLoads(load.loadSet, &*mass, loads.span(), budget, sink);
                    const double factor = load.factor * (load.isPerDynamicPressure ? q : 1.0);
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        userLoads(dof, column) += factor * loads[dof];
                    if (keepsRates && load.isPerDynamicPressure)
                        for (std::size_t dof = 0; dof < gSize; ++dof)
                            userLoadRates(dof, column) += load.factor * loads[dof];
                }
            }
            // On the condensed path the force vectors are load cases of their own (forceCaseOf): the columns of the
            // pressures, at the spline nodes on the interface, are copied apart for the solves of the structure
            // (`interfaceUserLoads`), then the loads of the force vectors join them, and their displacements, with
            // their units recovered, are `forceDisplacements`.
            const bool hasForceCases = condensed && hasForceVectors;
            std::optional<linalg::DenseMatrix> interfaceUserLoads;
            linalg::DenseMatrix forceDisplacements(budget, hasForceCases ? gSize : 0, hasForceCases ? userLoadCount : 0,
                                                   "displacements of the force vectors");
            if (hasForceCases)
            {
                interfaceUserLoads.emplace(copyOf(userLoads, budget, "user loads at the interface points"));
                for (const aero::UserVariableVectors& user : userVectors)
                    for (const aero::UserVariableVectors::Load& load : user.loads)
                    {
                        const CondensedStatics::CaseLoads& forceCase = forceCaseOf(load.loadSet);
                        const std::size_t column = loadColumnOf[user.variable];
                        const double factor = load.factor * (load.isPerDynamicPressure ? q : 1.0);
                        for (std::size_t dof = 0; dof < gSize; ++dof)
                        {
                            userLoads(dof, column) += factor * forceCase.applied(dof, 0);
                            forceDisplacements(dof, column) += factor * forceCase.displacements(dof, 0);
                        }
                    }
            }
            if (userLoadCount > 0)
            {
                stopOnErrors(sink, "the user aerodynamic forces");
                const linalg::DenseMatrix noAccelerations(budget, r, 0, "no support accelerations");
                linalg::DenseMatrix displacements(budget, gSize, userLoadCount, "displacements of the user loads");
                structure->solve((interfaceUserLoads ? *interfaceUserLoads : userLoads).view(), noAccelerations.view(),
                                 displacements.view(), false, budget);
                for (std::size_t c = 0; c < forceDisplacements.columns(); ++c)
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        displacements(dof, c) += forceDisplacements(dof, c);
                for (std::size_t c = 0; c < userLoadCount; ++c)
                {
                    slopesOf(splines, dofMap, std::span<const double>(&displacements(0, c), gSize),
                             userLoadSlopes.view(), c);
                    for (std::size_t k = 0; k < r; ++k)
                        for (std::size_t dof = 0; dof < gSize; ++dof)
                            userSupportLoads(k, c) += structure->supportModes()(dof, k) * userLoads(dof, c);
                    for (std::size_t k = 0; k < r; ++k)
                        userSupportAccelerations(k, c) = userSupportLoads(k, c);
                }
                if (r > 0)
                    supportMass->solve(userSupportAccelerations.view());
            }
            if (r == 0 && hasAcceleration)
                sink.report(subcaseProblem(subcases[s].label, base::Severity::Warning, "trim-acceleration-unsupported",
                                           "rigid accelerations (RigidAccelX ...) without FreeBodySupport DOFs have no "
                                           "effect: the structure is "
                                           "held by its constraints (the inertial loads are those of "
                                           "the supported motions); give the weight of a restrained model as a "
                                           "GravityLoad in the subcase's StaticLoadSelection"));
            // The restrained right-hand sides w_x − AEQR·S·K⁻¹·M·D_r·ü_r(x) (f = −M·D_r·ü_r), the unrestrained ones w_x
            // (the inertia of the free body relieves the loads of an acceleration entirely).
            linalg::DenseMatrix restrained(budget, n, m, "restrained pressures");
            linalg::DenseMatrix unrestrained(budget, n, m, "unrestrained pressures");
            std::unique_ptr<linalg::DenseLu> restrainedFactor; // D − AEQR·q·E
            std::unique_ptr<linalg::DenseLu> freeFactor;       // D − AEQR·q·E_R
            for (std::size_t x = 0; x < m; ++x)
                for (std::size_t j = 0; j < n; ++j)
                {
                    double inertial = 0.0;
                    for (std::size_t k = 0; k < r; ++k)
                        inertial += flexibility.inertialSlopes(j, k) * accelerations(k, x);
                    restrained(j, x) = rigid(j, x) - feedback * inertial;
                    unrestrained(j, x) = rigid(j, x);
                }
            // The user pressures and loads of a variable deform the structure as the air does: the normalwash gains
            // AEQR·(q·E·Δcp_e + S·K_ll⁻¹·P) restrained, and the same of the loads relieved by the inertia of the free
            // body unrestrained (E_R, and S·K_ll⁻¹·(P − M·D_r·m_rr⁻¹·D_rᵀ·P)). Pressures kept apart are among the
            // loads P, and E, which is that of the weighted forces, is not theirs.
            for (const aero::UserVariableVectors& user : userVectors)
            {
                const std::size_t x = user.variable;
                const std::size_t column = loadColumnOf[x];
                for (std::size_t j = 0; j < n; ++j)
                {
                    double restrainedSlope = 0.0;
                    double freeSlope = 0.0;
                    const std::size_t summed = keepsGivenApart ? 0 : user.pressures.size();
                    for (std::size_t l = 0; l < summed; ++l)
                    {
                        restrainedSlope += q * flexibility.slopes(j, l) * user.pressures[l];
                        if (r > 0)
                            freeSlope += q * relievedSlopes(j, l) * user.pressures[l];
                    }
                    if (column != NO_COLUMN)
                    {
                        restrainedSlope += userLoadSlopes(j, column);
                        freeSlope += userLoadSlopes(j, column);
                        for (std::size_t k = 0; k < r; ++k)
                            freeSlope -= flexibility.inertialSlopes(j, k) * userSupportAccelerations(k, column);
                    }
                    restrained(j, x) += feedback * restrainedSlope;
                    if (r > 0)
                        unrestrained(j, x) += feedback * freeSlope;
                }
            }
            // The intercept's normalwash: w_0, and with AeroPressureMatrix the elastic normalwash of its loads
            // q·T·Δcp_e, AEQR·q·E·Δcp_e restrained and AEQR·q·E_R·Δcp_e free; its pressures are the solves plus Δcp_e.
            // Kept apart, the loads of Δcp_e are a column of the user loads, with its slopes.
            linalg::DenseMatrix rigidIntercept(budget, hasIntercept ? n : 0, 1, "rigid intercept pressures");
            linalg::DenseMatrix restrainedIntercept(budget, hasIntercept ? n : 0, 1, "restrained intercept pressures");
            linalg::DenseMatrix unrestrainedIntercept(budget, hasIntercept ? n : 0, 1,
                                                      "unrestrained intercept pressures");
            if (hasIntercept)
            {
                const std::span<const double> interceptNormalwash = corrections.normalwash();
                const std::span<const double> fixedPressures = corrections.pressures();
                for (std::size_t j = 0; j < n; ++j)
                {
                    rigidIntercept(j, 0) = interceptNormalwash[j];
                    if (interceptLoadColumn != NO_COLUMN)
                    {
                        const double restrainedSlope = userLoadSlopes(j, interceptLoadColumn);
                        double freeSlope = restrainedSlope;
                        for (std::size_t k = 0; k < r; ++k)
                            freeSlope -=
                                flexibility.inertialSlopes(j, k) * userSupportAccelerations(k, interceptLoadColumn);
                        restrainedIntercept(j, 0) = interceptNormalwash[j] + feedback * restrainedSlope;
                        unrestrainedIntercept(j, 0) = r > 0 ? interceptNormalwash[j] + feedback * freeSlope : 0.0;
                        continue;
                    }
                    double restrainedFeedback = 0.0;
                    double freeFeedback = 0.0;
                    for (std::size_t l = 0; l < n; ++l)
                    {
                        restrainedFeedback += flexibility.slopes(j, l) * fixedPressures[l];
                        if (r > 0)
                            freeFeedback += relievedSlopes(j, l) * fixedPressures[l];
                    }
                    restrainedIntercept(j, 0) = interceptNormalwash[j] + feedback * q * restrainedFeedback;
                    unrestrainedIntercept(j, 0) = r > 0 ? interceptNormalwash[j] + feedback * q * freeFeedback : 0.0;
                }
            }
            {
                const linalg::DenseLu rigidFactor(copyOf(normalwash, budget, "D"), budget);
                aero::solvePressures(rigidFactor, rigid.view());
                if (hasIntercept)
                    aero::solvePressures(rigidFactor, rigidIntercept.view());
                restrainedFactor =
                    pressureFactor(minusScaled(normalwash, feedback * q, flexibility.slopes, budget, "D - q E"),
                                   trimCase, "restrained", budget);
                restrainedFactor->solve(restrained.view());
                if (hasIntercept)
                    restrainedFactor->solve(restrainedIntercept.view());
                if (r > 0)
                {
                    freeFactor =
                        pressureFactor(minusScaled(normalwash, feedback * q, relievedSlopes, budget, "D - q E_R"),
                                       trimCase, "free", budget);
                    freeFactor->solve(unrestrained.view());
                    if (hasIntercept)
                        freeFactor->solve(unrestrainedIntercept.view());
                }
            }
            // The pressures given beside the lattice's. Kept apart, they are a column per variable (`given`) and the
            // intercept's (`givenIntercept`), and the columns of the pressures stay those of the lattice alone;
            // otherwise they join these columns.
            linalg::DenseMatrix given(budget, hasGivenOfVariables ? n : 0, m, "given pressures of the variables");
            const auto givenOf = [&](std::size_t x)
            { return hasGivenOfVariables ? std::span<const double>(&given(0, x), n) : std::span<const double>(); };
            std::vector<double> givenIntercept; // bounded by the boxes; empty: none apart
            if (interceptLoadColumn != NO_COLUMN)
                givenIntercept.assign(corrections.pressures().begin(), corrections.pressures().end());
            if (hasIntercept && !keepsGivenApart)
            {
                const std::span<const double> fixedPressures = corrections.pressures();
                for (std::size_t j = 0; j < n; ++j)
                {
                    rigidIntercept(j, 0) += fixedPressures[j];
                    restrainedIntercept(j, 0) += fixedPressures[j];
                    if (r > 0)
                        unrestrainedIntercept(j, 0) += fixedPressures[j];
                }
            }
            // The pressures of a variable: those the lattice computes plus the user's.
            for (const aero::UserVariableVectors& user : userVectors)
                for (std::size_t j = 0; j < user.pressures.size(); ++j)
                {
                    if (keepsGivenApart)
                    {
                        given(j, user.variable) = user.pressures[j];
                        continue;
                    }
                    rigid(j, user.variable) += user.pressures[j];
                    restrained(j, user.variable) += user.pressures[j];
                    if (r > 0)
                        unrestrained(j, user.variable) += user.pressures[j];
                }
            results.timings.aerodynamics += watch.lap();

            TrimSubcaseResult result;
            result.subcase = subcases[s].label;
            result.trimSet = trimCase.setId;
            result.mach = trimCase.mach;
            result.dynamicPressure = q;
            result.hasUnrestrained = r > 0;

            // The trim equations D_rᵀ·(q·T·Δcp + f) = 0: column x, q·(D_rᵀ·T)·Δcp_x − m_rr·ü_r(x).
            linalg::DenseMatrix equations(budget, r, m, "trim equations");
            for (std::size_t x = 0; x < m; ++x)
                for (std::size_t k = 0; k < r; ++k)
                {
                    double aerodynamic = 0.0;
                    for (std::size_t j = 0; j < n; ++j)
                        aerodynamic += flexibility.supportLoads(k, j) * restrained(j, x);
                    double inertial = 0.0;
                    for (std::size_t l = 0; l < r; ++l)
                        inertial += flexibility.supportMass(k, l) * accelerations(l, x);
                    equations(k, x) = q * aerodynamic - inertial;
                    // The user loads of the variable act on the supported motions directly.
                    if (loadColumnOf[x] != NO_COLUMN)
                        equations(k, x) += userSupportLoads(k, loadColumnOf[x]);
                }
            // (The growth of the rigid elements under the temperatures enters u_0 as the enforced displacements do.)
            // What loads the structure beside the air and the inertia: the applied loads P of the subcase's LOAD, the
            // equivalent loads P_T of its thermal load, and the enforced displacements Y of its constrained DOFs,
            // which load the free ones by −K·Y. The structure deformed by them, u_0 = K_ll⁻¹·(P + P_T − K·Y) + Y, adds
            // the normalwash AEQR·S·u_0, whose pressures Δcp_P add to those of the variables, and the trim equations
            // take D_rᵀ·(q·T·Δcp_P + P + P_T) as their constant part (−K·Y are forces of the structure on itself, no
            // load on the supported motions).
            const std::unique_ptr<assembly::TemperatureField> temperatures =
                subcases[s].hasInitialStrains()
                    ? initialStrainsOf(snapshot, model.index().points(), subcases[s], budget, sink)
                    : nullptr;
            const elements::ElementTemperatures* temperatureView =
                temperatures ? &temperatures->temperatures() : nullptr;
            const bool hasApplied = subcases[s].load.has_value();
            const bool hasFixedLoads = hasApplied || temperatures != nullptr || !enforcedValues.empty();
            base::BudgetedBuffer<double> applied(budget, hasApplied ? gSize : 0, "trim applied loads");
            base::BudgetedBuffer<double> thermal(budget, temperatures ? gSize : 0, "trim thermal loads");
            base::BudgetedBuffer<double> fixedLoads(budget, hasFixedLoads && !condensed ? gSize : 0,
                                                    "trim fixed loads");
            assembly::RigidGrowth growth;         // of the rigid elements, on the full path
            std::vector<double> appliedPressures; // bounded by the boxes, empty without fixed loads
            std::vector<double> constant;         // bounded by the supports
            std::vector<std::vector<elements::ElementLineLoad>> lineLoads; // bounded by the batches
            linalg::DenseMatrix fixedDisplacements(budget, hasFixedLoads ? gSize : 0, hasFixedLoads ? 1 : 0,
                                                   "trim fixed load displacements");
            // The displacements the solve of the full path leaves out: those enforced, then the growth.
            const auto addFixed = [&](std::span<double> displacements)
            {
                if (!enforcedValues.empty())
                    addEnforced(*structure, displacements);
                growth.addTo(displacements);
                if (!growth.isEmpty() && system->formulationConstraints() != nullptr)
                    system->formulationConstraints()->fillExcluded(displacements);
            };
            // On the condensed path u_0 is the subcase's own load case (CondensedStatics::solveCases, its units
            // recovered: the trimmed state adds it), P and P_T read from it.
            if (hasFixedLoads && condensed)
            {
                const std::array<std::size_t, 1> cases{s};
                CondensedStatics::CaseLoads own = condensedStructure->solveCases(cases, true, budget);
                for (std::size_t dof = 0; dof < applied.size(); ++dof)
                    applied[dof] = own.applied(dof, 0);
                for (std::size_t dof = 0; dof < thermal.size(); ++dof)
                    thermal[dof] = own.thermal(dof, 0);
                if (hasApplied)
                    lineLoads = loadBuilder->lineLoadsOf(*subcases[s].load);
                fixedDisplacements = std::move(own.displacements);
            }
            else if (hasFixedLoads)
            {
                std::fill(fixedLoads.data(), fixedLoads.data() + gSize, 0.0);
                if (hasApplied)
                {
                    std::fill(applied.data(), applied.data() + gSize, 0.0);
                    loadBuilder->addLoads(*subcases[s].load, &*mass, applied.span(), budget, sink);
                    lineLoads = loadBuilder->lineLoadsOf(*subcases[s].load);
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        fixedLoads[dof] += applied[dof];
                }
                if (temperatures)
                {
                    std::fill(thermal.data(), thermal.data() + gSize, 0.0);
                    loadBuilder->checkThermalLoads(*temperatureView, sink, true);
                    stopOnErrors(sink, "the thermal loads");
                    loadBuilder->addThermalLoads(*temperatureView, thermal.span());
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        fixedLoads[dof] += thermal[dof];
                    // The rigid elements grow by u0: the structure opposes K·u0, and u0 joins the displacements below.
                    if (snapshot.hasTable(input::TableRole::RigidElements))
                        growth = assembly::rigidGrowthOf(snapshot.rigidElements(), structure->gm(),
                                                         system->formulationConstraints() != nullptr
                                                             ? &system->formulationConstraints()->relations()
                                                             : nullptr,
                                                         dofMap, model.index().points(), *temperatureView, budget);
                    assembly::makeGrowthForces(model.elementSet(), dofMap, {&growth, 1}, m_options.pool,
                                               m_options.cancellation);
                    growth.addForces(-1.0, fixedLoads.span());
                }
                stopOnErrors(sink, "the applied loads");
                if (!enforcedValues.empty())
                {
                    base::BudgetedBuffer<double> enforced(budget, gSize, "trim enforced displacements");
                    std::fill(enforced.data(), enforced.data() + gSize, 0.0);
                    addEnforced(*structure, enforced.span());
                    base::BudgetedBuffer<double> forces(budget, gSize, "trim enforced forces");
                    std::vector<output::StiffnessRecovery::UnitRow> noUnitRows;
                    structure->elementForces(enforced.span(), {}, {}, forces.span(), noUnitRows, budget);
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        fixedLoads[dof] -= forces[dof];
                }
                linalg::DenseMatrix appliedColumn(budget, gSize, 1, "trim applied load column");
                for (std::size_t dof = 0; dof < gSize; ++dof)
                    appliedColumn(dof, 0) = fixedLoads[dof];
                const linalg::DenseMatrix noAccelerations(budget, r, 0, "no support accelerations");
                structure->solve(appliedColumn.view(), noAccelerations.view(), fixedDisplacements.view(), false,
                                 budget);
                addFixed(std::span<double>(&fixedDisplacements(0, 0), gSize));
            }
            if (hasFixedLoads)
            {
                linalg::DenseMatrix pressures(budget, n, 1, "trim applied load pressures");
                slopesOf(splines, dofMap, std::span<const double>(&fixedDisplacements(0, 0), gSize), pressures.view(),
                         0);
                for (std::size_t j = 0; j < n; ++j)
                    pressures(j, 0) *= feedback;
                restrainedFactor->solve(pressures.view());
                appliedPressures.assign(&pressures(0, 0), &pressures(0, 0) + n);
                constant.assign(r, 0.0);
                for (std::size_t k = 0; k < r; ++k)
                {
                    double aerodynamic = 0.0;
                    for (std::size_t j = 0; j < n; ++j)
                        aerodynamic += flexibility.supportLoads(k, j) * appliedPressures[j];
                    double work = 0.0;
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        work += structure->supportModes()(dof, k) *
                                ((hasApplied ? applied[dof] : 0.0) + (temperatures ? thermal[dof] : 0.0));
                    constant[k] = q * aerodynamic + work;
                }
            }
            // The intercept's resultant on the supported motions, q·D_rᵀ·T·Δcp_0, in the constant part.
            if (hasIntercept && r > 0)
            {
                constant.resize(r, 0.0);
                for (std::size_t k = 0; k < r; ++k)
                {
                    double aerodynamic = 0.0;
                    for (std::size_t j = 0; j < n; ++j)
                        aerodynamic += flexibility.supportLoads(k, j) * restrainedIntercept(j, 0);
                    constant[k] += q * aerodynamic;
                    // Its pressures kept apart act on the supported motions as the loads they are.
                    if (interceptLoadColumn != NO_COLUMN)
                        constant[k] += userSupportLoads(k, interceptLoadColumn);
                }
            }
            // The schedules of the scheduled control surfaces at the Mach number of the case.
            std::vector<aero::TrimSchedule> schedules; // bounded by the control surfaces
            for (const aero::ControlSchedule& schedule : controlSchedules[s])
            {
                const auto& surfaces = variables.controlSurfaces();
                const auto surface = std::find_if(surfaces.begin(), surfaces.end(), [&schedule](const auto& candidate)
                                                  { return candidate.id == schedule.surfaceId; });
                const std::optional<std::size_t> variable =
                    surface == surfaces.end() ? std::nullopt : trimCase.find(surface->label);
                if (!variable || trimCase.settings[*variable].state != aero::TrimVariableState::Scheduled)
                {
                    sink.report(subcaseProblem(
                        subcases[s].label, base::Severity::Warning, "trim-schedule-unused",
                        base::concatenate({"the AeroControlSchedule of AeroControlSurface ",
                                           std::to_string(schedule.surfaceId),
                                           surface == surfaces.end()
                                               ? " names no control surface of the model"
                                               : " is not applied: the trim case fixes, frees or links the surface",
                                           "; the schedule is left out"})));
                    continue;
                }
                bool isMachExtrapolated = false;
                schedules.push_back(schedule.atMach(trimCase.mach, *variable, isMachExtrapolated));
                if (isMachExtrapolated)
                    sink.report(subcaseProblem(
                        subcases[s].label, base::Severity::Warning, "trim-schedule-extrapolated",
                        base::concatenate({"the schedule of ", surface->label, " is read at Mach ",
                                           std::to_string(trimCase.mach),
                                           ", beyond the Mach numbers of its AeroControlSchedule: the line of its two "
                                           "nearest ones goes on"})));
            }
            // The pressures that do not depend on the variables (the fixed loads', the intercept's), for the hinge
            // moment limits of a redundant trim.
            std::vector<double> fixedPressures = appliedPressures; // bounded by the boxes
            if (hasIntercept)
            {
                fixedPressures.resize(n, 0.0);
                for (std::size_t j = 0; j < n; ++j)
                    fixedPressures[j] += restrainedIntercept(j, 0);
            }
            const auto hingeMomentsOf =
                [&](std::span<const double> lattice, std::span<const double> beside, std::span<const double> center)
            {
                std::vector<double> moments =
                    hingesOf(lattice, beside, [q](const aero::HingeMoments& of, std::span<const double> pressures)
                             { return of.momentsOf(pressures, q); });
                if (!center.empty())
                    addTo(moments, plainHinges.momentsOf(centerLoadsOf(center, q)));
                return moments;
            };
            const std::vector<double> fixedMoments = fixedPressures.empty()
                                                         ? std::vector<double>(hinges.surfaceCount(), 0.0)
                                                         : hingeMomentsOf(fixedPressures, givenIntercept, {});
            // The stability derivatives, per unit q (aero::ReferenceCoefficients); the intercept's row (the
            // reference row) from its pressures, the variable of value 1 with no acceleration.
            const auto derivativeRowOf =
                [&](std::span<const double> rigidColumn, std::span<const double> restrainedColumn,
                    std::span<const double> unrestrainedColumn, std::span<const double> restrainedAcceleration)
            {
                StabilityDerivativeRow row;
                row.rigidUnsplined = aero::ReferenceCoefficients::of(reference, combine(boxResultant, rigidColumn));
                row.rigidSplined =
                    aero::ReferenceCoefficients::of(reference, combine(flexibility.structuralResultant, rigidColumn));
                row.elasticRestrained = aero::ReferenceCoefficients::of(
                    reference, combine(flexibility.structuralResultant, restrainedColumn));
                if (r > 0)
                {
                    row.elasticUnrestrained = aero::ReferenceCoefficients::of(
                        reference, combine(flexibility.structuralResultant, unrestrainedColumn));
                    std::vector<double> relievedAcceleration(r, 0.0); // M·D_r·m_rr⁻¹·D_rᵀ·T·Δcp unrestrained
                    for (std::size_t k = 0; k < r; ++k)
                        for (std::size_t j = 0; j < n; ++j)
                            relievedAcceleration[k] += supportAccelerationsOfBoxes(k, j) * unrestrainedColumn[j];
                    row.inertialRestrained = aero::ReferenceCoefficients::of(
                        reference, scaled(combine(flexibility.inertialResultant, restrainedAcceleration), 1.0 / q));
                    row.inertialUnrestrained = aero::ReferenceCoefficients::of(
                        reference, combine(flexibility.inertialResultant, relievedAcceleration));
                }
                return row;
            };
            // The user loads of a column are aerodynamic forces: their resultant over q (those of the held DOFs left
            // out, TrimStructure::isHeld) joins the coefficients on the structure, and their part of the inertia of the
            // free body.
            const auto addLoadCoefficients = [&](StabilityDerivativeRow& row, std::size_t column)
            {
                std::vector<double> columnLoads(&userLoads(0, column), &userLoads(0, column) + gSize); // bounded by g
                structure->dropHeldLoads(columnLoads);
                const std::array<double, 6> loadCoefficients = aero::ReferenceCoefficients::of(
                    reference, scaled(resultantOf(rigidModes, reference, columnLoads), 1.0 / q));
                std::vector<double> relieved(r, 0.0);
                for (std::size_t k = 0; k < r; ++k)
                    relieved[k] = userSupportAccelerations(k, column) / q;
                addTo(row.rigidSplined, loadCoefficients);
                addTo(row.elasticRestrained, loadCoefficients);
                if (r == 0)
                    return;
                addTo(row.elasticUnrestrained, loadCoefficients);
                addTo(row.inertialUnrestrained,
                      aero::ReferenceCoefficients::of(reference, combine(flexibility.inertialResultant, relieved)));
            };
            aero::TrimLimits limits = limitsOf(
                trimCase, variables,
                [&](std::size_t x)
                {
                    std::vector<double> moments =
                        hingeMomentsOf(std::span<const double>(&restrained(0, x), n), givenOf(x), centerOf(x));
                    std::vector<double> acceleration(r, 0.0);
                    for (std::size_t k = 0; k < r; ++k)
                        acceleration[k] = accelerations(k, x);
                    const std::vector<double> inertia = inertialHingesOf(acceleration);
                    for (std::size_t surface = 0; surface < moments.size(); ++surface)
                        moments[surface] -= inertia[surface];
                    return moments;
                },
                fixedMoments, budget);
            // The rule of the model parameter TrimRedundantRule RollMoment: each control surface along δ_max²·C_l, its
            // roll moment coefficient restrained elastic (that of its stability derivatives) over its weight 1/δ_max².
            if (redundantRule == aero::RedundantTrimRule::RollMoment)
            {
                constexpr std::size_t ROLL_MOMENT = 3; // CMX among the six coefficients
                limits.directions.assign(m, 0.0);
                for (std::size_t x = 0; x < m; ++x)
                {
                    if (limits.weights[x] == 0.0)
                        continue;
                    const std::vector<double> noAcceleration(r, 0.0);
                    StabilityDerivativeRow row = derivativeRowOf(
                        std::span<const double>(&rigid(0, x), n), std::span<const double>(&restrained(0, x), n),
                        std::span<const double>(&unrestrained(0, x), n), noAcceleration);
                    if (loadColumnOf[x] != NO_COLUMN)
                        addLoadCoefficients(row, loadColumnOf[x]);
                    limits.directions[x] = row.elasticRestrained[ROLL_MOMENT] / limits.weights[x];
                }
            }
            aero::TrimSystemInputs trimInputs;
            trimInputs.equations = &equations;
            trimInputs.constant = constant;
            trimInputs.schedules = schedules;
            trimInputs.limits = &limits;
            const aero::TrimSystemSolution trimSolution = aero::TrimSystem::solve(trimCase, trimInputs, budget);
            const std::vector<double>& values = trimSolution.values;
            for (const std::string& label : trimSolution.extrapolated)
                sink.report(subcaseProblem(subcases[s].label, base::Severity::Warning, "trim-schedule-extrapolated",
                                           base::concatenate({"the schedule of ", label,
                                                              " is read at an angle of attack beyond the angles "
                                                              "of its AeroControlSchedule: the line of its two "
                                                              "nearest ones goes on"})));
            if (trimSolution.isRedundant)
            {
                if (m_options.keepsLinearisation)
                    throw base::SolverError(base::concatenate(
                        {"subcase ", std::to_string(subcases[s].label),
                         ": the design derivatives of a trim with more free variables than supported DOFs (redundant "
                         "control surfaces) are not supported by this version; fix variables on the AeroTrim, or "
                         "leave the subcase out of the design"}));
                std::string reached;
                for (const std::string& item : trimSolution.atLimit)
                    reached.append(reached.empty() ? "" : ", ").append(item);
                const bool isRollMoment = redundantRule == aero::RedundantTrimRule::RollMoment;
                sink.report(subcaseProblem(
                    subcases[s].label, base::Severity::Information, "trim-redundant",
                    isRollMoment
                        ? base::concatenate({"AeroTrim ", std::to_string(trimCase.setId),
                                             " has more free variables than supported DOFs: the free control surfaces "
                                             "deflect in proportion to the square of their largest deflection times "
                                             "their roll moment coefficient (Parameter TrimRedundantRule RollMoment), "
                                             "the limits they pass held; held at a limit: ",
                                             reached.empty() ? "nothing" : reached})
                        : base::concatenate({"AeroTrim ", std::to_string(trimCase.setId),
                                             " has more free variables than supported DOFs: the trim of the smallest "
                                             "control surface deflections, each over its largest allowed one, is "
                                             "given; at a limit: ",
                                             reached.empty() ? "nothing" : reached})));
            }

            // The pressures kept apart on the rigid configuration, unsplined: their forces A_j·Δcp_e·n_j at the force
            // points of their boxes, as they are.
            const auto addGivenCoefficients = [&](StabilityDerivativeRow& row, std::span<const double> beside)
            {
                aero::AeroResultant resultant{};
                for (std::size_t j = 0; j < beside.size(); ++j)
                {
                    const base::Vec3 force = (beside[j] * boxes[j].area) * boxes[j].normal;
                    resultant.force = resultant.force + force;
                    resultant.moment = resultant.moment + base::cross(boxes[j].forcePoint - origin, force);
                }
                addTo(row.rigidUnsplined, aero::ReferenceCoefficients::of(reference, resultant));
            };
            // The loads given at the centers of the boxes per unit q on the rigid configuration, unsplined: their
            // resultant, as they are.
            const auto addCenterCoefficients = [&](StabilityDerivativeRow& row, std::span<const double> center)
            {
                if (center.empty())
                    return;
                const aero::CenterLoads loads = centerLoadsOf(center, 1.0);
                addTo(row.rigidUnsplined,
                      aero::ReferenceCoefficients::of(reference, noWeighting.resultantOf(loads, origin)));
            };
            if (hasIntercept)
            {
                const std::vector<double> noAcceleration(r, 0.0);
                result.reference =
                    derivativeRowOf(std::span<const double>(&rigidIntercept(0, 0), n),
                                    std::span<const double>(&restrainedIntercept(0, 0), n),
                                    std::span<const double>(&unrestrainedIntercept(0, 0), n), noAcceleration);
                if (interceptLoadColumn != NO_COLUMN)
                {
                    addGivenCoefficients(result.reference, givenIntercept);
                    addLoadCoefficients(result.reference, interceptLoadColumn);
                }
            }
            for (std::size_t x = 0; x < m; ++x)
            {
                // The inertia of the supported motion: M·D_r·ü_r(x) / q restrained, M·D_r·m_rr⁻¹·D_rᵀ·T·Δcp
                // unrestrained.
                std::vector<double> restrainedAcceleration(r, 0.0);
                for (std::size_t k = 0; k < r; ++k)
                    restrainedAcceleration[k] = accelerations(k, x);
                StabilityDerivativeRow row = derivativeRowOf(
                    std::span<const double>(&rigid(0, x), n), std::span<const double>(&restrained(0, x), n),
                    std::span<const double>(&unrestrained(0, x), n), restrainedAcceleration);
                row.label = trimCase.settings[x].label;
                addGivenCoefficients(row, givenOf(x));
                addCenterCoefficients(row, centerOf(x));
                if (loadColumnOf[x] != NO_COLUMN)
                    addLoadCoefficients(row, loadColumnOf[x]);
                result.derivatives.push_back(std::move(row));
            }
            for (std::size_t surface = 0; surface < hinges.surfaceCount(); ++surface)
            {
                HingeMomentDerivatives hinge;
                hinge.surface = hinges.labelOf(surface);
                result.hingeMomentDerivatives.push_back(std::move(hinge));
            }
            // The inertial hinge moment coefficients of support accelerations: the inertial hinge moments times
            // `scale` (1/q for accelerations of a unit value of a variable, 1 for those per unit q), over CREFC·CREFS.
            const auto inertialHingeCoefficientsOf = [&](std::span<const double> acceleration, double scale)
            {
                std::vector<double> coefficients = inertialHingesOf(acceleration);
                for (std::size_t surface = 0; surface < coefficients.size(); ++surface)
                {
                    const aero::TrimVariables::ControlSurface& definition = variables.controlSurfaces()[surface];
                    coefficients[surface] *= scale / (definition.referenceChord * definition.referenceArea);
                }
                return coefficients;
            };
            // The accelerations of the free body, per unit q, of the unrestrained pressures `column` of a variable and
            // of its user loads (`loadColumn`, NO_COLUMN: none): m_rr⁻¹·D_rᵀ·(T·Δcp + P_user/q).
            const auto relievedOf = [&](std::span<const double> column, std::size_t loadColumn)
            {
                std::vector<double> relieved(r, 0.0);
                for (std::size_t k = 0; k < r; ++k)
                {
                    for (std::size_t j = 0; j < n; ++j)
                        relieved[k] += supportAccelerationsOfBoxes(k, j) * column[j];
                    if (loadColumn != NO_COLUMN)
                        relieved[k] += userSupportAccelerations(k, loadColumn) / q;
                }
                return relieved;
            };
            const std::vector<double> noHinges(hinges.surfaceCount(), 0.0);
            if (hasIntercept)
            {
                // The reference row: the hinge moment coefficients of the intercept's pressures.
                const std::vector<double> rigidHinge =
                    hingeCoefficientsOf(std::span<const double>(&rigidIntercept(0, 0), n), givenIntercept, {});
                const std::vector<double> restrainedHinge =
                    hingeCoefficientsOf(std::span<const double>(&restrainedIntercept(0, 0), n), givenIntercept, {});
                const std::vector<double> unrestrainedHinge =
                    r > 0 ? hingeCoefficientsOf(std::span<const double>(&unrestrainedIntercept(0, 0), n),
                                                givenIntercept, {})
                          : std::vector<double>(hinges.surfaceCount(), 0.0);
                // The intercept accelerates no support: only its loads relieved by the inertia of the free body.
                const std::vector<double> relievedHinge =
                    r > 0
                        ? inertialHingeCoefficientsOf(
                              relievedOf(std::span<const double>(&unrestrainedIntercept(0, 0), n), interceptLoadColumn),
                              1.0)
                        : noHinges;
                for (std::size_t surface = 0; surface < hinges.surfaceCount(); ++surface)
                    result.hingeMomentDerivatives[surface].atReference = {rigidHinge[surface], restrainedHinge[surface],
                                                                          unrestrainedHinge[surface], 0.0,
                                                                          relievedHinge[surface]};
            }
            for (std::size_t x = 0; x < m; ++x)
            {
                const std::vector<double> rigidHinge =
                    hingeCoefficientsOf(std::span<const double>(&rigid(0, x), n), givenOf(x), centerOf(x));
                const std::vector<double> restrainedHinge =
                    hingeCoefficientsOf(std::span<const double>(&restrained(0, x), n), givenOf(x), centerOf(x));
                const std::vector<double> unrestrainedHinge =
                    r > 0
                        ? hingeCoefficientsOf(std::span<const double>(&unrestrained(0, x), n), givenOf(x), centerOf(x))
                        : std::vector<double>(hinges.surfaceCount(), 0.0);
                // The inertia of the supported motion: M·D_r·ü_r(x) / q restrained, M·D_r·m_rr⁻¹·D_rᵀ·T·Δcp
                // unrestrained, on the grid points of each surface.
                std::vector<double> restrainedAcceleration(r, 0.0);
                for (std::size_t k = 0; k < r; ++k)
                    restrainedAcceleration[k] = accelerations(k, x);
                const std::vector<double> inertialHinge = inertialHingeCoefficientsOf(restrainedAcceleration, 1.0 / q);
                const std::vector<double> relievedHinge =
                    r > 0 ? inertialHingeCoefficientsOf(
                                relievedOf(std::span<const double>(&unrestrained(0, x), n), loadColumnOf[x]), 1.0)
                          : noHinges;
                for (std::size_t surface = 0; surface < hinges.surfaceCount(); ++surface)
                    result.hingeMomentDerivatives[surface].perVariable.push_back(
                        {rigidHinge[surface], restrainedHinge[surface], unrestrainedHinge[surface],
                         inertialHinge[surface], relievedHinge[surface]});
            }

            // The trimmed state: Δcp = Σ_x u_x·Δcp_x (restrained), ü_r = Σ_x u_x·ü_r(x), and the displacements
            // u_l = K_ll⁻¹·(q·T·Δcp − M·D_r·ü_r).
            for (std::size_t x = 0; x < m; ++x)
                result.variables.push_back({variables.idOf(trimCase.settings[x].label), trimCase.settings[x].label,
                                            trimCase.settings[x].kind, trimCase.settings[x].state, values[x]});
            result.isRedundant = trimSolution.isRedundant;
            result.limitsReached = trimSolution.atLimit;
            for (const aero::TrimVariables::ControlSurface& surface : variables.controlSurfaces())
            {
                const auto [lower, upper] = surface.positionLimitsAt(trimCase.dynamicPressure);
                result.positionLimits.push_back({lower, upper});
            }
            result.printsPressures = plans[s].isAeroPressureRequested();
            result.printsForces = plans[s].isAeroForceRequested();
            // The trimmed pressures of the lattice (`latticePressures`: with those given beside them, unless they are
            // kept apart) and the pressures kept apart at the trimmed state (`givenPressures`, empty: none).
            std::vector<double> latticePressures = appliedPressures; // bounded by the boxes
            latticePressures.resize(n, 0.0);
            std::vector<double> givenPressures = givenIntercept; // bounded by the boxes
            if (hasGivenOfVariables)
                givenPressures.resize(n, 0.0);
            result.supportAccelerations.assign(r, 0.0);
            for (std::size_t x = 0; x < m; ++x)
            {
                for (std::size_t j = 0; j < n; ++j)
                    latticePressures[j] += restrained(j, x) * values[x];
                for (std::size_t j = 0; j < givenOf(x).size(); ++j)
                    givenPressures[j] += given(j, x) * values[x];
                for (std::size_t k = 0; k < r; ++k)
                    result.supportAccelerations[k] += accelerations(k, x) * values[x];
            }
            if (hasIntercept)
                for (std::size_t j = 0; j < n; ++j)
                    latticePressures[j] += restrainedIntercept(j, 0);
            result.pressures = latticePressures;
            addGivenOnLiftingBoxes(boxes, result.pressures, givenPressures);
            // The loads given at the centers of the boxes at the trimmed state, per unit q (`givenCenterLoads`, empty:
            // none) and at the dynamic pressure of the case (`centerLoads`): not pressures, they join the forces and
            // the moments of the boxes, their hinge moments and the aerodynamic monitor points.
            std::vector<double> givenCenterLoads = combinedColumns(givenCenter, values); // bounded by the boxes
            const aero::CenterLoads centerLoads = centerLoadsOf(givenCenterLoads, q);
            result.hingeMoments = hingeMomentsOf(latticePressures, givenPressures, givenCenterLoads);
            {
                const std::vector<double> inertia = inertialHingesOf(result.supportAccelerations);
                for (std::size_t surface = 0; surface < inertia.size(); ++surface)
                    result.hingeMoments[surface] -= inertia[surface];
                result.inertialHingeMoments = inertia;
            }
            {
                std::vector<double> boxForces(n, 0.0); // bounded by the boxes
                for (std::size_t j = 0; j < n; ++j)
                    boxForces[j] = q * latticePressures[j] * boxes[j].area;
                linalg::DenseMatrix boxLoads(budget, gSize, 1, "trimmed box loads");
                addPointLoads(structuralLoadsOf(splines, weighting, boxForces), dofMap,
                              std::span<double>(&boxLoads(0, 0), gSize));
                // With the load cases of the force vectors the condensed path solves the loads at the interface points
                // (`interfaceLoads`: those of the lattice and of the pressures kept apart) and adds the displacements
                // of the cases.
                linalg::DenseMatrix interfaceLoads(budget, interfaceUserLoads ? gSize : 0, interfaceUserLoads ? 1 : 0,
                                                   "trimmed interface loads");
                if (interfaceUserLoads)
                {
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        interfaceLoads(dof, 0) = boxLoads(dof, 0);
                    for (std::size_t x = 0; x < m; ++x)
                        if (loadColumnOf[x] != NO_COLUMN)
                            for (std::size_t dof = 0; dof < gSize; ++dof)
                                interfaceLoads(dof, 0) += values[x] * (*interfaceUserLoads)(dof, loadColumnOf[x]);
                    if (interceptLoadColumn != NO_COLUMN)
                        for (std::size_t dof = 0; dof < gSize; ++dof)
                            interfaceLoads(dof, 0) += (*interfaceUserLoads)(dof, interceptLoadColumn);
                }
                // The user loads of the variables at their trimmed values, aerodynamic loads as those of the boxes,
                // and those of the intercept's pressures kept apart.
                for (std::size_t x = 0; x < m; ++x)
                    if (loadColumnOf[x] != NO_COLUMN)
                        for (std::size_t dof = 0; dof < gSize; ++dof)
                            boxLoads(dof, 0) += values[x] * userLoads(dof, loadColumnOf[x]);
                if (interceptLoadColumn != NO_COLUMN)
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        boxLoads(dof, 0) += userLoads(dof, interceptLoadColumn);
                // The applied loads of the outputs, the box loads and P − M·D_r·ü_r (the equivalent loads of the
                // temperatures and of the enforced displacements are not loads of the model).
                base::BudgetedBuffer<double> loads(budget, gSize, "trimmed loads");
                for (std::size_t dof = 0; dof < gSize; ++dof)
                    loads[dof] = boxLoads(dof, 0) + (hasApplied ? applied[dof] : 0.0);
                for (std::size_t k = 0; k < r; ++k)
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        loads[dof] -= structure->massModes()(dof, k) * result.supportAccelerations[k];
                if (hasFixedLoads && !condensed)
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        boxLoads(dof, 0) += fixedLoads[dof];
                linalg::DenseMatrix supportAccelerations(budget, r, 1, "trimmed support accelerations");
                for (std::size_t k = 0; k < r; ++k)
                    supportAccelerations(k, 0) = result.supportAccelerations[k];
                linalg::DenseMatrix trimmed(budget, gSize, 1, "trimmed displacements of the solve");
                structure->solve((interfaceUserLoads ? interfaceLoads : boxLoads).view(), supportAccelerations.view(),
                                 trimmed.view(), true, budget);
                if (!condensed)
                    addFixed(std::span<double>(&trimmed(0, 0), gSize));
                // The condensed path's load cases at the trimmed values: the displacements of the force vectors and
                // u_0, and their factors, which the forces of the units not recovered read.
                std::vector<CondensedStatics::CaseWeight> caseWeights; // bounded by the force vectors of the case
                if (condensed)
                {
                    for (std::size_t x = 0; x < m; ++x)
                        if (loadColumnOf[x] < forceDisplacements.columns())
                            for (std::size_t dof = 0; dof < gSize; ++dof)
                                trimmed(dof, 0) += values[x] * forceDisplacements(dof, loadColumnOf[x]);
                    if (hasFixedLoads)
                    {
                        for (std::size_t dof = 0; dof < gSize; ++dof)
                            trimmed(dof, 0) += fixedDisplacements(dof, 0);
                        caseWeights.push_back({s, 1.0});
                    }
                    for (const aero::UserVariableVectors& user : userVectors)
                        for (const aero::UserVariableVectors::Load& load : user.loads)
                            caseWeights.push_back(
                                {forceCases[groupIndex].at(load.loadSet),
                                 values[user.variable] * load.factor * (load.isPerDynamicPressure ? q : 1.0)});
                }
                result.displacements = base::BudgetedBuffer<double>(budget, gSize, "trimmed displacements");
                for (std::size_t dof = 0; dof < gSize; ++dof)
                    result.displacements[dof] = trimmed(dof, 0);
                recoverStructure(result.subcase, condensed ? condensedPlans[s] : plans[s], result.displacements.span(),
                                 loads.span(), temperatures ? thermal.span() : std::span<const double>(),
                                 temperatureView, result.supportAccelerations, *structure, caseWeights, lineLoads,
                                 budget, results.arrays, result.monitor3Loads);
            }
            // The forces of the boxes at their aerodynamic grid points, the box centers (AEROF): the normal force
            // q·Δcp·A and its moment about the spanwise axis of the box, F·(x_c − x_f) (positive for a force along
            // the normal ahead of the center).
            boxResultants(boxes, latticePressures, q, result.boxForces, result.boxMoments);
            // The forces q·Δcp·A of the lattice at the force points, before any weighting: what the structure and the
            // monitor points take through the weighting. With one, the forces and moments given at the centers are
            // the weighted ones (the moment of the output is minus the one that works in the slope), plus those of
            // the pressures kept apart, as they are.
            const std::vector<double> theoreticalForces = result.boxForces; // bounded by the boxes
            std::vector<double> givenForces;                                // bounded by the boxes; empty: none apart
            std::vector<double> givenMoments;                               // bounded by the boxes
            if (!weighting.isIdentity())
            {
                const aero::CenterLoads weighted = weighting.centerLoadsOf(theoreticalForces);
                result.boxForces = weighted.forces;
                for (std::size_t j = 0; j < n; ++j)
                    result.boxMoments[j] = -weighted.moments[j];
            }
            if (!givenPressures.empty())
            {
                boxResultants(boxes, givenPressures, q, givenForces, givenMoments);
                addTo(result.boxForces, givenForces);
                addTo(result.boxMoments, givenMoments);
            }
            addCenterLoadsToResults(centerLoads, result.boxForces, result.boxMoments);
            // The displacements of the MonitorDisplacement: of the grid points of a structural component, of the
            // motion the splines give the boxes of an aerodynamic one.
            if (!side.displacementMonitors.empty())
            {
                const aero::BoxMotion motion = boxMotionOf(splines, dofMap, result.displacements.span());
                for (const output::MonitorDisplacementPoint& point : side.displacementMonitors)
                    result.monitorDisplacements.push_back(point.definition().isAerodynamic
                                                              ? point.displacementsOf(motion)
                                                              : point.displacementsOf(result.displacements.span()));
            }
            // The contributions of the MonitorNodeForceSum3 on the full path (freeBodyLoadsOf).
            const bool givesFreeBodies = !monitors3.empty() && !condensed;
            if (!monitors3.empty() && condensed)
                sink.report(subcaseProblem(
                    subcases[s].label, base::Severity::Information, "trim-free-body-contributions",
                    "the loads of the MonitorNodeForceSum3 are given in the trimmed state only, not per contribution "
                    "(rigid air, elastic restrained, inertial, applied): the condensed path does not solve the loads "
                    "inside its units apart"));
            if (!monitors.empty() || givesFreeBodies)
            {
                // The rigid air: the pressures of the rigid configuration at the trimmed variables; the elastic
                // restrained: the trimmed pressures; their loads on the structure through the splines; the inertia
                // M·D_r·ü_r (the inertial loads, the mass times the acceleration).
                std::vector<double> rigidForces(n, 0.0); // bounded by the boxes
                for (std::size_t x = 0; x < m; ++x)
                    for (std::size_t j = 0; j < n; ++j)
                        rigidForces[j] += q * rigid(j, x) * values[x] * boxes[j].area;
                if (hasIntercept)
                    for (std::size_t j = 0; j < n; ++j)
                        rigidForces[j] += q * rigidIntercept(j, 0) * boxes[j].area;
                // The strip coefficients of the MonitorChordNormalCoeffs, of the loads at the centers of the boxes as
                // the results give them (boxForces, boxMoments): elastic restrained, and rigid with the rigid forces
                // put through the same weighting, the pressures kept apart added.
                if (!side.chordStrips.empty())
                {
                    aero::CenterLoads rigidCenter;
                    if (weighting.isIdentity())
                    {
                        rigidCenter.forces = rigidForces;
                        rigidCenter.moments.resize(n);
                        for (std::size_t j = 0; j < n; ++j)
                            rigidCenter.moments[j] =
                                rigidForces[j] * base::dot(boxes[j].center - boxes[j].forcePoint, FLOW_AXIS);
                    }
                    else
                    {
                        rigidCenter = weighting.centerLoadsOf(rigidForces);
                        for (double& moment : rigidCenter.moments)
                            moment = -moment;
                    }
                    if (!givenForces.empty())
                    {
                        addTo(rigidCenter.forces, givenForces);
                        addTo(rigidCenter.moments, givenMoments);
                    }
                    addCenterLoadsToResults(centerLoads, rigidCenter.forces, rigidCenter.moments);
                    for (const output::ChordStripCoefficients& strips : side.chordStrips)
                        result.chordCoefficients.push_back(
                            {strips.coefficientsOf(rigidCenter.forces, rigidCenter.moments, q),
                             strips.coefficientsOf(result.boxForces, result.boxMoments, q)});
                }
                // The g-set loads of forces of the boxes through the splines.
                const auto structuralLoadsOf = [&](std::span<const double> boxForces)
                {
                    base::BudgetedBuffer<double> loads(budget, gSize, "monitor point loads");
                    std::fill(loads.data(), loads.data() + gSize, 0.0);
                    addPointLoads(trim::structuralLoadsOf(splines, weighting, boxForces), dofMap, loads.span());
                    return loads;
                };
                // The loads of forces of the lattice on an aerodynamic monitor point: at their force points, or with
                // a weighting the weighted loads at their centers.
                const auto latticeLoadsOn = [&](const output::MonitorPoint1& monitor, std::span<const double> boxForces)
                {
                    if (weighting.isIdentity())
                        return monitor.loadsOfBoxes(boxForces);
                    const aero::CenterLoads weighted = weighting.centerLoadsOf(boxForces);
                    return monitor.loadsOfCenterLoads(weighted.forces, weighted.moments);
                };
                // The loads of the boxes on an aerodynamic monitor point: those of the lattice, the forces of the
                // pressures kept apart and the loads given at the centers (these two do not depend on the structure:
                // the same on the rigid and on the elastic configuration).
                const auto boxLoadsOn = [&](const output::MonitorPoint1& monitor, std::span<const double> boxForces)
                {
                    std::array<double, 6> loads = latticeLoadsOn(monitor, boxForces);
                    if (!givenForces.empty())
                        addTo(loads, monitor.loadsOfBoxes(givenForces));
                    if (!centerLoads.forces.empty())
                        addTo(loads, monitor.loadsOfCenterLoads(centerLoads.forces, centerLoads.moments));
                    return loads;
                };
                // The trimmed forces of the lattice split by what deforms the structure, by superposition: those of
                // the pressures Δcp_P of the deformation u_0 of the fixed loads (`appliedForces`: the restrained
                // increment of the applied loads, empty without fixed loads), and the rest (`variableForces`: the
                // elastic restrained air of the variables, the intercept and the inertia of their accelerations).
                std::vector<double> variableForces = theoreticalForces; // bounded by the boxes
                std::vector<double> appliedForces;                      // bounded by the boxes
                if (!appliedPressures.empty())
                {
                    appliedForces.resize(n);
                    for (std::size_t j = 0; j < n; ++j)
                    {
                        appliedForces[j] = q * appliedPressures[j] * boxes[j].area;
                        variableForces[j] -= appliedForces[j];
                    }
                }
                base::BudgetedBuffer<double> rigidLoads = structuralLoadsOf(rigidForces);
                base::BudgetedBuffer<double> elasticLoads = structuralLoadsOf(variableForces);
                // The user loads of the variables at their trimmed values, and those of the intercept's pressures
                // kept apart (of value 1).
                const auto addUserLoads = [&](std::size_t column, double value)
                {
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                    {
                        const double load = value * userLoads(dof, column);
                        rigidLoads[dof] += load;
                        elasticLoads[dof] += load;
                    }
                };
                for (std::size_t x = 0; x < m; ++x)
                    if (loadColumnOf[x] != NO_COLUMN)
                        addUserLoads(loadColumnOf[x], values[x]);
                if (interceptLoadColumn != NO_COLUMN)
                    addUserLoads(interceptLoadColumn, 1.0);
                base::BudgetedBuffer<double> inertialLoads(budget, gSize, "monitor point inertia");
                std::fill(inertialLoads.data(), inertialLoads.data() + gSize, 0.0);
                for (std::size_t k = 0; k < r; ++k)
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        inertialLoads[dof] += structure->massModes()(dof, k) * result.supportAccelerations[k];
                // The applied loads alone (rigid applied) and with the loads of their restrained increment
                // (restrained applied).
                const bool hasRestrainedApplied = hasApplied || !appliedForces.empty();
                base::BudgetedBuffer<double> rigidApplied(budget, hasApplied ? gSize : 0, "monitor applied loads");
                for (std::size_t dof = 0; dof < rigidApplied.size(); ++dof)
                    rigidApplied[dof] = applied[dof];
                base::BudgetedBuffer<double> restrainedApplied =
                    appliedForces.empty() ? base::BudgetedBuffer<double>(budget, hasApplied ? gSize : 0,
                                                                         "monitor restrained applied loads")
                                          : structuralLoadsOf(appliedForces);
                for (std::size_t dof = 0; dof < rigidApplied.size(); ++dof)
                    restrainedApplied[dof] += rigidApplied[dof];
                // Each MonitorNodeForceSum3 under each part of the trimmed loads alone, by superposition: the rigid
                // air, the elastic restrained air, the inertia (the mass times the acceleration, as a load: the
                // response to the support accelerations −ü_r), the applied loads; the restrained applied is what
                // the trimmed state has beyond the elastic air and the inertial loads (it holds the restrained
                // increment of the fixed loads, and their temperatures and enforced displacements).
                if (givesFreeBodies)
                {
                    using Contributions = std::array<std::array<double, 6>, output::MONITOR_CONTRIBUTION_COUNT>;
                    std::vector<Contributions> contributions(monitors3.size()); // bounded by the monitor points
                    const auto take =
                        [&](output::MonitorContribution contribution, const std::vector<std::array<double, 6>>& sums)
                    {
                        for (std::size_t i = 0; i < sums.size(); ++i)
                            contributions[i][contribution] = sums[i];
                    };
                    take(output::RigidAir, freeBodyLoadsOf(*structure, rigidLoads.span(), {}, budget));
                    take(output::ElasticRestrained, freeBodyLoadsOf(*structure, elasticLoads.span(), {}, budget));
                    std::vector<double> deceleration(r, 0.0); // bounded by the supports
                    for (std::size_t k = 0; k < r; ++k)
                        deceleration[k] = -result.supportAccelerations[k];
                    take(output::Inertial, freeBodyLoadsOf(*structure, {}, deceleration, budget));
                    if (hasApplied)
                        take(output::RigidApplied, freeBodyLoadsOf(*structure, rigidApplied.span(), {}, budget));
                    for (std::size_t i = 0; i < contributions.size(); ++i)
                        for (std::size_t c = 0; c < 6; ++c)
                            contributions[i][output::RestrainedApplied][c] =
                                result.monitor3Loads[i][c] - contributions[i][output::ElasticRestrained][c] +
                                contributions[i][output::Inertial][c];
                    result.monitor3Contributions = std::move(contributions);
                }
                // A load on a held DOF is no load of the structure (TrimStructure::isHeld); the inertia is zero there.
                for (base::BudgetedBuffer<double>* loads :
                     {&rigidLoads, &elasticLoads, &rigidApplied, &restrainedApplied})
                    structure->dropHeldLoads(loads->span());
                for (const output::MonitorPoint1& monitor : monitors)
                {
                    std::array<std::array<double, 6>, output::MONITOR_CONTRIBUTION_COUNT> loads{};
                    // The inertia of the grid points of a structural component, or of the structure of a control
                    // surface on its hinge moment point (AeroControlSurfaceNodes).
                    loads[output::Inertial] = monitor.inertialLoadsOf(inertialLoads.span());
                    if (monitor.definition().isAerodynamic)
                    {
                        // The applied loads are no aerodynamic loads: their restrained increment only.
                        loads[output::RigidAir] = boxLoadsOn(monitor, rigidForces);
                        loads[output::ElasticRestrained] = boxLoadsOn(monitor, variableForces);
                        if (!appliedForces.empty())
                            loads[output::RestrainedApplied] = latticeLoadsOn(monitor, appliedForces);
                    }
                    else
                    {
                        loads[output::RigidAir] = monitor.loadsOfStructure(rigidLoads.span());
                        loads[output::ElasticRestrained] = monitor.loadsOfStructure(elasticLoads.span());
                        if (hasApplied)
                            loads[output::RigidApplied] = monitor.loadsOfStructure(rigidApplied.span());
                        if (hasRestrainedApplied)
                            loads[output::RestrainedApplied] = monitor.loadsOfStructure(restrainedApplied.span());
                    }
                    result.monitorLoads.push_back(loads);
                }
            }
            if (m_options.keepsLinearisation)
            {
                // What the derivatives of the subcase read (TrimLinearisation).
                TrimSubcaseState state;
                state.label = result.subcase;
                state.group = groupIndex;
                state.side = sideIndex;
                state.dynamicPressure = q;
                state.feedback = feedback;
                state.trimCase = trimCase;
                state.values = values;
                state.schedules = schedules;
                state.loadColumnOf = loadColumnOf;
                state.interceptLoadColumn = interceptLoadColumn;
                state.userLoads = std::move(userLoads);
                state.userLoadRates = std::move(userLoadRates);
                state.userSupportLoads = std::move(userSupportLoads);
                state.given = std::move(given);
                state.givenCenter = std::move(givenCenter);
                state.latticePressures = std::move(latticePressures);
                state.givenPressures = std::move(givenPressures);
                state.givenCenterLoads = std::move(givenCenterLoads);
                state.hasForceVectors = hasForceVectors;
                state.equations = std::move(equations);
                state.restrained = std::move(restrained);
                state.unrestrained = r > 0 ? std::move(unrestrained) : linalg::DenseMatrix();
                state.accelerations = std::move(accelerations);
                state.restrainedFactor = std::move(restrainedFactor);
                state.freeFactor = std::move(freeFactor);
                state.supportAccelerations = result.supportAccelerations;
                state.displacements.assign(result.displacements.data(), result.displacements.data() + gSize);
                state.supportMotion.assign(gSize, 0.0);
                for (std::size_t k = 0; k < r; ++k)
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        state.supportMotion[dof] += structure->supportModes()(dof, k) * result.supportAccelerations[k];
                state.inertialHinges = inertialHinges;
                kept->subcases.push_back(std::move(state));
            }
            results.subcases.push_back(std::move(result));
            results.timings.trim += watch.lap();
        }
    }
    if (condensed)
    {
        results.condensed = condensed->record();
    }
    automaticSupports.report(sink);
    results.diagnostics = sink.diagnostics();
    if (m_options.keepsLinearisation)
    {
        // The later solves on the calling thread (the run's pool and cancellation token may be gone).
        kept->kernels = std::make_unique<const linalg::DenseKernels>(m_options.kernel, linalg::DenseKernelOptions{});
        for (const std::unique_ptr<TrimGroup>& group : kept->groups)
            group->structure->rebind(*kept->kernels);
        results.linearisation = std::make_shared<TrimLinearisation>(std::move(kept));
    }
    return results;
}

std::vector<base::EntityId> trimRetainedPoints(const input::ModelSnapshot& snapshot, base::MemoryBudget& budget)
{
    const aero::AeroReference reference = aero::AeroReference::read(snapshot);
    const aero::AeroBoxes boxes(snapshot, reference, budget);
    const aero::SplineMatrix splines(snapshot, reference, boxes, budget);
    std::vector<base::EntityId> points;
    for (const aero::SplineMatrix::Spline& spline : splines.splines())
        points.insert(points.end(), spline.nodes.begin(), spline.nodes.end());
    std::sort(points.begin(), points.end());
    points.erase(std::unique(points.begin(), points.end()), points.end());
    return points;
}

} // namespace oos::solutions
