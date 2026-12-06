#include "oos/solutions/sol144/TrimSolution.hpp"

#include "TrimStructure.hpp"
#include "oos/aero/divergence/DivergenceSystem.hpp"
#include "oos/aero/dlm/BodyInterference.hpp"
#include "oos/aero/dlm/SlenderBodyTheory.hpp"
#include "oos/aero/supersonic/ConstantPressurePanels.hpp"
#include "oos/aero/trim/ControlSchedules.hpp"
#include "oos/aero/trim/UserVectors.hpp"
#include "oos/base/errors/UnsupportedCardError.hpp"
#include "oos/aero/trim/TrimCorrections.hpp"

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

// The counter of a new stage of the run ("assembly", "aerodynamics", "condensation", "factorisation", "flexibility",
// "trim"), or null without a monitor.
base::ProgressCounter* beginStage(ProgressMonitor* monitor, const char* stage, std::uint64_t total)
{
    return monitor == nullptr ? nullptr : &monitor->beginStage(stage, total);
}

// A variable without user loads has no column of them.
constexpr std::size_t NO_COLUMN = static_cast<std::size_t>(-1);

void advance(base::ProgressCounter* counter) noexcept
{
    if (counter != nullptr)
        counter->advance();
}

// The limits of the trim of a subcase and the weights of its objective when its control surfaces are redundant
// (aero::TrimLimits): the position limits of each AeroControlSurface, its weight 1 / δ_max² (δ_max the larger of its
// two limits in magnitude), and a row per surface with a hinge moment limit: its moment for the pressures of a unit
// value of each variable (`pressuresOfVariables`, n × variables) and for those that do not depend on the variables
// (`fixedPressures`, empty: none), at the dynamic pressure `q`.
aero::TrimLimits limitsOf(const aero::TrimCase& trimCase, const aero::TrimVariables& variables,
                          const aero::HingeMoments& hinges, const linalg::DenseMatrix& pressuresOfVariables,
                          std::span<const double> fixedPressures, double q, base::MemoryBudget& budget)
{
    const std::size_t variableCount = trimCase.settings.size();
    const std::size_t n = pressuresOfVariables.rows();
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
        limits.lower[*x] = surfaces[s].positionLower;
        limits.upper[*x] = surfaces[s].positionUpper;
        const double largest = std::max(std::abs(surfaces[s].positionLower), std::abs(surfaces[s].positionUpper));
        limits.weights[*x] = largest > 0.0 ? 1.0 / (largest * largest) : 1.0;
        if (surfaces[s].hingeMomentLower || surfaces[s].hingeMomentUpper)
            limited.push_back(s);
    }
    if (limited.empty())
        return limits;
    limits.rows = linalg::DenseMatrix(budget, limited.size(), variableCount, "hinge moment limits");
    for (std::size_t x = 0; x < variableCount; ++x)
    {
        const std::vector<double> moments = hinges.momentsOf(
            std::span<const double>(pressuresOfVariables.data() + x * pressuresOfVariables.leadingDimension(), n), q);
        for (std::size_t i = 0; i < limited.size(); ++i)
            limits.rows(i, x) = moments[limited[i]];
    }
    const std::vector<double> fixedMoments =
        fixedPressures.empty() ? std::vector<double>(surfaces.size(), 0.0) : hinges.momentsOf(fixedPressures, q);
    for (const std::size_t s : limited)
    {
        limits.rowOffsets.push_back(fixedMoments[s]);
        limits.rowLower.push_back(surfaces[s].hingeMomentLower.value_or(-aero::TrimLimits::NONE));
        limits.rowUpper.push_back(surfaces[s].hingeMomentUpper.value_or(aero::TrimLimits::NONE));
        limits.rowNames.push_back(base::concatenate({"the hinge moment of ", surfaces[s].label}));
    }
    return limits;
}

// The flow regime of a run, that of the Mach numbers of its trim and divergence cases: the boxes are laid out for one
// steady method (aero::FlowRegime). Throws SolverError for a run with Mach numbers below and above 1.
aero::FlowRegime flowRegimeOfRun(const std::vector<std::optional<aero::TrimCase>>& trimCases,
                                 const std::vector<std::optional<aero::DivergenceCase>>& divergenceCases)
{
    std::optional<double> subsonic;
    std::optional<double> supersonic;
    const auto take = [&](double mach) { (mach > 1.0 ? supersonic : subsonic) = mach; };
    for (const std::optional<aero::TrimCase>& trimCase : trimCases)
        if (trimCase)
            take(trimCase->mach);
    for (const std::optional<aero::DivergenceCase>& divergence : divergenceCases)
        if (divergence)
            for (const double mach : divergence->machs)
                take(mach);
    if (subsonic && supersonic)
        throw base::SolverError(base::concatenate(
            {"the subcases of this static aeroelastic analysis have Mach numbers below 1 and above (",
             std::to_string(*subsonic), " and ", std::to_string(*supersonic),
             "): the doublet-lattice method and the panels of constant pressure place the control points of the "
             "boxes differently, and a run takes one of the two; solve the subsonic and the supersonic subcases in "
             "separate runs (the subcases option of the analysis)"}));
    return supersonic ? aero::FlowRegime::Supersonic : aero::FlowRegime::Subsonic;
}

// The divergence analysis of a subcase: at each Mach number of its AeroDivergence, the lowest divergence dynamic
// pressures of the structure whose slopes under unit box pressures are `slopes` (E of its constraint set). A Mach
// number without a divergence, or with fewer roots than the card asks for, is said to `sink`.
DivergenceSubcaseResult divergenceOf(const aero::DivergenceCase& divergence, const aero::AeroBoxes& boxes,
                                     const aero::AeroReference& reference, const linalg::DenseMatrix& slopes,
                                     base::MemoryBudget& budget, base::DiagnosticSink& sink)
{
    DivergenceSubcaseResult result;
    result.subcase = divergence.subcase;
    result.divergenceSet = divergence.setId;
    result.rootCount = divergence.rootCount;
    for (const double mach : divergence.machs)
    {
        const std::string where = base::concatenate({"AeroDivergence ", std::to_string(divergence.setId), ", Mach ",
                                                     std::to_string(mach)});
        const linalg::DenseLu factor(
            aero::steadyNormalwashFactors(boxes, mach, reference.symmetryXz, reference.symmetryXy, budget), budget);
        if (factor.isSingular())
            throw base::SolverError(base::concatenate(
                {where, ": the aerodynamic influence matrix is singular at box row ",
                 std::to_string(factor.singularColumn()),
                 ": two boxes are at the same place or a box has no area; check the AeroLiftingPanel1 panels for "
                 "overlaps"}));
        aero::DivergenceRoots roots = aero::DivergenceSystem::solve(factor, slopes, divergence.rootCount, budget);
        const std::size_t found = roots.dynamicPressures.size();
        if (!roots.isComplete)
            sink.report(subcaseProblem(
                divergence.subcase, base::Severity::Warning, "divergence-search-stopped",
                base::concatenate({where, ": the search of the divergence roots stopped before they were all settled; ",
                                   std::to_string(found), " of the ", std::to_string(divergence.rootCount),
                                   " asked for are given, and a root may be missing; ask for fewer roots"})));
        else if (found == 0)
            sink.report(subcaseProblem(
                divergence.subcase, base::Severity::Information, "divergence-none",
                base::concatenate({where, ": the structure does not diverge: no dynamic pressure, however high, "
                                          "makes the aerodynamic loads of a deformation hold that deformation"})));
        else if (found < divergence.rootCount)
            sink.report(subcaseProblem(
                divergence.subcase, base::Severity::Information, "divergence-fewer-roots",
                base::concatenate({where, ": the structure has ", std::to_string(found),
                                   " divergence dynamic pressures, fewer than the ",
                                   std::to_string(divergence.rootCount), " the card asks for"})));
        result.machs.push_back({mach, std::move(roots.dynamicPressures), roots.isComplete});
    }
    return result;
}

// The force map of a model with slender bodies: the forces of the lifting boxes as they are, those of the slender
// elements (aero::SlenderBodyTheory) and what the lifting surfaces give the bodies (aero::BodyInterference).
std::vector<aero::WeightTerm> bodyForceTerms(const aero::AeroBoxes& boxes, std::int32_t symmetryXz)
{
    std::vector<aero::WeightTerm> terms = aero::SlenderBodyTheory::forceTerms(boxes, symmetryXz);
    const std::vector<aero::WeightTerm> interference = aero::BodyInterference::forceTerms(boxes, symmetryXz);
    terms.insert(terms.end(), interference.begin(), interference.end());
    return terms;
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

} // namespace

TrimResults TrimSolution::run(base::MemoryBudget& budget) const
{
    const input::ModelSnapshot& snapshot = *m_snapshot;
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
    std::vector<output::OutputPlan>& plans = kept->outputPlans; // bounded by the subcases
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
            plans.push_back(
                output::OutputPlan::forSubcase(snapshot, subcase.tableId, caseSink, m_options.cornerResults));
            plans.back().addRequired(m_options.requiredOutputs);
            if (subcase.isCombination)
            {
                caseSink.report(
                    subcaseProblem(subcase.label, base::Severity::Error, "trim-subcase-combination",
                                   "a SubcaseCombination has no meaning in a static aeroelastic analysis (SOL 144); "
                                   "remove it"));
                continue;
            }
            // The applied loads of the subcase's LOAD, its thermal loads and its enforced displacements: on the
            // full path of an analysis. The condensed path takes none of them, and the design derivatives of a trim
            // the applied loads alone.
            if (subcase.temperatureLoad && (m_options.condensation || m_options.keepsLinearisation))
                caseSink.report(
                    subcaseProblem(subcase.label, base::Severity::Error, "trim-applied-loads",
                                   "thermal loads in a trim subcase (TemperatureSelection(LOAD)) are taken on the "
                                   "full path of an analysis only in this version, not on the condensed path nor "
                                   "with design derivatives; solve without a condensation plan, or remove the "
                                   "selection"));
            // Case Control DEFORM: element deformations apply to SOLs 101, 105, 114 and 200 only (an error in the
            // other solution sequences).
            if (subcase.deformation)
                caseSink.report(
                    subcaseProblem(subcase.label, base::Severity::Error, "trim-applied-loads",
                                   "element deformations in a trim subcase (DeformationLoadSelection) are not "
                                   "applied in a static aeroelastic analysis "
                                   "(DeformationLoadSelection is for SOL 101, 105, 114 and 200 "
                                   "only); remove the DeformationLoadSelection selection"));
            if (subcase.load && m_options.condensation)
                caseSink.report(
                    subcaseProblem(subcase.label, base::Severity::Error, "trim-applied-loads",
                                   "applied loads (StaticLoadSelection) in a trim subcase are taken on the full path "
                                   "only in this version; solve without a condensation plan, or remove "
                                   "the selection"));
            trimCases.back() =
                aero::TrimCase::forSubcase(snapshot, subcase.label, subcase.tableId, m_options.links, caseSink);
            if (trimCases.back() && subcase.controlSchedule)
                controlSchedules.back() =
                    aero::ControlSchedules::forSet(snapshot, subcase.label, *subcase.controlSchedule, caseSink);
            // The design derivatives of a trim are those of its square linear system.
            if (trimCases.back() && m_options.keepsLinearisation &&
                std::any_of(trimCases.back()->settings.begin(), trimCases.back()->settings.end(),
                            [](const aero::TrimSetting& setting)
                            { return setting.state == aero::TrimVariableState::Scheduled; }))
                caseSink.report(subcaseProblem(subcase.label, base::Severity::Error, "trim-scheduled-design",
                                               "the design derivatives of a trim with scheduled control surfaces "
                                               "(AeroControlSchedule) are not supported by this version; fix the "
                                               "surfaces on the AeroTrim, or leave the subcase out of the design"));
            if (subcase.divergence)
                divergenceCases.back() =
                    aero::DivergenceCase::forSet(snapshot, subcase.label, *subcase.divergence, caseSink);
            if (!trimCases.back() && !subcase.divergence)
                caseSink.report(subcaseProblem(subcase.label, base::Severity::Error, "trim-missing",
                                               "a static aeroelastic subcase needs a TrimSelection or a "
                                               "DivergenceSelection selection in its Case Control (TrimSelection = n, "
                                               "DivergenceSelection = n), found neither"));
            // The design derivatives are those of trimmed states.
            if (!trimCases.back() && subcase.divergence && m_options.keepsLinearisation)
                caseSink.report(subcaseProblem(subcase.label, base::Severity::Error, "divergence-design",
                                               "a subcase with a divergence analysis alone (DivergenceSelection "
                                               "without TrimSelection) has no design derivative in this version; "
                                               "leave it out of the design subcases"));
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
    kept->boxes = std::make_unique<const aero::AeroBoxes>(snapshot, reference, budget,
                                                          flowRegimeOfRun(trimCases, divergenceCases));
    const aero::AeroBoxes& boxes = *kept->boxes;
    const aero::TrimVariables variables(snapshot, reference, boxes);
    kept->splines =
        std::make_unique<const aero::SplineMatrix>(snapshot, reference, boxes, budget, m_options.keepsLinearisation);
    const aero::SplineMatrix& splines = *kept->splines;
    const std::size_t n = boxes.size();
    // The direct matrix input: DownwashMatrix's normalwash and AeroPressureMatrix's pressures, a fixed trim variable
    // INTERCEPT of value 1; nothing below is computed without them. Their design derivatives are the linearisation's as
    // built: w_0 and Δcp_e do not depend on the structure, so they drop out of the differentiated trim equations, taken
    // at the trimmed state, which holds their part.
    const aero::TrimCorrections corrections(snapshot, boxes, budget);
    const bool hasIntercept = !corrections.isEmpty();
    // The weighting of the theoretical forces (AeroWeightingMatrix): the loads of the boxes on the structure, their
    // resultants and their hinge moments are those of the weighted forces. The pressures given beside the lattice's
    // (AeroPressureMatrix, an AeroPressureVector) are not theoretical: with a weighting they are refused, as are the
    // design derivatives.
    // The slender bodies give their forces through the same map (aero::SlenderBodyTheory::forceTerms): the box of a
    // slender element holds its normalwash, and its force is that of the slender body theory.
    if (boxes.hasBodies() && !corrections.weightTerms().empty())
        throw base::UnsupportedCardError(base::concatenate(
            {corrections.weightSource(), ": a weighting of the theoretical aerodynamic forces on a model with slender "
                                         "bodies (AeroBody2) is not supported by this version; remove the matrix"}));
    const aero::ForceWeighting weighting(boxes, boxes.hasBodies() ? bodyForceTerms(boxes, reference.symmetryXz)
                                                                  : corrections.weightTerms());
    const std::string weightingName =
        boxes.hasBodies() ? std::string("the slender bodies of the model (AeroBody2)") : corrections.weightSource();
    if (!weighting.isIdentity() && corrections.hasPressures())
        throw base::UnsupportedCardError(base::concatenate(
            {weightingName, ": a weighting of the theoretical aerodynamic forces, or slender bodies, together with "
                            "pressures given beside them (",
             corrections.pressureSource(),
             ") is not supported by this version, which would have to weight the ones and not the others; remove one "
             "of the two"}));
    if (!weighting.isIdentity() && m_options.keepsLinearisation)
        throw base::SolverError(base::concatenate(
            {weightingName, ": the design derivatives of a trim with a weighting of the theoretical aerodynamic "
                            "forces, or with slender bodies, are not supported by this version; leave the static "
                            "aeroelastic subcases out of the design"}));
    // The bodies whose interference with the lifting surfaces is left out (aero::BodyInterference).
    if (const std::string left = bodiesWithoutInterference(boxes); !left.empty())
        sink.report(subcaseProblem(
            subcases.empty() ? 1 : subcases.front().label, base::Severity::Warning, "body-interference-not-computed",
            base::concatenate(
                {"the effect of the lifting surfaces on the slender bodies (AeroBody2) ", left,
                 " is not computed: it needs interference elements (AeroBody2.interferenceElemCount), their angles "
                 "(AeroBodyProp2.angleListId1) and a circular section (AeroBodyProp2.aspectRatio of 1); these bodies "
                 "carry their own forces and act on the lifting surfaces, but the lift a wing carries over to them "
                 "is missing"})));
    kept->hinges = std::make_unique<const aero::HingeMoments>(boxes, variables, &weighting);
    const auto& hinges = *kept->hinges;
    for (std::size_t j = 0; j < n; ++j)
        results.boxIds.push_back(boxes[j].id);
    for (std::size_t s = 0; s < hinges.surfaceCount(); ++s)
        results.surfaces.push_back(hinges.labelOf(s));
    results.surfaceDefinitions = variables.controlSurfaces();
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
    // each AeroControlSurface (its boxes about the origin of its system, the moment about its y axis).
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
    for (const aero::TrimVariables::ControlSurface& surface : variables.controlSurfaces())
    {
        // One point per component: the boxes of each about the y axis of its own system (the second component's point
        // is named after the surface with the suffix "-2").
        for (const bool ofSecond : {false, true})
        {
            if (ofSecond && !surface.hasSecondComponent())
                continue;
            const std::int32_t listId = ofSecond ? surface.aeroListId2 : surface.aeroListId1;
            const std::int32_t frameId = ofSecond ? surface.frameId2 : surface.frameId1;
            output::MonitorPoint1Definition hinge;
            hinge.name = ofSecond ? surface.label + "-2" : surface.label;
            hinge.label = surface.label + "   - Control Surface Hinge Moment";
            hinge.component = std::to_string(listId != 0 ? listId : surface.id);
            hinge.pointClass = "hingeMoment";
            hinge.axes = 5; // the moment about the hinge line, the y axis of the component's system
            hinge.isAerodynamic = true;
            hinge.positionFrameId = frameId;
            hinge.displacementFrameId = frameId;
            const std::size_t begin = ofSecond ? surface.secondBegin : 0;
            const std::size_t end = ofSecond ? surface.boxes.size() : surface.secondBegin;
            for (std::size_t position = begin; position < end; ++position)
                hinge.ids.push_back(boxes[surface.boxes[position]].id);
            results.monitorPoints.push_back(std::move(hinge));
        }
    }
    std::vector<output::MonitorPoint1> monitors; // bounded by the monitor points
    for (const output::MonitorPoint1Definition& definition : results.monitorPoints)
        monitors.emplace_back(definition, snapshot, dofMap, reference, boxes);
    // The MonitorNodeForceSum3: the grid point forces of their elements and the loads TemperatureLoadFlag keeps at
    // their grid points, in the trimmed state (output::MonitorPoint3).
    results.monitorPoints3 = m_options.monitorPoints3;
    std::vector<output::MonitorPoint3> monitors3; // bounded by the monitor points
    for (const output::MonitorPoint3Definition& definition : results.monitorPoints3)
        monitors3.emplace_back(definition, snapshot, elementSet, dofMap);
    // The user-defined aerodynamics of the trim variables (AeroDownwash, AeroPressureVector, AeroForceVector).
    const aero::UserVectors userAerodynamics(snapshot, reference, boxes);
    if (!userAerodynamics.isEmpty() && m_options.keepsLinearisation)
        throw base::SolverError("the design derivatives of a trim with user-defined aerodynamic vectors "
                                "(AeroDownwash, AeroPressureVector, AeroForceVector) are not supported by this "
                                "version; leave the static aeroelastic subcases out of the design");
    for (const std::optional<aero::TrimCase>& trimCase : trimCases)
        if (trimCase)
            checkVariables(*trimCase, variables, userAerodynamics, sink);

    // The structural results of a trimmed state (the tables its output plan asks for): the displacements, the applied
    // loads (the aerodynamic loads on the structure and the inertial loads, whose resultant is
    // zero in the supported directions), the SPC forces (K·u − P − the MPC forces on the s and r sets: the reactions of
    // the SPCs, zero at the supports to round-off), the MPC forces, the element results, the grid point forces and the
    // strain energy.
    const auto recoverStructure = [&](base::EntityId subcase, const output::OutputPlan& plan,
                                      std::span<const double> displacements, std::span<const double> applied,
                                      std::span<const double> thermalLoads,
                                      const elements::ElementTemperatures* temperatures,
                                      std::span<const double> supportAccelerations, const TrimStructure& structure,
                                      std::span<const std::vector<elements::ElementLineLoad>> lineLoads,
                                      base::MemoryBudget& recoveryBudget, output::ResultArrays& arrays,
                                      std::vector<std::array<double, 6>>& monitor3Loads)
    {
        base::BudgetedBuffer<double> elementForces(recoveryBudget, gSize, "trimmed K u");
        std::vector<output::StiffnessRecovery::UnitRow> unitRows; // the condensed path's units not recovered
        structure.elementForces(displacements, supportAccelerations, elementForces.span(), unitRows, recoveryBudget);
        // What acts on the grid points beside the elements' K·u: the applied loads, and with temperatures their
        // equivalent loads (the forces of the elements are K·u − P_T), which no output shows as a load.
        base::BudgetedBuffer<double> withThermal(recoveryBudget, thermalLoads.empty() ? 0 : gSize,
                                                 "trimmed loads with the thermal ones");
        for (std::size_t dof = 0; dof < withThermal.size(); ++dof)
            withThermal[dof] = applied[dof] + thermalLoads[dof];
        const std::span<const double> acting = thermalLoads.empty() ? applied : withThermal.span();
        base::BudgetedBuffer<double> mpcForces(recoveryBudget, gSize, "trimmed MPC forces");
        structure.gm().computeMpcForces(elementForces.span(), acting, mpcForces.span());
        base::BudgetedBuffer<double> spcForces(recoveryBudget, gSize, "trimmed SPC forces");
        const std::span<const std::uint8_t> isConstrained = structure.isConstrained();
        for (std::size_t dof = 0; dof < gSize; ++dof)
            spcForces[dof] = isConstrained[dof] != 0 ? elementForces[dof] - acting[dof] - mpcForces[dof] : 0.0;
        // The element formulation: its supports of edges and faces reported at their grid points, and its relations
        // left out of the multipoint constraint forces (they are no card of the model).
        structure.carryDerivedReactions(spcForces.span());
        if (structure.gm().hasFormulationRows())
            structure.gm().computeMpcForces(elementForces.span(), acting, mpcForces.span(),
                                            assembly::RigidElimination::Rows::OfCards);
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

    // The resultants of the boxes on the rigid configuration (unsplined): the force A_j n_j at the force point, or
    // with a weighting the weighted loads at the centers of the boxes that this force becomes.
    const base::Vec3 origin = reference.referenceOriginInAeroFrame();
    linalg::DenseMatrix boxResultant(budget, 6, n, "box resultants");
    std::vector<double> unitForces(weighting.isIdentity() ? 0 : n, 0.0); // bounded by the boxes
    for (std::size_t j = 0; j < n; ++j)
    {
        if (weighting.isIdentity())
        {
            const base::Vec3 force = boxes[j].area * boxes[j].normal;
            storeResultant({force, base::cross(boxes[j].forcePoint - origin, force)}, boxResultant, j);
            continue;
        }
        unitForces[j] = boxes[j].area;
        storeResultant(weighting.resultantOf(weighting.centerLoadsOf(unitForces), origin), boxResultant, j);
        unitForces[j] = 0.0;
    }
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
    // so that two subcases share a constraint set only with the same ones. The full path of an analysis applies them
    // (the enforced values of the SPC cards too, checked set by set below); the condensed path and the design
    // derivatives do not.
    const bool takesEnforced = !m_options.condensation && !m_options.keepsLinearisation;
    const std::vector<base::EntityId> enforcedSets = assembly::SpcSet::enforcedSetIds(constraints);
    std::vector<std::vector<input::LoadTerm>> enforcedTerms(subcases.size());
    for (std::size_t s = 0; s < subcases.size(); ++s)
    {
        enforcedTerms[s] = assembly::SpcSet::enforcedTermsOf(snapshot.findLoads(), enforcedSets, subcases[s].load);
        if (!enforcedTerms[s].empty() && !takesEnforced)
            sink.report(subcaseProblem(
                subcases[s].label, base::Severity::Error, "trim-enforced",
                "enforced displacements (EnforcedMotionConstr in the StaticLoadSelection set) in a trim subcase are "
                "taken on the full path of an analysis only in this version, not on the condensed path nor with "
                "design derivatives; remove them from the load set"));
    }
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
        (!userAerodynamics.isEmpty() ||
         std::any_of(subcases.begin(), subcases.end(),
                     [](const StaticSubcase& subcase) { return subcase.load || subcase.temperatureLoad; })))
        loadBuilder = std::make_unique<assembly::LoadVectorBuilder>(elementSet, dofMap, budget);
    std::vector<assembly::SpcSet>& spcSets = kept->spcSets; // per subcase
    std::vector<std::size_t>& solved = kept->solved;        // bounded by the subcases
    std::unique_ptr<CondensedStatics>& condensed = kept->condensed;
    std::vector<output::OutputPlan> condensedPlans; // per subcase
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
        std::optional<assembly::SpcSet>& groupSpc = keptGroup.spc;
        // With the supports the element formulation derives from them (its edges and faces), and the enforced
        // motions of the load set of the group's subcases (the same for all of them).
        if (!condensed)
            groupSpc.emplace(assembly::withFormulationSupports(
                assembly::SpcSet(constraints, snapshot.findLoads(), dofMap, first.spc,
                                 enforcedTerms[group.front()].empty() ? std::nullopt : first.load, budget, sink),
                dofMap, model.formulation(), model.layoutKind(), budget, sink));
        const assembly::SpcSet& spc = condensed ? spcSets[group.front()] : *groupSpc;
        if (!spc.enforcedDisplacements().empty() && !takesEnforced)
            sink.report(subcaseProblem(
                first.label, base::Severity::Error, "trim-enforced",
                "enforced displacements (SinglePointConstr D) in a trim subcase are taken on the full path of an "
                "analysis only in this version, not on the condensed path nor with design derivatives; remove "
                "them"));
        // The enforced displacements Y of the set on the g set (the m set from Gm), and what a displacement field
        // gains from them: Y on its constrained DOFs, and its m set again.
        const std::span<const assembly::EnforcedDisplacement> enforcedValues =
            takesEnforced ? spc.enforcedDisplacements() : std::span<const assembly::EnforcedDisplacement>{};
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
            structure = std::make_unique<CondensedStructure>(*condensed, std::move(loadGroup), spc, supportDofs,
                                                             rigidModes, reference.referenceFrame.axes, budget);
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

        advance(beginStage(monitor, "flexibility", 1));
        keptGroup.flexibility =
            flexibilityOf(*structure, dofMap, reference, boxes, splines, weighting, rigidModes, cancellation, budget);
        const BoxFlexibility& flexibility = keptGroup.flexibility;
        const std::size_t r = structure->supportCount();
        results.timings.flexibility += watch.lap();

        // E_R = E − (S·K⁻¹·M·D_r)·m_rr⁻¹·(D_rᵀ·T), the slopes of the relieved loads; m_rr⁻¹·(D_rᵀ·T) kept for the
        // inertia of the free body.
        linalg::DenseMatrix relievedSlopes;
        linalg::DenseMatrix& supportAccelerationsOfBoxes = keptGroup.supportAccelerationsOfBoxes; // r × n
        std::unique_ptr<linalg::DenseLu>& supportMass = keptGroup.supportMass;
        if (r > 0)
        {
            linalg::DenseMatrix copy(budget, r, r, "support mass factor");
            for (std::size_t j = 0; j < r; ++j)
                for (std::size_t i = 0; i < r; ++i)
                    copy(i, j) = flexibility.supportMass(i, j);
            supportMass = std::make_unique<linalg::DenseLu>(std::move(copy), budget);
            if (supportMass->isSingular())
                throw base::SolverError(base::concatenate({"subcase ", std::to_string(first.label),
                                                           ": the FreeBodySupport DOFs move no mass (D_rᵀ·M·D_r is "
                                                           "singular); support the rigid-body motions at "
                                                           "DOFs whose motion moves the mass of the model"}));
            supportAccelerationsOfBoxes = linalg::DenseMatrix(budget, r, n, "support accelerations of boxes");
            for (std::size_t j = 0; j < n; ++j)
                for (std::size_t k = 0; k < r; ++k)
                    supportAccelerationsOfBoxes(k, j) = flexibility.supportLoads(k, j);
            supportMass->solve(supportAccelerationsOfBoxes.view());
            relievedSlopes = linalg::DenseMatrix(budget, n, n, "relieved slopes E_R");
            for (std::size_t j = 0; j < n; ++j)
                for (std::size_t i = 0; i < n; ++i)
                {
                    double correction = 0.0;
                    for (std::size_t k = 0; k < r; ++k)
                        correction += flexibility.inertialSlopes(i, k) * supportAccelerationsOfBoxes(k, j);
                    relievedSlopes(i, j) = flexibility.slopes(i, j) - correction;
                }
        }

        std::optional<double> factorMach;
        linalg::DenseMatrix normalwash; // D of the steady method at factorMach
        base::ProgressCounter* trimmed = beginStage(monitor, "trim", group.size());
        for (const std::size_t s : group)
        {
            checkCancelled(cancellation);
            advance(trimmed);
            if (divergenceCases[s])
            {
                results.divergence.push_back(
                    divergenceOf(*divergenceCases[s], boxes, reference, flexibility.slopes, budget, sink));
                results.timings.divergence += watch.lap();
            }
            if (!trimCases[s])
                continue;
            const aero::TrimCase& trimCase = *trimCases[s];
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
            std::vector<std::size_t> loadColumnOf(m, NO_COLUMN); // per variable: its column of the user loads
            std::size_t userLoadCount = 0;
            for (const aero::UserVariableVectors& user : userVectors)
                if (!user.loads.empty())
                    loadColumnOf[user.variable] = userLoadCount++;
            if (userLoadCount > 0 && condensed)
                sink.report(subcaseProblem(subcases[s].label, base::Severity::Error, "trim-applied-loads",
                                           "the forces of a trim variable on the structure (AeroForceVector) are "
                                           "taken on the full path only in this version; solve without a "
                                           "condensation plan"));
            if (!weighting.isIdentity() &&
                std::any_of(userVectors.begin(), userVectors.end(),
                            [](const aero::UserVariableVectors& user) { return !user.pressures.empty(); }))
                sink.report(subcaseProblem(subcases[s].label, base::Severity::Error, "trim-weighted-pressures",
                                           "a weighting of the theoretical aerodynamic forces together with the "
                                           "pressures of an AeroPressureVector is not supported by this version, "
                                           "which would have to weight the ones and not the others; remove one of "
                                           "the two"));
            stopOnErrors(sink, "the user aerodynamic vectors");
            linalg::DenseMatrix userLoads(budget, userLoadCount > 0 ? gSize : 0, userLoadCount, "user loads");
            linalg::DenseMatrix userLoadSlopes(budget, n, userLoadCount, "slopes of the user loads");
            linalg::DenseMatrix userSupportLoads(budget, r, userLoadCount, "user loads on the supports");
            linalg::DenseMatrix userSupportAccelerations(budget, r, userLoadCount, "accelerations of the user loads");
            for (const aero::UserVariableVectors& user : userVectors)
            {
                for (std::size_t j = 0; j < user.normalwash.size(); ++j)
                    rigid(j, user.variable) += user.normalwash[j];
                if (user.loads.empty())
                    continue;
                const std::size_t column = loadColumnOf[user.variable];
                base::BudgetedBuffer<double> loads(budget, gSize, "user load set");
                for (const aero::UserVariableVectors::Load& load : user.loads)
                {
                    std::fill(loads.data(), loads.data() + gSize, 0.0);
                    loadBuilder->addLoads(load.loadSet, &*mass, loads.span(), budget, sink);
                    const double factor = load.factor * (load.isPerDynamicPressure ? q : 1.0);
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        userLoads(dof, column) += factor * loads[dof];
                }
            }
            if (userLoadCount > 0)
            {
                stopOnErrors(sink, "the user aerodynamic forces");
                const linalg::DenseMatrix noAccelerations(budget, r, 0, "no support accelerations");
                linalg::DenseMatrix displacements(budget, gSize, userLoadCount, "displacements of the user loads");
                structure->solve(userLoads.view(), noAccelerations.view(), displacements.view(), false, budget);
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
            // body unrestrained (E_R, and S·K_ll⁻¹·(P − M·D_r·m_rr⁻¹·D_rᵀ·P)).
            for (const aero::UserVariableVectors& user : userVectors)
            {
                const std::size_t x = user.variable;
                const std::size_t column = loadColumnOf[x];
                for (std::size_t j = 0; j < n; ++j)
                {
                    double restrainedSlope = 0.0;
                    double freeSlope = 0.0;
                    for (std::size_t l = 0; l < user.pressures.size(); ++l)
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
                    double restrainedFeedback = 0.0;
                    double freeFeedback = 0.0;
                    for (std::size_t l = 0; l < n; ++l)
                    {
                        restrainedFeedback += flexibility.slopes(j, l) * fixedPressures[l];
                        if (r > 0)
                            freeFeedback += relievedSlopes(j, l) * fixedPressures[l];
                    }
                    rigidIntercept(j, 0) = interceptNormalwash[j];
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
            if (hasIntercept)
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
            const bool hasApplied = subcases[s].load.has_value() && !condensed;
            const bool hasFixedLoads = hasApplied || temperatures != nullptr || !enforcedValues.empty();
            base::BudgetedBuffer<double> applied(budget, hasApplied ? gSize : 0, "trim applied loads");
            base::BudgetedBuffer<double> thermal(budget, temperatures ? gSize : 0, "trim thermal loads");
            base::BudgetedBuffer<double> fixedLoads(budget, hasFixedLoads ? gSize : 0, "trim fixed loads");
            std::vector<double> appliedPressures; // bounded by the boxes, empty without fixed loads
            std::vector<double> constant;         // bounded by the supports
            std::vector<std::vector<elements::ElementLineLoad>> lineLoads; // bounded by the batches
            if (hasFixedLoads)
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
                    loadBuilder->checkThermalLoads(*temperatureView, sink);
                    stopOnErrors(sink, "the thermal loads");
                    loadBuilder->addThermalLoads(*temperatureView, thermal.span());
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        fixedLoads[dof] += thermal[dof];
                }
                stopOnErrors(sink, "the applied loads");
                if (!enforcedValues.empty())
                {
                    base::BudgetedBuffer<double> enforced(budget, gSize, "trim enforced displacements");
                    std::fill(enforced.data(), enforced.data() + gSize, 0.0);
                    addEnforced(*structure, enforced.span());
                    base::BudgetedBuffer<double> forces(budget, gSize, "trim enforced forces");
                    std::vector<output::StiffnessRecovery::UnitRow> noUnitRows;
                    structure->elementForces(enforced.span(), {}, forces.span(), noUnitRows, budget);
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        fixedLoads[dof] -= forces[dof];
                }
                linalg::DenseMatrix appliedColumn(budget, gSize, 1, "trim applied load column");
                for (std::size_t dof = 0; dof < gSize; ++dof)
                    appliedColumn(dof, 0) = fixedLoads[dof];
                const linalg::DenseMatrix noAccelerations(budget, r, 0, "no support accelerations");
                linalg::DenseMatrix appliedDisplacements(budget, gSize, 1, "trim applied load displacements");
                structure->solve(appliedColumn.view(), noAccelerations.view(), appliedDisplacements.view(), false,
                                 budget);
                if (!enforcedValues.empty())
                    addEnforced(*structure, std::span<double>(&appliedDisplacements(0, 0), gSize));
                linalg::DenseMatrix pressures(budget, n, 1, "trim applied load pressures");
                slopesOf(splines, dofMap, std::span<const double>(&appliedDisplacements(0, 0), gSize), pressures.view(),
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
            const aero::TrimLimits limits =
                limitsOf(trimCase, variables, hinges, restrained, fixedPressures, q, budget);
            aero::TrimSystemInputs trimInputs;
            trimInputs.equations = &equations;
            trimInputs.constant = constant;
            trimInputs.schedules = schedules;
            trimInputs.limits = &limits;
            const aero::TrimSystemSolution trimSolution = aero::TrimSystem::solve(trimCase, trimInputs, budget);
            const std::vector<double>& values = trimSolution.values;
            for (const std::string& label : trimSolution.extrapolated)
                sink.report(subcaseProblem(
                    subcases[s].label, base::Severity::Warning, "trim-schedule-extrapolated",
                    base::concatenate({"the schedule of ", label, " is read at an angle of attack beyond the angles "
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
                sink.report(subcaseProblem(
                    subcases[s].label, base::Severity::Information, "trim-redundant",
                    base::concatenate({"AeroTrim ", std::to_string(trimCase.setId),
                                       " has more free variables than supported DOFs: the trim of the smallest "
                                       "control surface deflections, each over its largest allowed one, is given; at "
                                       "a limit: ",
                                       reached.empty() ? "nothing" : reached})));
            }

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
            if (hasIntercept)
            {
                const std::vector<double> noAcceleration(r, 0.0);
                result.reference =
                    derivativeRowOf(std::span<const double>(&rigidIntercept(0, 0), n),
                                    std::span<const double>(&restrainedIntercept(0, 0), n),
                                    std::span<const double>(&unrestrainedIntercept(0, 0), n), noAcceleration);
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
                if (const std::size_t column = loadColumnOf[x]; column != NO_COLUMN)
                {
                    // The user loads are aerodynamic forces of the variable: their resultant over q joins its
                    // coefficients on the structure, and their part of the inertia of the free body.
                    const std::array<double, 6> loadCoefficients = aero::ReferenceCoefficients::of(
                        reference,
                        scaled(resultantOf(rigidModes, reference,
                                           std::span<const double>(&userLoads(0, column), gSize)),
                               1.0 / q));
                    std::vector<double> relieved(r, 0.0);
                    for (std::size_t k = 0; k < r; ++k)
                        relieved[k] = userSupportAccelerations(k, column) / q;
                    const std::array<double, 6> inertialCoefficients =
                        aero::ReferenceCoefficients::of(reference, combine(flexibility.inertialResultant, relieved));
                    for (std::size_t c = 0; c < loadCoefficients.size(); ++c)
                    {
                        row.rigidSplined[c] += loadCoefficients[c];
                        row.elasticRestrained[c] += loadCoefficients[c];
                        if (r > 0)
                        {
                            row.elasticUnrestrained[c] += loadCoefficients[c];
                            row.inertialUnrestrained[c] += inertialCoefficients[c];
                        }
                    }
                }
                result.derivatives.push_back(std::move(row));
            }
            for (std::size_t surface = 0; surface < hinges.surfaceCount(); ++surface)
            {
                HingeMomentDerivatives hinge;
                hinge.surface = hinges.labelOf(surface);
                result.hingeMomentDerivatives.push_back(std::move(hinge));
            }
            if (hasIntercept)
            {
                // The reference row: the hinge moment coefficients of the intercept's pressures.
                const std::vector<double> rigidHinge =
                    hinges.coefficientsOf(std::span<const double>(&rigidIntercept(0, 0), n));
                const std::vector<double> restrainedHinge =
                    hinges.coefficientsOf(std::span<const double>(&restrainedIntercept(0, 0), n));
                const std::vector<double> unrestrainedHinge =
                    r > 0 ? hinges.coefficientsOf(std::span<const double>(&unrestrainedIntercept(0, 0), n))
                          : std::vector<double>(hinges.surfaceCount(), 0.0);
                for (std::size_t surface = 0; surface < hinges.surfaceCount(); ++surface)
                    result.hingeMomentDerivatives[surface].atReference = {rigidHinge[surface], restrainedHinge[surface],
                                                                          unrestrainedHinge[surface]};
            }
            for (std::size_t x = 0; x < m; ++x)
            {
                const std::vector<double> rigidHinge = hinges.coefficientsOf(std::span<const double>(&rigid(0, x), n));
                const std::vector<double> restrainedHinge =
                    hinges.coefficientsOf(std::span<const double>(&restrained(0, x), n));
                const std::vector<double> unrestrainedHinge =
                    r > 0 ? hinges.coefficientsOf(std::span<const double>(&unrestrained(0, x), n))
                          : std::vector<double>(hinges.surfaceCount(), 0.0);
                for (std::size_t surface = 0; surface < hinges.surfaceCount(); ++surface)
                    result.hingeMomentDerivatives[surface].perVariable.push_back(
                        {rigidHinge[surface], restrainedHinge[surface], unrestrainedHinge[surface]});
            }

            // The trimmed state: Δcp = Σ_x u_x·Δcp_x (restrained), ü_r = Σ_x u_x·ü_r(x), and the displacements
            // u_l = K_ll⁻¹·(q·T·Δcp − M·D_r·ü_r).
            for (std::size_t x = 0; x < m; ++x)
                result.variables.push_back({variables.idOf(trimCase.settings[x].label), trimCase.settings[x].label,
                                            trimCase.settings[x].kind, trimCase.settings[x].state, values[x]});
            result.isRedundant = trimSolution.isRedundant;
            result.limitsReached = trimSolution.atLimit;
            result.printsPressures = plans[s].isAeroPressureRequested();
            result.printsForces = plans[s].isAeroForceRequested();
            result.pressures = appliedPressures;
            result.pressures.resize(n, 0.0);
            result.supportAccelerations.assign(r, 0.0);
            for (std::size_t x = 0; x < m; ++x)
            {
                for (std::size_t j = 0; j < n; ++j)
                    result.pressures[j] += restrained(j, x) * values[x];
                for (std::size_t k = 0; k < r; ++k)
                    result.supportAccelerations[k] += accelerations(k, x) * values[x];
            }
            if (hasIntercept)
                for (std::size_t j = 0; j < n; ++j)
                    result.pressures[j] += restrainedIntercept(j, 0);
            result.hingeMoments = hinges.momentsOf(result.pressures, q);
            {
                std::vector<double> boxForces(n, 0.0); // bounded by the boxes
                for (std::size_t j = 0; j < n; ++j)
                    boxForces[j] = q * result.pressures[j] * boxes[j].area;
                linalg::DenseMatrix boxLoads(budget, gSize, 1, "trimmed box loads");
                addPointLoads(structuralLoadsOf(splines, weighting, boxForces), dofMap,
                              std::span<double>(&boxLoads(0, 0), gSize));
                // The user loads of the variables at their trimmed values, aerodynamic loads as those of the boxes.
                for (std::size_t x = 0; x < m; ++x)
                    if (loadColumnOf[x] != NO_COLUMN)
                        for (std::size_t dof = 0; dof < gSize; ++dof)
                            boxLoads(dof, 0) += values[x] * userLoads(dof, loadColumnOf[x]);
                // The applied loads of the outputs, the box loads and P − M·D_r·ü_r (the equivalent loads of the
                // temperatures and of the enforced displacements are not loads of the model).
                base::BudgetedBuffer<double> loads(budget, gSize, "trimmed loads");
                for (std::size_t dof = 0; dof < gSize; ++dof)
                    loads[dof] = boxLoads(dof, 0) + (hasApplied ? applied[dof] : 0.0);
                for (std::size_t k = 0; k < r; ++k)
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        loads[dof] -= structure->massModes()(dof, k) * result.supportAccelerations[k];
                if (hasFixedLoads)
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        boxLoads(dof, 0) += fixedLoads[dof];
                linalg::DenseMatrix supportAccelerations(budget, r, 1, "trimmed support accelerations");
                for (std::size_t k = 0; k < r; ++k)
                    supportAccelerations(k, 0) = result.supportAccelerations[k];
                linalg::DenseMatrix trimmed(budget, gSize, 1, "trimmed displacements of the solve");
                structure->solve(boxLoads.view(), supportAccelerations.view(), trimmed.view(), true, budget);
                if (!enforcedValues.empty())
                    addEnforced(*structure, std::span<double>(&trimmed(0, 0), gSize));
                result.displacements = base::BudgetedBuffer<double>(budget, gSize, "trimmed displacements");
                for (std::size_t dof = 0; dof < gSize; ++dof)
                    result.displacements[dof] = trimmed(dof, 0);
                recoverStructure(result.subcase, condensed ? condensedPlans[s] : plans[s], result.displacements.span(),
                                 loads.span(), temperatures ? thermal.span() : std::span<const double>(),
                                 temperatureView, result.supportAccelerations, *structure, lineLoads, budget,
                                 results.arrays, result.monitor3Loads);
            }
            // The forces of the boxes at their aerodynamic grid points, the box centers (AEROF): the normal force
            // q·Δcp·A and its moment about the spanwise axis of the box, F·(x_c − x_f) (positive for a force along
            // the normal ahead of the center).
            boxResultants(boxes, result.pressures, q, result.boxForces, result.boxMoments);
            // The forces q·Δcp·A of the lattice at the force points, before any weighting: what the structure and the
            // monitor points take through the weighting. With one, the forces and moments given at the centers are
            // the weighted ones (the moment of the output is minus the one that works in the slope).
            const std::vector<double> theoreticalForces = result.boxForces; // bounded by the boxes
            if (!weighting.isIdentity())
            {
                const aero::CenterLoads weighted = weighting.centerLoadsOf(theoreticalForces);
                result.boxForces = weighted.forces;
                for (std::size_t j = 0; j < n; ++j)
                    result.boxMoments[j] = -weighted.moments[j];
            }
            if (!monitors.empty())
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
                const auto structuralLoadsOf = [&](std::span<const double> boxForces)
                {
                    base::BudgetedBuffer<double> loads(budget, gSize, "monitor point loads");
                    std::fill(loads.data(), loads.data() + gSize, 0.0);
                    addPointLoads(trim::structuralLoadsOf(splines, weighting, boxForces), dofMap, loads.span());
                    return loads;
                };
                // The loads of the boxes on an aerodynamic monitor point: their forces at their force points, or
                // with a weighting the weighted loads at their centers.
                const auto boxLoadsOn = [&](const output::MonitorPoint1& monitor, std::span<const double> boxForces)
                {
                    if (weighting.isIdentity())
                        return monitor.loadsOfBoxes(boxForces);
                    const aero::CenterLoads weighted = weighting.centerLoadsOf(boxForces);
                    return monitor.loadsOfCenterLoads(weighted.forces, weighted.moments);
                };
                base::BudgetedBuffer<double> rigidLoads = structuralLoadsOf(rigidForces);
                base::BudgetedBuffer<double> elasticLoads = structuralLoadsOf(theoreticalForces);
                for (std::size_t x = 0; x < m; ++x)
                    if (loadColumnOf[x] != NO_COLUMN)
                        for (std::size_t dof = 0; dof < gSize; ++dof)
                        {
                            const double load = values[x] * userLoads(dof, loadColumnOf[x]);
                            rigidLoads[dof] += load;
                            elasticLoads[dof] += load;
                        }
                base::BudgetedBuffer<double> inertialLoads(budget, gSize, "monitor point inertia");
                std::fill(inertialLoads.data(), inertialLoads.data() + gSize, 0.0);
                for (std::size_t k = 0; k < r; ++k)
                    for (std::size_t dof = 0; dof < gSize; ++dof)
                        inertialLoads[dof] += structure->massModes()(dof, k) * result.supportAccelerations[k];
                for (const output::MonitorPoint1& monitor : monitors)
                {
                    std::array<std::array<double, 6>, output::MONITOR_CONTRIBUTION_COUNT> loads{};
                    if (monitor.definition().isAerodynamic)
                    {
                        loads[output::RigidAir] = boxLoadsOn(monitor, rigidForces);
                        loads[output::ElasticRestrained] = boxLoadsOn(monitor, theoreticalForces);
                    }
                    else
                    {
                        loads[output::RigidAir] = monitor.loadsOfStructure(rigidLoads.span());
                        loads[output::ElasticRestrained] = monitor.loadsOfStructure(elasticLoads.span());
                        loads[output::Inertial] = monitor.loadsOfStructure(inertialLoads.span());
                        if (hasApplied)
                        {
                            // The applied loads (rigid and restrained: the same loads, not
                            // aerodynamic).
                            loads[output::RigidApplied] = monitor.loadsOfStructure(applied.span());
                            loads[output::RestrainedApplied] = loads[output::RigidApplied];
                        }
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
                state.dynamicPressure = q;
                state.feedback = feedback;
                state.trimCase = trimCase;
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
