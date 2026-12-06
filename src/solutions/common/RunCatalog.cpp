#include "oos/solutions/common/RunCatalog.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/elements/shells/Laminate.hpp"
#include "oos/input/tables/ConstraintTable.hpp"
#include "oos/input/tables/ParamTable.hpp"

#include <algorithm>
#include <array>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace oos::solutions
{

namespace
{

// The cards a static run ignores (damping, dynamic or thermal-only data, plot elements, the lists of names and the
// parameters of result files that other programs read), restricted to the cards the snapshot can hold, and the
// eigenvalue methods; sorted for the binary search.
constexpr std::array<std::string_view, 25> IGNORED_CARDS{
    "AeroLabelList",      "BucklingEigenMethod", "BushPropFreq",       "ComplexEigenMethod",   "ComplexEigenPoles",
    "DamperDofInline",    "DamperDofProperty",   "DamperProp",         "DamperPropFreq",       "DamperScalarInline",
    "DamperScalarProperty", "HeatAnisoMat",      "HeatCapacity2",      "HeatCapacityProp5",    "HeatIsoMat",
    "LanczosEigenMethod", "PlotLine2",           "PlotQuad4",          "PlotTria3",            "RealEigenMethod",
    "ResultFileParams",   "SpringPropFreq",      "TableModalDamping1", "ViscousDamper2",       "ViscousDamperProp"};
static_assert(std::is_sorted(IGNORED_CARDS.begin(), IGNORED_CARDS.end()));

// A PARAM the input format defines but that changes nothing in this version (by its neutral name), with the reason
// given to the user.
struct IgnoredParameter
{
    std::string_view name;
    std::string_view reason;
};

// None in this version (ShellDrillingStiffness is the drilling factor of the ShellQuad4, ShellTria3, ShellQuad8 and
// ShellTria6: elements::ShellDirectors).
constexpr std::array<IgnoredParameter, 0> IGNORED_PARAMETERS{};

// One warning per ignored PARAM the model gives, in the Bulk Data or in any Case Control section.
void reportIgnoredParameters(const input::ModelSnapshot& snapshot, std::vector<base::Diagnostic>& ignored)
{
    if (!snapshot.hasTable(input::TableRole::Params))
        return;
    const base::DictionaryView names = snapshot.params().reader().dictionaryTexts("name");
    for (const IgnoredParameter& parameter : IGNORED_PARAMETERS)
    {
        bool isGiven = false;
        for (std::int64_t row = 0; row < names.size() && !isGiven; ++row)
            isGiven = names[row] == parameter.name;
        if (!isGiven)
            continue;
        const std::string label = std::string(parameter.name);
        base::Diagnostic diagnostic;
        diagnostic.severity = base::Severity::Warning;
        diagnostic.code = "ignored-parameter";
        diagnostic.card = base::concatenate({"PARAM ", label});
        diagnostic.message = base::concatenate({"PARAM ", label, " has no effect and is ignored: ", parameter.reason,
                                                "; remove the parameter, nothing else to do"});
        ignored.push_back(std::move(diagnostic));
    }
}

} // namespace

input::SupportCatalog staticSupportCatalog(const elements::ElementRegistry& registry)
{
    input::SupportCatalog catalog = input::SupportCatalog::current();
    registry.addSupportTo(catalog);
    constexpr std::array<const char*, 5> CONSTRAINT_CARDS{"SinglePointConstr", "SinglePointConstrList",
                                                          "EnforcedMotionConstr",
                                                          input::PERMANENT_CONSTRAINT_CARD.data(), "MultiPointConstr"};
    // The temperature cards of TEMPERATURE(LOAD) and (INITIAL) and the element deformations of DEFORM
    // (TemperatureField; the element families check what they can take, LoadVectorBuilder the elements a DEFORM names).
    // The inertial loads (InertialLoads; AccelFieldLoad, AccelNodeLoad, RotationalForceLoad need inertialLoadsTable,
    // and are refused at the load assembly without it) and the supports of inertia relief (FreeBodySupport,
    // FreeBodySupportSet: dofSetsTable).
    constexpr std::array<const char*, 22> LOAD_CARDS{
        "PointForceLoad",         "PointForceLoad1",      "PointForceLoad2",         "PointMomentLoad",
        "PointMomentLoad1",       "PointMomentLoad2",     "ScalarPointLoad",         "GravityLoad",
        "AccelFieldLoad",         "AccelNodeLoad",        "RotationalForceLoad",     "PointsPressureLoad",
        "BeamDistributedLoad",    "ShellPressureLoad",    "FacePressureLoad",        "NodeTemperatureLoad",
        "DefaultTemperatureLoad", "PlateTemperatureLoad", "LineElemTemperatureLoad", "FreeBodySupport",
        "FreeBodySupportSet",     "AxialDeformationLoad"};
    for (const char* card : CONSTRAINT_CARDS)
        catalog.addCard(card);
    for (const char* card : LOAD_CARDS)
        catalog.addCard(card);
    // The rigid elements are element batches of the snapshot without a family: RigidElimination reads them from
    // rigidElementsTable and refuses what it cannot eliminate.
    constexpr std::array<const char*, 5> RIGID_CARDS{"RigidBodyMulti", "RigidBodyStar", "RigidInterpolation",
                                                     "RigidBar", "RigidRod"};
    for (const char* card : RIGID_CARDS)
        catalog.addCard(card);
    // Source cards consumed by Reader queries or by the solver's auxiliary tables. Keep this list explicit:
    // every other source card must appear in the support report even if no query exported its fields.
    constexpr const char* INPUT_CARDS[]{"Node",
                                        "NodeDefaults",
                                        "ScalarPoint",
                                        "ExtraPoint",
                                        "ShellNormal",
                                        "RectFrame1",
                                        "RectFrame2",
                                        "RectFrame3",
                                        "CylindricalFrame1",
                                        "CylindricalFrame2",
                                        "SphericalFrame1",
                                        "SphericalFrame2",
                                        "SinglePointConstrUnion",
                                        "MultiPointConstrUnion",
                                        "LoadCombination",
                                        "Parameter",
                                        "ModelParams",
                                        "NonStructMass",
                                        "NonStructMass1",
                                        "NonStructMassLumped",
                                        "NonStructMassLumped1",
                                        "NonStructMassUnion",
                                        "Bar2Defaults",
                                        "Bar2Stations",
                                        "SurfaceEdge",
                                        "SurfaceFacet",
                                        "SurfaceLine",
                                        "Beam2Defaults",
                                        "IdListSet1",
                                        "TypedListSet3",
                                        "PropertyListSet4",
                                        "ContactTable",
                                        "ContactTable1",
                                        "ContactPair",
                                        "ContactSet",
                                        "ContactSetUnion",
                                        "ContactBody",
                                        "ContactBody1",
                                        "ContactElemSurface",
                                        "ContactFaceRegion",
                                        "ContactMaterialRegion",
                                        "ContactNodeRegion",
                                        "ContactPropertyRegion",
                                        "ContactSlideline",
                                        "SlidelineSegments",
                                        "ContactPairGeomParams",
                                        "ContactPairPhysicalParams",
                                        "ContactParams"};
    for (const char* card : INPUT_CARDS)
        catalog.addCard(card);
    return catalog;
}

bool isIgnoredByStaticRun(std::string_view card) noexcept
{
    return std::binary_search(IGNORED_CARDS.begin(), IGNORED_CARDS.end(), card);
}

base::SupportReport checkStaticSupport(const input::ModelSnapshot& snapshot, const elements::ElementRegistry& registry)
{
    return checkSupport(snapshot, registry, AnalysisKind::Statics);
}

base::SupportReport checkSupport(const input::ModelSnapshot& snapshot, const elements::ElementRegistry& registry,
                                 AnalysisKind analysis, bool usesAeroTransfer)
{
    input::SupportCatalog catalog = staticSupportCatalog(registry);
    if (usesAeroTransfer || analysis == AnalysisKind::StaticAeroelastic || analysis == AnalysisKind::TrimPreloadedBuckling)
    {
        // These source cards are consumed by the aerodynamic tables. Their geometric and field restrictions are
        // checked by the aero module before factorisation, just as structural element fields are checked there.
        constexpr const char* AERO_CARDS[]{
            "AeroStaticParams", "AeroLiftingPanel1", "AeroLiftingPanelProp1", "AeroFactorList", "AeroBoxList",
            "AeroSurfaceSpline1", "AeroBeamSpline2", "AeroSurfaceSpline4", "AeroBeamSpline5", "AeroFiniteBeamSpline7",
            "AeroSplineEquation3", "AeroRigidSpline", "AeroBody2", "AeroBodyProp2",
            "AeroControlSurface", "AeroRigidTrimVariable", "AeroController", "AeroTrim", "AeroTrim2", "AeroTrimLink",
            "AeroDivergence", "AeroControlSchedule", "AeroDownwash", "AeroPressureVector", "AeroForceVector",
            "AeroControlVector",
            // The direct matrix input: aero::TrimCorrections reads the matrices of its names and refuses, naming
            // them, the forms it does not take; a matrix of another name is read only when a user vector names it.
            "DirectMatrix", "DirectMatrixAeroJ", "DirectMatrixAeroJInterference", "DirectMatrixAeroK",
            // The monitor points and their components: O_o_Model's aeroMonitorPointsTable gives them resolved
            // (output::monitorDefinitionsOf).
            "MonitorIntegratedLoad1", "MonitorNodeForceSum3", "AeroComponent", "AeroComponentUnion"};
        for (const auto* card : AERO_CARDS)
            catalog.addCard(card);
    }
    // The method cards the analysis reads (LanczosEigenMethod, RealEigenMethod, BucklingEigenMethod: METHOD selects
    // RealEigenMethod or LanczosEigenMethod in SOL 103, BucklingEigenMethod or LanczosEigenMethod in SOL 105).
    if (analysis == AnalysisKind::Modes)
    {
        catalog.addCard("LanczosEigenMethod");
        catalog.addCard("RealEigenMethod");
    }
    else if (analysis == AnalysisKind::Buckling || analysis == AnalysisKind::TrimPreloadedBuckling)
    {
        catalog.addCard("LanczosEigenMethod");
        catalog.addCard("BucklingEigenMethod");
    }
    const char* analysisName = analysis == AnalysisKind::TrimPreloadedBuckling ? "a trim-preloaded buckling analysis"
                               : analysis == AnalysisKind::Statics             ? "a linear static analysis"
                               : analysis == AnalysisKind::Modes               ? "a real eigenvalue analysis (SOL 103)"
                               : analysis == AnalysisKind::Buckling            ? "a linear buckling analysis (SOL 105)"
                                                                    : "a static aeroelastic analysis (SOL 144)";
    base::SupportReport report = catalog.check(snapshot);
    std::vector<base::Diagnostic> refusals;
    for (base::Diagnostic& diagnostic : report.refusals)
    {
        // The diagnostics of the catalog name the card by its deck keyword (LanczosEigenMethod): the list is of neutral
        // names.
        constexpr std::string_view DESIGN_DECLARATIONS[]{
            "DesignVar",           "DesignVarLink",        "DesignDiscreteValues", "DesignPropRelation1",
            "DesignPropRelation2", "DesignMatRelation1",   "DesignMatRelation2",   "DesignElemRelation1",
            "DesignElemRelation2", "DesignLoadRelation1",  "DesignResp1",          "DesignResp2",
            "DesignResp3",         "DesignConstr",         "DesignConstrUnion",    "DesignConstrScreen",
            "DesignConstants",     "DesignFieldConstants", "DesignEquation",       "DesignNodeMove",
            "DesignShapeBasis",    "DesignOptimParams"};
        const bool designDeclaration = std::find(std::begin(DESIGN_DECLARATIONS), std::end(DESIGN_DECLARATIONS),
                                                 diagnostic.card) != std::end(DESIGN_DECLARATIONS);
        // An output of a static aeroelastic analysis that this version does not compute: the analysis runs, and the
        // warning says what is missing (the displacement of a monitor point, the strip coefficients of a panel, the
        // inertia of the structure of a control surface in its hinge moment).
        constexpr std::string_view UNCOMPUTED_AERO_OUTPUTS[]{"MonitorDisplacement", "MonitorChordNormalCoeffs",
                                                             "AeroControlSurfaceNodes"};
        const bool isAeroelastic =
            analysis == AnalysisKind::StaticAeroelastic || analysis == AnalysisKind::TrimPreloadedBuckling;
        if (diagnostic.code == "unsupported-card" && isAeroelastic &&
            std::find(std::begin(UNCOMPUTED_AERO_OUTPUTS), std::end(UNCOMPUTED_AERO_OUTPUTS), diagnostic.card) !=
                std::end(UNCOMPUTED_AERO_OUTPUTS))
        {
            diagnostic.severity = base::Severity::Warning;
            diagnostic.code = "output-not-computed";
            diagnostic.message = base::concatenate(
                {"the output the card ", diagnostic.card,
                 " asks for is not computed by this version; the analysis runs without it"});
            report.ignored.push_back(std::move(diagnostic));
            continue;
        }
        if (diagnostic.code != "unsupported-card" || (!isIgnoredByStaticRun(diagnostic.card) && !designDeclaration))
        {
            refusals.push_back(std::move(diagnostic));
            continue;
        }
        diagnostic.severity = base::Severity::Warning;
        diagnostic.code = "ignored-card";
        diagnostic.message =
            designDeclaration
                ? base::concatenate({"the declaration ", diagnostic.card,
                                     " does not enter this analysis directly; design declarations are processed by the "
                                     "optimization API"})
                : base::concatenate(
                      {"the card ", diagnostic.card, " has no effect on ", analysisName,
                       " and is ignored, like all the Bulk Data this analysis does not read (damping, "
                       "dynamic or thermal-only data, plot elements, eigenvalue methods); nothing to do"});
        report.ignored.push_back(std::move(diagnostic));
    }
    // The element formulations the model chose that the registry could not follow (a name a card does not have).
    for (const base::Diagnostic& problem : registry.selectionProblems())
        refusals.push_back(problem);
    // A convention of the laminates' transverse shear that is not one of its names: said once here, before every
    // laminated element refuses it.
    if (std::optional<std::string> problem = elements::laminateShearParameterProblem(snapshot))
    {
        base::Diagnostic diagnostic;
        diagnostic.code = "invalid-parameter";
        diagnostic.field = std::string(elements::LAMINATE_SHEAR_PARAMETER);
        diagnostic.message = std::move(*problem);
        refusals.push_back(std::move(diagnostic));
    }
    report.refusals = std::move(refusals);
    if (snapshot.hasTable(input::TableRole::Subcases))
    {
        const auto& table = snapshot.subcases().reader();
        if (table.hasColumn("analysis"))
        {
            const auto kinds = table.dictionaryTexts("analysis", base::NullPolicy::Allow);
            constexpr std::string_view LINEAR_ANALYSES[]{"Statics",        "LinearStatics",       "Modes",
                                                         "NormalModes",    "RealEigen",           "Buckling",
                                                         "LinearBuckling", "StaticAeroelasticity"};
            for (std::int64_t row = 0; row < table.rowCount(); ++row)
            {
                if (!table.validity("analysis").isValid(row) || kinds[row].empty() ||
                    std::find(std::begin(LINEAR_ANALYSES), std::end(LINEAR_ANALYSES), kinds[row]) !=
                        std::end(LINEAR_ANALYSES))
                    continue;
                base::Diagnostic diagnostic;
                diagnostic.code = "unsupported-analysis";
                diagnostic.card = "SubcaseStart";
                diagnostic.field = "analysis";
                diagnostic.id = snapshot.subcases().ids()[static_cast<std::size_t>(row)];
                diagnostic.message = base::concatenate(
                    {"AnalysisKind ", kinds[row],
                     " requires an analysis that is not implemented; it cannot be replaced by a linear calculation"});
                report.refusals.push_back(std::move(diagnostic));
            }
        }
        // Effective selections, including inherited global commands. Their presence must not silently turn a
        // nonlinear, transient or material-temperature calculation into a linear elastic one.
        constexpr const char* UNSUPPORTED_SELECTIONS[]{"nonlinearStaticParamsSelection", "dynamicLoadSelection", "freq",
                                                       "timeStepSelection", "temperatureMaterial"};
        for (const char* column : UNSUPPORTED_SELECTIONS)
        {
            if (!table.hasColumn(column))
                continue;
            const auto valid = table.validity(column);
            for (std::int64_t row = 0; row < table.rowCount(); ++row)
            {
                if (!valid.isValid(row))
                    continue;
                base::Diagnostic diagnostic;
                diagnostic.code = "unsupported-selection";
                diagnostic.card = "SubcaseStart";
                diagnostic.id = snapshot.subcases().ids()[static_cast<std::size_t>(row)];
                diagnostic.field = column;
                diagnostic.message =
                    base::concatenate({"the selection ", column, " is not supported by ", analysisName,
                                       "; remove it or use an analysis implementing the requested behavior"});
                report.refusals.push_back(std::move(diagnostic));
            }
        }
        // The static, eigenvalue and buckling analyses add the selected non-structural mass sets to their mass
        // (NonStructuralMassShares); the trim analysis forms its mass without them.
        if (analysis == AnalysisKind::StaticAeroelastic && table.hasColumn("nonStructMass"))
        {
            for (std::int64_t row = 0; row < table.rowCount(); ++row)
            {
                if (!table.validity("nonStructMass").isValid(row))
                    continue;
                base::Diagnostic diagnostic;
                diagnostic.code = "unsupported-selection";
                diagnostic.card = "SubcaseStart";
                diagnostic.field = "nonStructMass";
                diagnostic.id = snapshot.subcases().ids()[static_cast<std::size_t>(row)];
                diagnostic.message =
                    "selected non-structural mass sets are implemented for the static, real eigenvalue and buckling "
                    "analyses, not for a static aeroelastic analysis (SOL 144); remove NonStructMassSelection, or "
                    "give the mass in the properties of the elements";
                report.refusals.push_back(std::move(diagnostic));
            }
        }
    }
    reportIgnoredParameters(snapshot, report.ignored);
    return report;
}

} // namespace oos::solutions
