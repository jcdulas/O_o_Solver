#include "oos/solutions/common/RunCatalog.hpp"

#include "oos/aero/trim/RedundantTrimRule.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/elements/bars_beams/BarTorsionalInertia.hpp"
#include "oos/elements/fasteners/PiercingInterpolation.hpp"
#include "oos/elements/shells/Laminate.hpp"
#include "oos/elements/shells/ShellDirectors.hpp"
#include "oos/input/contract/TableRole.hpp"
#include "oos/input/tables/ConstraintTable.hpp"
#include "oos/input/tables/ParamTable.hpp"
#include "oos/solutions/common/GlueLayerScope.hpp"
#include "oos/solutions/common/MaterialTemperatures.hpp"
#include "oos/solutions/sol101/EigenPreloads.hpp"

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
//
// The tables of one variable (TableDynamic to 5, TableMaterial to 4) are definitions: they act through the cards
// that name them, the dynamic loads, the frequency-dependent properties and the temperature-dependent materials,
// which a linear analysis ignores or refuses card by card. The fields of the cards it reads that may name one are read
// or refused where they are read (the position limits of a control surface, aero::TrimVariables; the bounds of a
// DesignConstr, a DesignConstants constant).
constexpr std::array<std::string_view, 34> IGNORED_CARDS{"AeroLabelList",
                                                         "BucklingEigenMethod",
                                                         "BushingPropFreq",
                                                         "ComplexEigenMethod",
                                                         "ComplexEigenPoles",
                                                         "DamperDof",
                                                         "DamperDofInline",
                                                         "DamperProp",
                                                         "DamperPropFreq",
                                                         "DamperScalar",
                                                         "DamperScalarInline",
                                                         "HeatAnisoMat",
                                                         "HeatCapacity2",
                                                         "HeatCapacityProp",
                                                         "HeatIsoMat",
                                                         "LanczosEigenMethod",
                                                         "PlotLine2",
                                                         "PlotQuad4",
                                                         "PlotTria3",
                                                         "RealEigenMethod",
                                                         "ResultFileParams",
                                                         "SpringPropFreq",
                                                         "TableDynamic",
                                                         "TableDynamicPolynomial",
                                                         "TableDynamicScaled",
                                                         "TableDynamicShifted",
                                                         "TableDynamicTwoVariables",
                                                         "TableMaterial",
                                                         "TableMaterialPolynomial",
                                                         "TableMaterialScaled",
                                                         "TableMaterialShifted",
                                                         "TableModalDamping",
                                                         "ViscousDamper2",
                                                         "ViscousDamperProp"};
static_assert(std::is_sorted(IGNORED_CARDS.begin(), IGNORED_CARDS.end()));

constexpr std::string_view DYNAMIC_TABLE_PREFIX = "TableDynamic";
constexpr std::string_view MATERIAL_TABLE_PREFIX = "TableMaterial";
constexpr std::string_view CONTROL_SURFACE_CARD = "AeroControlSurface";
constexpr std::string_view LIMIT_TABLE_CARD = "TableDynamic"; // the form of the tables of position limits read

bool isTableOfOneVariable(std::string_view card) noexcept
{
    return card.starts_with(DYNAMIC_TABLE_PREFIX) || card.starts_with(MATERIAL_TABLE_PREFIX);
}

// True when the model holds cards of this type (the source cards of the snapshot).
bool holdsCard(const input::ModelSnapshot& snapshot, std::string_view card)
{
    const auto& sources = snapshot.sourceCards();
    return std::any_of(sources.begin(), sources.end(),
                       [&](const input::SourceCard& source) { return source.card == card && source.count > 0; });
}

// A dynamic table may give the deflection limits of a control surface against the dynamic pressure (TQLLIM, TQULIM).
// The table of the control surfaces names them (data contract 77) and the trim reads them, TableDynamic alone
// (aero::TrimVariables). Of an earlier contract that table has no limit for such a surface, as for one with blank
// limits, so the trim cannot tell them apart: there the dynamic tables are refused, not ignored, with control surfaces
// in the model.
bool namesLimitTables(const input::ModelSnapshot& snapshot)
{
    if (!snapshot.hasTable(input::TableRole::ControlSurfaces))
        return false;
    const base::ContractReader& table = snapshot.aeroTable(input::TableRole::ControlSurfaces);
    return table.hasColumn("positionLowerTableId") && table.hasColumn("positionUpperTableId");
}

bool isTableOfControlSurfaceLimits(const input::ModelSnapshot& snapshot, std::string_view card, bool readsAeroCards)
{
    return readsAeroCards && card.starts_with(DYNAMIC_TABLE_PREFIX) && holdsCard(snapshot, CONTROL_SURFACE_CARD) &&
           !namesLimitTables(snapshot);
}

// Whether a TableDynamic of the model is a table of a position limit the trim reads: it is then no ignored card.
bool isReadLimitTable(const input::ModelSnapshot& snapshot, std::string_view card, bool readsAeroCards)
{
    if (!readsAeroCards || card != LIMIT_TABLE_CARD || !namesLimitTables(snapshot))
        return false;
    const base::ContractReader& table = snapshot.aeroTable(input::TableRole::ControlSurfaces);
    for (const char* column : {"positionLowerTableId", "positionUpperTableId"})
    {
        const base::ValidityView valid = table.validity(column);
        for (std::int64_t row = 0; row < table.rowCount(); ++row)
            if (valid.isValid(row))
                return true;
    }
    return false;
}

// A PARAM the input format defines but that changes nothing in this version (by its neutral name), with the reason
// given to the user.
struct IgnoredParameter
{
    std::string_view name;
    std::string_view reason;
};

// Those that would change the results of a linear analysis: each is a warning of its own.
constexpr std::array<IgnoredParameter, 9> IGNORED_PARAMETERS{{
    {"StiffnessScale1", "the stiffness is not scaled"},
    {"MassScale1", "the mass is not scaled (WeightToMass is)"},
    {"LoadScale1", "the loads are not scaled"},
    {"LargeDisplacements", "the analysis is linear"},
    {"CompositeMatTemperature", "the plies of a laminate take the constants of their cards"},
    {"ExpansionFactorParam", "the expansion coefficients are not scaled"},
    {"MidNodeAdjust", "the mid-side grid points stay where the model has them"},
    {"RigidInterpolation", "a RigidInterpolation element takes the weights of its card"},
    {"InertiaReliefMethod", "InertiaRelief alone chooses the inertia relief"},
}};

// Every parameter an analysis of the solver reads, by its neutral name. A name missing here is told to the user as not
// read (reportUnreadParameters): add the name of a parameter with the code that reads it.
constexpr std::array<std::string_view, 31> READ_PARAMETERS{
    "AccelUnitsFactor", "AutoSingularityConstr", "Bar2TorsionalInertia", "CoupledMass", "DofSetPrint",
    "ElementFormulation", "FastenerAuxiliaryPoints", "FastenerSheetRotation", "FollowerStiffness",
    "GeometryDeclarations", "GlueMethod", "InertiaRelief", "LaminateTransverseShear", "MaxDiagonalRatio",
    "MixedHybridDegree", "MixedHybridDegreeAdaptation", "NoCompositeStress", "PivotZeroThreshold", "PrintSingularities",
    "ShellDrillingRule", "ShellDrillingStiffness", "ShellNormalAngle", "ShellTemperatureField", "SingularityBailOut",
    "StrengthRatioCompositeStress", "TrimRedundantRule", "WeightReferenceNode", "WeightToMass",
    // The requests of result files, which the programs that write them read.
    "PostprocessorVersion", "PostprocessorPlus", "GeometryUnit"};
static_assert(std::is_sorted(READ_PARAMETERS.begin(), READ_PARAMETERS.end() - 3));
// The parameter that chooses the formulation of one card: <card>Formulation.
constexpr std::string_view FORMULATION_SUFFIX = "Formulation";
// The names of the unread parameters a message lists.
constexpr std::size_t MAX_LISTED_PARAMETERS = 20;

// One information that names the parameters of the cards `card` no analysis reads.
void reportUnread(const std::vector<std::string>& unread, const char* card, std::vector<base::Diagnostic>& ignored)
{
    if (unread.empty())
        return;
    std::string list;
    for (std::size_t k = 0; k < unread.size() && k < MAX_LISTED_PARAMETERS; ++k)
        list.append(k == 0 ? "" : ", ").append(unread[k]);
    if (unread.size() > MAX_LISTED_PARAMETERS)
        list.append(", ...");
    base::Diagnostic diagnostic;
    diagnostic.severity = base::Severity::Information;
    diagnostic.code = "parameter-not-read";
    diagnostic.card = card;
    diagnostic.message = base::concatenate({"no analysis reads these parameters of the model, which change nothing (",
                                            std::to_string(unread.size()), "): ", list,
                                            "; check that the results do not count on one of them"});
    ignored.push_back(std::move(diagnostic));
}

// The parameters of the ModelParams cards the solver does not read (it reads OffsetDefinition alone).
void reportUnreadModelParameters(const input::ModelSnapshot& snapshot, std::vector<base::Diagnostic>& ignored)
{
    constexpr std::string_view READ_NAME = "OffsetDefinition";
    std::vector<std::string> unread; // bounded by the parameters of the model
    for (const std::string& name : snapshot.modelParameterNames())
        if (name != READ_NAME && std::find(unread.begin(), unread.end(), name) == unread.end())
            unread.push_back(name);
    reportUnread(unread, "ModelParams", ignored);
}

// The parameters of the Parameter cards no analysis reads: most ask for tables or for the steps of other analyses, but
// one the user counts on must not be dropped without a word.
void reportUnreadParameters(const base::DictionaryView& names, std::vector<base::Diagnostic>& ignored)
{
    std::vector<std::string> unread; // bounded by the parameters of the model
    for (std::int64_t row = 0; row < names.size(); ++row)
    {
        const std::string_view name = names[row];
        const bool isRead = std::find(READ_PARAMETERS.begin(), READ_PARAMETERS.end(), name) != READ_PARAMETERS.end() ||
                            std::any_of(IGNORED_PARAMETERS.begin(), IGNORED_PARAMETERS.end(),
                                        [name](const IgnoredParameter& parameter) { return parameter.name == name; }) ||
                            name.ends_with(FORMULATION_SUFFIX);
        if (!isRead && std::find(unread.begin(), unread.end(), name) == unread.end())
            unread.emplace_back(name);
    }
    reportUnread(unread, "Parameter", ignored);
}

// A selection of subcasesTable that only some analyses read.
struct AnalysisSelection
{
    const char* column;
    std::string_view command;
    std::string_view readers;
    bool (*isRead)(AnalysisKind);
};

constexpr bool isBucklingAnalysis(AnalysisKind analysis) noexcept
{
    return analysis == AnalysisKind::Buckling || analysis == AnalysisKind::TrimPreloadedBuckling;
}

constexpr std::array<AnalysisSelection, 5> ANALYSIS_SELECTIONS{{
    {"staticSubcaseSelection", "StaticSubcaseSelection", "normal modes and buckling",
     [](AnalysisKind analysis) { return analysis == AnalysisKind::Modes || isBucklingAnalysis(analysis); }},
    {"preloadSubcaseSelection", "StaticSubcaseSelection (Preload)", "normal modes and buckling",
     [](AnalysisKind analysis) { return analysis == AnalysisKind::Modes || isBucklingAnalysis(analysis); }},
    {"divergenceSelection", "DivergenceSelection", "the static aeroelastic analysis",
     [](AnalysisKind analysis) { return analysis == AnalysisKind::StaticAeroelastic; }},
    {"controlScheduleSelection", "ControlScheduleSelection", "the static aeroelastic analysis",
     [](AnalysisKind analysis) { return analysis == AnalysisKind::StaticAeroelastic; }},
    {"complexMethod", "ComplexEigenMethodSelection", "the static aeroelastic analysis",
     [](AnalysisKind analysis) { return analysis == AnalysisKind::StaticAeroelastic; }},
}};

// One information per selection of the subcases that this analysis does not read.
void reportUnreadSelections(const base::ContractReader& subcases, AnalysisKind analysis, const char* analysisName,
                            std::vector<base::Diagnostic>& ignored)
{
    for (const AnalysisSelection& selection : ANALYSIS_SELECTIONS)
    {
        if (selection.isRead(analysis) || !subcases.hasColumn(selection.column))
            continue;
        const base::ValidityView valid = subcases.validity(selection.column);
        bool isGiven = false;
        for (std::int64_t row = 0; row < subcases.rowCount() && !isGiven; ++row)
            isGiven = valid.isValid(row);
        if (!isGiven)
            continue;
        base::Diagnostic diagnostic;
        diagnostic.severity = base::Severity::Information;
        diagnostic.code = "selection-not-read";
        diagnostic.card = "SubcaseStart";
        diagnostic.field = selection.column;
        diagnostic.message = base::concatenate({"the selection ", selection.command, " changes nothing in ",
                                                analysisName, ": only ", selection.readers, " read it"});
        ignored.push_back(std::move(diagnostic));
    }
}

// One warning per ignored PARAM the model gives, in the Bulk Data or in any Case Control section.
void reportIgnoredParameters(const input::ModelSnapshot& snapshot, std::vector<base::Diagnostic>& ignored)
{
    if (!snapshot.hasTable(input::TableRole::Params))
        return;
    const base::DictionaryView names = snapshot.params().reader().dictionaryTexts("name");
    reportUnreadParameters(names, ignored);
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
        "PointForceLoad",           "PointForceLoadAlongLine", "PointForceLoadNormal",    "PointMomentLoad",
        "PointMomentLoadAlongLine", "PointMomentLoadNormal",   "ScalarPointLoad",         "GravityLoad",
        "AccelFieldLoad",           "AccelNodeLoad",           "RotationalForceLoad",     "PointsPressureLoad",
        "BeamDistributedLoad",      "ShellPressureLoad",       "FacePressureLoad",        "NodeTemperatureLoad",
        "DefaultTemperatureLoad",   "PlateTemperatureLoad",    "LineElemTemperatureLoad", "FreeBodySupport",
        "FreeBodySupportSet",       "AxialDeformationLoad"};
    for (const char* card : CONSTRAINT_CARDS)
        catalog.addCard(card);
    for (const char* card : LOAD_CARDS)
        catalog.addCard(card);
    // AxisymTractionLoad comes as rows of the pressure table from data contract 80: checkSupport adds it.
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
                                        "RectFrameByNodes",
                                        "RectFrameByPoints",
                                        "RectFrameMoving",
                                        "CylindricalFrameByNodes",
                                        "CylindricalFrameByPoints",
                                        "SphericalFrameByNodes",
                                        "SphericalFrameByPoints",
                                        "SinglePointConstrUnion",
                                        "MultiPointConstrUnion",
                                        "LoadCombination",
                                        "Parameter",
                                        "ModelParams",
                                        "NonStructMass",
                                        "NonStructMassList",
                                        "NonStructMassLumped",
                                        "NonStructMassLumpedList",
                                        "NonStructMassUnion",
                                        "Bar2Defaults",
                                        "Bar2Stations",
                                        "SurfaceEdge",
                                        "SurfaceFacet",
                                        "SurfaceLine",
                                        "Beam2Defaults",
                                        "IdList",
                                        "TypedIdList",
                                        "PropertyIdList",
                                        "ContactTable",
                                        "ContactPairList",
                                        "ContactPair",
                                        "ContactSet",
                                        "ContactSetUnion",
                                        "ContactBody",
                                        "ContactBodyWithParams",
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
                                 AnalysisKind analysis, bool usesAeroTransfer, bool evaluatesMaterialTemperatures)
{
    input::SupportCatalog catalog = staticSupportCatalog(registry);
    // The temperature-dependent materials, which the run evaluates at the temperature of its subcases, and their
    // tables when the model has such materials (with none, a table acts through no card: it is ignored, said).
    const bool takesMaterialTemperatures = evaluatesMaterialTemperatures || snapshot.hasMaterialsAtTemperature();
    if (takesMaterialTemperatures)
    {
        catalog.addCard(std::string(MATERIAL_TEMPERATURE_CARD));
        if (holdsCard(snapshot, MATERIAL_TEMPERATURE_CARD))
        {
            for (const std::string_view card : MATERIAL_TABLE_CARDS)
                catalog.addCard(std::string(card));
        }
    }
    // The tractions on the sides of axisymmetric elements, when the pressure table has them (its tractionAngle column).
    if (snapshot.hasTable(input::TableRole::Loads) && snapshot.loads().pressures().hasColumn("tractionAngle"))
        catalog.addCard("AxisymTractionLoad");
    const bool readsAeroCards = usesAeroTransfer || analysis == AnalysisKind::StaticAeroelastic ||
                                analysis == AnalysisKind::TrimPreloadedBuckling;
    if (readsAeroCards)
    {
        // These source cards are consumed by the aerodynamic tables. Their geometric and field restrictions are
        // checked by the aero module before factorisation, just as structural element fields are checked there.
        constexpr const char* AERO_CARDS[]{
            "AeroStaticParams", "AeroLiftingPanel", "AeroLiftingPanelProp", "AeroFactorList", "AeroBoxList",
            "AeroSurfaceSpline", "AeroBeamSpline", "AeroSurfaceSplineBoxList", "AeroBeamSplineBoxList",
            "AeroFiniteBeamSpline", "AeroSplineEquation", "AeroRigidSpline", "AeroBody", "AeroBodyProp",
            "AeroControlSurface", "AeroRigidTrimVariable", "AeroController", "AeroTrim", "AeroTrim2", "AeroTrimLink",
            "AeroDivergence", "AeroControlSchedule", "AeroDownwash", "AeroPressureVector", "AeroForceVector",
            "AeroControlVector",
            // The direct matrix input: aero::TrimCorrections reads the matrices of its names and refuses, naming
            // them, the forms it does not take; a matrix of another name is read only when a user vector names it.
            "DirectMatrix", "DirectMatrixAeroJ", "DirectMatrixAeroJInterference", "DirectMatrixAeroK",
            // The monitor points and their components: O_o_Model's aeroMonitorPointsTable gives them resolved
            // (output::monitorDefinitionsOf), and its controlSurfacesTable the structure of each control surface.
            "MonitorIntegratedLoad", "MonitorNodeForceSum", "MonitorDisplacement", "MonitorChordNormalCoeffs",
            "AeroComponent", "AeroComponentUnion", "AeroControlSurfaceNodes",
            // The method of complex eigenvalues a divergence analysis selects: its number of roots wanted.
            "ComplexEigenMethod"};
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
                               : analysis == AnalysisKind::Buckling ? "a linear buckling analysis (SOL 105)"
                                                                    : "a static aeroelastic analysis (SOL 144)";
    base::SupportReport report = catalog.check(snapshot);
    std::vector<base::Diagnostic> refusals;
    for (base::Diagnostic& diagnostic : report.refusals)
    {
        // The diagnostics of the catalog name the card by its deck keyword (LanczosEigenMethod): the list is of neutral
        // names.
        constexpr std::string_view DESIGN_DECLARATIONS[]{"DesignVar",
                                                         "DesignVarLink",
                                                         "DesignDiscreteValues",
                                                         "DesignPropRelationLinear",
                                                         "DesignPropRelationEquation",
                                                         "DesignMatRelationLinear",
                                                         "DesignMatRelationEquation",
                                                         "DesignElemRelationLinear",
                                                         "DesignElemRelationEquation",
                                                         "DesignLoadRelationLinear",
                                                         "DesignRespStructural",
                                                         "DesignRespCombined",
                                                         "DesignRespUserRoutine",
                                                         "DesignConstr",
                                                         "DesignConstrUnion",
                                                         "DesignConstrScreen",
                                                         "DesignConstants",
                                                         "DesignFieldConstants",
                                                         "DesignEquation",
                                                         "DesignNodeMove",
                                                         "DesignShapeBasis",
                                                         "DesignOptimParams",
                                                         "ModeTracking"};
        const bool designDeclaration = std::find(std::begin(DESIGN_DECLARATIONS), std::end(DESIGN_DECLARATIONS),
                                                 diagnostic.card) != std::end(DESIGN_DECLARATIONS);
        if (diagnostic.code != "unsupported-card" || (!isIgnoredByStaticRun(diagnostic.card) && !designDeclaration))
        {
            refusals.push_back(std::move(diagnostic));
            continue;
        }
        if (isReadLimitTable(snapshot, diagnostic.card, readsAeroCards))
            continue;
        if (isTableOfControlSurfaceLimits(snapshot, diagnostic.card, readsAeroCards))
        {
            diagnostic.message =
                base::concatenate({"the table ", diagnostic.card, " may give the deflection limits of an ",
                                   CONTROL_SURFACE_CARD, " against the dynamic pressure, which ", analysisName,
                                   " does not follow; give the limits as values and remove the tables"});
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
            : isTableOfOneVariable(diagnostic.card)
                ? base::concatenate(
                      {"the table ", diagnostic.card, " has no effect on ", analysisName,
                       " and is ignored: a table acts through the cards that name it (dynamic loads, "
                       "frequency-dependent properties, temperature-dependent materials), which this analysis does not "
                       "read; nothing to do"})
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
    // The same for where the shells of four and three nodes read their drilling term.
    if (std::optional<std::string> problem = elements::drillingRuleParameterProblem(snapshot))
    {
        base::Diagnostic diagnostic;
        diagnostic.code = "invalid-parameter";
        diagnostic.field = std::string(elements::SHELL_DRILLING_RULE_PARAMETER);
        diagnostic.message = std::move(*problem);
        refusals.push_back(std::move(diagnostic));
    }
    // The same for the temperature change these shells take for their thermal loads.
    if (std::optional<std::string> problem = elements::temperatureFieldParameterProblem(snapshot))
    {
        base::Diagnostic diagnostic;
        diagnostic.code = "invalid-parameter";
        diagnostic.field = std::string(elements::SHELL_TEMPERATURE_FIELD_PARAMETER);
        diagnostic.message = std::move(*problem);
        refusals.push_back(std::move(diagnostic));
    }
    // The same for how a trim with redundant control surfaces chooses their deflections.
    if (std::optional<std::string> problem = aero::redundantTrimRuleProblem(snapshot))
    {
        base::Diagnostic diagnostic;
        diagnostic.code = "invalid-parameter";
        diagnostic.field = std::string(aero::REDUNDANT_TRIM_RULE_PARAMETER);
        diagnostic.message = std::move(*problem);
        refusals.push_back(std::move(diagnostic));
    }
    // The same for where a fastener reads the rotation of the shell it pierces.
    if (std::optional<std::string> problem = elements::sheetRotationParameterProblem(snapshot))
    {
        base::Diagnostic diagnostic;
        diagnostic.code = "invalid-parameter";
        diagnostic.field = std::string(input::SHEET_ROTATION_PARAMETER);
        diagnostic.message = std::move(*problem);
        refusals.push_back(std::move(diagnostic));
    }
    // The same for how the glued contact is made.
    if (std::optional<std::string> problem = glueMethodProblem(snapshot))
    {
        base::Diagnostic diagnostic;
        diagnostic.code = "invalid-parameter";
        diagnostic.field = std::string(input::GLUE_METHOD_PARAMETER);
        diagnostic.message = std::move(*problem);
        refusals.push_back(std::move(diagnostic));
    }
    // The same for the torsional inertia of the Bar2.
    if (std::optional<std::string> problem = elements::barTorsionalInertiaProblem(snapshot))
    {
        base::Diagnostic diagnostic;
        diagnostic.code = "invalid-parameter";
        diagnostic.field = std::string(elements::BAR_TORSIONAL_INERTIA_PARAMETER);
        diagnostic.message = std::move(*problem);
        refusals.push_back(std::move(diagnostic));
    }
    // The same for the pressures that follow their surface.
    if (std::optional<std::string> problem = followerStiffnessProblem(snapshot))
    {
        base::Diagnostic diagnostic;
        diagnostic.code = "invalid-parameter";
        diagnostic.field = std::string(FOLLOWER_STIFFNESS_PARAMETER);
        diagnostic.message = std::move(*problem);
        refusals.push_back(std::move(diagnostic));
    }
    report.refusals = std::move(refusals);
    if (snapshot.hasTable(input::TableRole::Subcases))
    {
        const auto& table = snapshot.subcases().reader();
        reportUnreadSelections(table, analysis, analysisName, report.ignored);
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
            if (!table.hasColumn(column) ||
                (takesMaterialTemperatures && std::string_view(column) == "temperatureMaterial"))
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
    reportUnreadModelParameters(snapshot, report.ignored);
    return report;
}

} // namespace oos::solutions
