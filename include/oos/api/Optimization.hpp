#pragma once

#include "oos/api/Analyses.hpp"
#include "oos/api/Threading.hpp"
#include "oos/design/external/VectorJacobianProducts.hpp"
#include "oos/design/sensitivity/GradientStream.hpp"

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace oos::api
{

// Tables travel as owned packages between the independent reader and solver memories.
struct OptimizationInput
{
    std::map<std::string, std::vector<std::uint8_t>> tables;
    design::DesignModelParts model;
    design::ResponseParts responses;
    design::ConstraintParts constraints;
    std::map<std::string, std::shared_ptr<design::BatchCallable>> callables;
    std::function<std::vector<design::SuppliedField>(std::span<const double>)> suppliedAt;
};

struct OptimizationSettings
{
    std::uint64_t memoryBytes = 0;
    // The threads of the evaluations; AUTOMATIC_THREADS: every core of the machine (automaticThreadCount).
    std::size_t threads = AUTOMATIC_THREADS;
    std::uint64_t maximumOutputBytes = 256ULL * 1024 * 1024;
    std::size_t blockItems = design::EQUATION_BATCH_ITEMS;
    design::DesignAnalyses analyses;
    solutions::StaticOptions analysisOptions;
    bool deckOutputs = false;
    // The condensed path of the analyses of the design (none: the full path; CondensationSettings of Analyses.hpp).
    // The plan is made once, when the problem is built, on the units of the model (its components, or the automatic
    // units of `condensation.unitSet`, on which the design variables are then counted), and serves every design point:
    // - Automatic (the solver chooses the path, by the size of the model and of its factor) and Recommended keep full
    //   the units a design variable drives, so that a design point changes the interface problem only: with a cache
    //   (`condensation.cache`), every other unit is condensed at the first point and read from the cache afterwards;
    // - All and Listed condense what they say: a driven unit given to the condensed path is condensed again at each
    //   design point.
    // The gradients are those of the full path (statics: to round-off; the eigenvalue analyses reduce their units by
    // Craig-Bampton, with approximate roots). OptimizationProblem::condensation() says what the plan decided.
    CondensationSettings condensation;
};

// Suggested scale only. Optimizers receive all values and derivatives in physical units.
[[nodiscard]] inline double variableReferenceScale(const design::DesignVariable& variable) noexcept
{
    if (variable.initialValue == 0.)
        return 1.;
    return variable.initialValue < 0. ? -variable.initialValue : variable.initialValue;
}

// The rate of a normalised constraint with its response value, dg/dr: 1/GNORM for an upper bound, -1/GNORM for a
// lower one, with the normalisation the evaluation uses (design::ConstraintNormalisation). Every interface reports
// this one value beside a constraint, so that the weights a caller builds from it follow the solver's constraints.
[[nodiscard]] inline double constraintDerivativeScale(const design::ConstraintValue& constraint) noexcept
{
    return design::ConstraintNormalisation{}.derivative(constraint.side, constraint.bound);
}

struct OptimizerValues
{
    std::optional<double> objective;
    std::vector<double> constraints; // normalized, feasible at <= 0
    bool partial = false;            // at least one response item failed
    bool uncertainMode = false;
};

struct NodalCoordinateGradient
{
    std::vector<std::int32_t> nodeIds;
    std::vector<double> values; // node-major XYZ in the basic frame
    design::SensitivityReport report;
};

class OptimizationEvaluation;

// A fixed model and declarations. Rebuild it after changing the reader's model.
// Evaluations share this owner, so deleting the JavaScript problem cannot invalidate their factors or callbacks.
class OptimizationProblem : public std::enable_shared_from_this<OptimizationProblem>
{
public:
    OptimizationProblem(std::shared_ptr<const input::ModelSnapshot> snapshot, OptimizationInput input,
                        OptimizationSettings settings);
    OptimizationProblem(std::shared_ptr<const input::ModelSnapshot> snapshot, OptimizationInput input,
                        OptimizationSettings settings, std::map<std::string, base::ImportedTable> nativeTables);
    [[nodiscard]] const design::DesignProblem& problem() const noexcept { return m_problem; }
    [[nodiscard]] const OptimizationSettings& settings() const noexcept { return m_settings; }
    // What the plan of the condensed path decided (nothing when OptimizationSettings::condensation asked for none),
    // and the warnings of its planning that the analyses of the design points do not report.
    [[nodiscard]] const std::optional<CondensationSummary>& condensation() const noexcept { return m_condensation; }
    [[nodiscard]] const std::vector<base::Diagnostic>& planDiagnostics() const noexcept { return m_planDiagnostics; }
    [[nodiscard]] design::CallableRegistry callables() const;
    [[nodiscard]] std::vector<design::SuppliedField> supplied(std::span<const double> x) const;
    [[nodiscard]] std::shared_ptr<OptimizationEvaluation> evaluate(std::vector<double> x,
                                                                   const design::ModeReferences& references = {});

private:
    // Plans the condensed path of the settings and gives it to the options of every analysis.
    void planCondensation();

    OptimizationInput m_input;
    OptimizationSettings m_settings;
    std::shared_ptr<base::ThreadPool> m_pool;
    design::DesignProblem m_problem;
    std::optional<CondensationSummary> m_condensation;
    std::vector<base::Diagnostic> m_planDiagnostics;
};

// One retained point. Budget precedes the evaluation and linearisation so it outlives their reservations.
// All methods run synchronously on the calling thread; one operation per evaluation at a time.
class OptimizationEvaluation
{
public:
    OptimizationEvaluation(std::shared_ptr<OptimizationProblem> owner, std::vector<double> x,
                           const design::ModeReferences& references = {});
    [[nodiscard]] const design::DesignEvaluation& evaluation() const noexcept { return m_evaluation; }
    [[nodiscard]] OptimizerValues optimizerValues() const;
    [[nodiscard]] const std::vector<double>& x() const noexcept { return m_x; }
    [[nodiscard]] const OptimizationProblem& owner() const noexcept { return *m_owner; }
    [[nodiscard]] std::shared_ptr<OptimizationEvaluation> evaluateAt(
        std::vector<double> x, const design::ModeReferences& references = {}) const
    {
        return m_owner->evaluate(std::move(x), references);
    }
    [[nodiscard]] NodalCoordinateGradient nodalCoordinateGradient(std::int32_t responseId,
                                                                  std::span<const std::int32_t> nodes = {},
                                                                  std::size_t item = 0);
    [[nodiscard]] design::DesignGradients gradients(const design::GradientOptions& options = {});
    // The gradient rows of every evaluated response, or of `responseIds` alone (in the order of the evaluation: the
    // rows are numbered over those responses), by blocks. Throws std::invalid_argument for chosen responses where
    // streamsEveryResponse() is true.
    [[nodiscard]] design::GradientStreamReport streamGradients(design::GradientSink& sink, std::size_t block,
                                                               std::span<const std::int32_t> responseIds = {});
    // Whether a stream always holds the rows of every response: a design whose shape columns come from full analyses,
    // which correct every row.
    [[nodiscard]] bool streamsEveryResponse() const;
    [[nodiscard]] design::ProductReport jvp(std::span<const double> directions, std::size_t count, std::size_t block,
                                            design::ProductSink& sink, const design::ProductSelection& selection = {});
    [[nodiscard]] design::ProductReport vjp(const design::ProductWeights& weights, std::size_t block,
                                            design::ProductSink& sink);
    [[nodiscard]] design::ProductReport hessianVector(const design::ProductWeights& weights,
                                                      std::span<const double> directions, std::size_t count,
                                                      std::vector<double>& values);
    // Dense reduced Hessian of a weighted sum, column by column using the same second-order engine as H*v.
    [[nodiscard]] std::vector<double> hessian(const design::ProductWeights& weights);
    [[nodiscard]] design::DesignBlocks blocks(const design::ProductWeights* weights = nullptr);
    void clearLinearisation() noexcept { m_linearisation.clear(); }
    void requireOutput(std::size_t rows, std::size_t columns) const;

private:
    [[nodiscard]] design::ProductContext context(const design::CallableRegistry& callables) const;
    std::shared_ptr<OptimizationProblem> m_owner;
    std::vector<double> m_x;
    base::MemoryBudget m_budget;
    design::DesignEvaluation m_evaluation;
    design::ProductLinearisation m_linearisation;
};

} // namespace oos::api
