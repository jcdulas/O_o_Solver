#pragma once

#include "oos/assembly/assemble/ElementMatrixStore.hpp"
#include "oos/assembly/constraints/FastenerConstraints.hpp"
#include "oos/assembly/constraints/FormulationConstraints.hpp"
#include "oos/assembly/constraints/GlueConstraints.hpp"
#include "oos/assembly/constraints/MpcEquations.hpp"
#include "oos/assembly/constraints/RigidElimination.hpp"
#include "oos/assembly/constraints/SpcSet.hpp"
#include "oos/assembly/dofs/DofSets.hpp"
#include "oos/assembly/singularities/NodeDiagonalBlockSet.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/ids/EntityId.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/CancellationToken.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/linalg/ordering/NodeGraph.hpp"
#include "oos/linalg/ordering/NodeGroupList.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/linalg/sparse/OriginalMatrix.hpp"
#include "oos/linalg/sparse/SavedBlocks.hpp"
#include "oos/linalg/sparse/SparsePattern.hpp"
#include "oos/solutions/common/AnalysisModel.hpp"
#include "oos/solutions/common/AnalysisTimings.hpp"
#include "oos/solutions/common/StructureCache.hpp"

#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace oos::solutions
{

// The constraints of a subcase (Case Control SPC, MPC, the EnforcedMotionConstr of its LOAD set, and the glued contact
// of its BCONTACT).
struct ConstraintSelection
{
    base::EntityId subcase = 1; // its ID for the messages and the PARAMs of its Case Control
    std::optional<base::EntityId> spc;
    std::optional<base::EntityId> mpc;
    std::optional<base::EntityId> load;
    std::optional<base::EntityId> contact;
};

// What the static solution adds to a constraint set (the eigenvalue solutions take the defaults).
struct ConstrainedSystemOptions
{
    // The SpcSet of the selection when the caller built it already (the static solution builds those of every
    // subcase to group them): borrowed, it must outlive the system; null: built from the selection's SPC and LOAD.
    const assembly::SpcSet* spc = nullptr;
    // How an element formulation takes the supports of the set built here (assembly::withFormulationSupports).
    assembly::SupportReading supportReading = assembly::SupportReading::PointsWhenDeterminate;
    // The r set of FreeBodySupport (FreeBodySupport, FreeBodySupportSet), out of the l set.
    std::vector<base::DofIndex> supportDofs;
    // PARAM InertiaRelief = −2: the supports are chosen among the free DOFs left by the grid point singularity
    // processor (assembly::chooseAutomaticSupports on the rigid-body modes about referencePoint); supportDofs is then
    // ignored.
    bool choosesSupports = false;
    base::Vec3 referencePoint{};
    // The element stiffness matrices the connectivity pass kept (AnalysisModel::keptStiffness()), read by the assembly
    // of Kgg and released right after it when releasesKeptStiffness (the last constraint set of a run): before the
    // blocks the elimination changes are saved, so that the peak of the budget does not hold both.
    assembly::ElementMatrixStore* keptStiffness = nullptr;
    bool releasesKeptStiffness = false;
    // The external units of the analysis (solutions/sol101/ExternalUnitPath): the interior DOFs of their zones, held as
    // permanent constraints (sorted; nothing acts on them once their elements are replaced), the node groups their
    // dense K* couples (one per unit: its contour nodes), and the callable that adds their K* to Kgg once the elements
    // are assembled, before the m set is eliminated. Empty: none.
    std::span<const base::DofIndex> heldDofs;
    linalg::NodeGroupList extraCouplings;
    // The grid components no kept element of the element formulation determines (UsedElsewhere::undetermined).
    std::span<const base::DofIndex> undeterminedDofs;
    std::function<void(linalg::BlockSparseMatrix&)> addStiffness;
    // DOFs the grid point singularity processor leaves free whatever their stiffness, sorted: the generalised
    // coordinates of the superelements of a deck (the q set), whose stiffness K_qq (the eigenvalues of their
    // fixed-interface modes) may lie far below the largest diagonal term without being singular. Empty: none.
    std::span<const base::DofIndex> uncheckedDofs;
    // The structure kept between the analyses of the model: the sparse pattern taken from it when an earlier analysis
    // built it from the same node graph, else built and kept there; its bytes reserved in the system's budget while the
    // pattern is held. Null: built for this system alone. Not owned.
    StructureCache* structures = nullptr;
    // A system from the elements (ElementEigenSystem): no matrix assembled (no pattern, Kgg nor Knn: kgg(), knn(),
    // pattern() and reduce() are not to be called), the diagonal blocks of Knn the grid point singularity processor
    // reads given by this callable instead, from Gm and the sets of the constraints (summed element by element). Null:
    // the matrices assembled.
    std::function<assembly::NodeDiagonalBlockSet(const assembly::RigidElimination&, const assembly::DofSets&)>
        diagonalBlocks;
};

// The stiffness of one constraint set (the steps of a solution that come before its factorisation,
// src/solutions/README.md): Gm of the MPCs, rigid elements, fasteners and glued contact, the DOF sets (SPC, GRID PS,
// the r set of FreeBodySupport), the node graph and pattern with the m-set couplings, Kgg, Knn = the m set eliminated
// (MsetElimination), the grid point singularities constrained by AutoSingularityConstr (PARAM AutoSingularityConstr,
// PivotZeroThreshold, PrintSingularities), and the solved sets. reduce() brings any other g-set matrix assembled on the
// pattern (the mass, the differential stiffness) to the n set the same way; hasMset() says whether that changes it.
//
// One matrix holds the stiffness: Knn is written over Kgg, in place, and the blocks the elimination changes are saved
// before it. knn() is that matrix; kgg() reads it with the saved blocks (linalg::OriginalMatrix: the values and the
// products of the Kgg that was assembled, to the bit). Without an m set nothing is changed nor saved.
// PERFORMANCE: a second matrix was held for Knn. Measured on a square plate of ShellQuad4 of 100 000 DOFs with 36
// rigid stars on 3 × 3 grid points, whose elimination changes 0.7 % of the blocks, the smallest budget a run passes
// in: a static run from 292 MB to 268 MB (from 1 390 MB to 1 277 MB at 400 000 DOFs with 144 stars), normal modes,
// whose mass is held the same way, from 447 MB to 398 MB, buckling from 393 MB to 367 MB; the results keep their
// bits, the forces of constraint included.
//
// The eigenvalue solutions give no r set: in SOL 103 the rigid-body modes of a free structure are found by the
// Lanczos solver from the free stiffness (a warning says so); in SOL 105 the stiffness must be positive definite. The
// static solution gives the r set of FreeBodySupport, or asks for the supports of PARAM InertiaRelief = −2.
//
// Thread-safety: immutable once built. Ownership: owns its parts (budgeted); Gm, the solved sets, the pattern, the
// stiffness and its saved blocks are shared with what outlives the system (a FactorisedSet kept by the static
// solution); borrows the model, which must outlive it. Not movable.
class ConstrainedSystem
{
public:
    // Throws SolverError listing the problems of the constraints (stopOnErrors), MemoryBudgetError,
    // OperationCancelledError.
    ConstrainedSystem(const AnalysisModel& model, const ConstraintSelection& selection, base::MemoryBudget& budget,
                      base::ThreadPool* pool, const base::CancellationToken* cancellation, base::DiagnosticSink& sink,
                      const ConstrainedSystemOptions& options = {});
    ConstrainedSystem(const ConstrainedSystem&) = delete;
    ConstrainedSystem& operator=(const ConstrainedSystem&) = delete;
    ConstrainedSystem(ConstrainedSystem&&) = delete;
    ConstrainedSystem& operator=(ConstrainedSystem&&) = delete;
    ~ConstrainedSystem() = default;

    [[nodiscard]] const assembly::RigidElimination& gm() const noexcept { return *m_gm; }
    [[nodiscard]] const assembly::SpcSet& spc() const noexcept { return *m_spc; }
    // The glued contact of the selection (its pairs and what it tied; no pair when the subcase selects none).
    [[nodiscard]] const assembly::GlueConstraints& glue() const noexcept { return *m_glue; }
    // The sets solved: those of the constraints with the AutoSingularityConstr DOFs constrained.
    [[nodiscard]] const assembly::DofSets& solveSets() const noexcept { return *m_solveSets; }
    // The r set: the FreeBodySupport DOFs, or the supports chosen for PARAM InertiaRelief = −2.
    [[nodiscard]] const std::vector<base::DofIndex>& supportDofs() const noexcept { return m_supportDofs; }
    // What the element formulation adds to the constraints (its ties, observer relations and excluded set x), or null
    // for a formulation with unknowns at the grid points only.
    [[nodiscard]] const assembly::FormulationConstraints* formulationConstraints() const noexcept
    {
        return m_formulation.get();
    }
    [[nodiscard]] std::shared_ptr<const assembly::FormulationConstraints> sharedFormulationConstraints() const noexcept
    {
        return m_formulation;
    }
    // Completes a g-set displacement vector expanded by Gm (RigidElimination::expandToG): the excluded DOFs of the
    // formulation filled (nothing without a formulation).
    void fillExcluded(std::span<double> displacementsG) const
    {
        if (m_formulation != nullptr)
            m_formulation->fillExcluded(displacementsG);
    }
    [[nodiscard]] const linalg::NodeGraph& graph() const noexcept { return *m_graph; }
    [[nodiscard]] const linalg::SparsePattern& pattern() const noexcept { return *m_pattern; }
    // Kgg: the stiffness as it was assembled, read from knn() and the blocks saved before the elimination. A view: it
    // lives as long as the system (or as the parts shared from it).
    [[nodiscard]] linalg::OriginalMatrix kgg() const noexcept { return {*m_stiffness, *m_savedStiffness}; }
    [[nodiscard]] const linalg::BlockSparseMatrix& knn() const noexcept { return *m_stiffness; }
    // Whether the model has dependent DOFs to eliminate (Gm has rows). Without them a matrix of the g set is its own
    // reduction to the n set: Knn is Kgg, and reduce() leaves a mass or a differential stiffness as it is.
    [[nodiscard]] bool hasMset() const noexcept { return m_gm->rowCount() > 0; }
    // The table of the singular components as text (empty when nothing was constrained or listed).
    [[nodiscard]] const std::string& singularityTable() const noexcept { return m_singularityTable; }
    // One flag per g-set DOF: held (the s set, AutoSingularityConstr included, and the r set): its SPC force is a
    // result.
    [[nodiscard]] std::span<const std::uint8_t> isConstrained() const noexcept { return m_isConstrained.span(); }
    // The time of its parts (AnalysisPartTimings::constraints, graph, stiffness, singularities).
    [[nodiscard]] const AnalysisPartTimings& timings() const noexcept { return m_timings; }
    // Whether its pattern came from the structure cache of its options, built by an earlier analysis.
    [[nodiscard]] bool isPatternReused() const noexcept { return m_isPatternReused; }

    // The parts a FactorisedSet keeps: Kgg is read from the stiffness and its saved blocks (the stiffness refers to
    // the pattern).
    [[nodiscard]] std::shared_ptr<const assembly::RigidElimination> sharedGm() const noexcept { return m_gm; }
    [[nodiscard]] std::shared_ptr<const assembly::DofSets> sharedSolveSets() const noexcept { return m_solveSets; }
    [[nodiscard]] std::shared_ptr<const linalg::SparsePattern> sharedPattern() const noexcept { return m_pattern; }
    [[nodiscard]] std::shared_ptr<const linalg::BlockSparseMatrix> sharedStiffness() const noexcept
    {
        return m_stiffness;
    }
    [[nodiscard]] std::shared_ptr<const linalg::SavedBlocks> sharedSavedStiffness() const noexcept
    {
        return m_savedStiffness;
    }

    // Brings a g-set matrix assembled on pattern() to the n set, in place (MsetElimination::reduce): the matrix is
    // the n-set one on return. Nothing without an m set. `pool` may be null. Throws MemoryBudgetError.
    void reduce(linalg::BlockSparseMatrix& matrix, base::MemoryBudget& budget, base::ThreadPool* pool) const;
    // The same, the blocks the reduction changes saved before it (none without an m set): the g-set matrix is then
    // read as linalg::OriginalMatrix(matrix, the saved blocks). Throws MemoryBudgetError.
    [[nodiscard]] linalg::SavedBlocks reduceSaving(linalg::BlockSparseMatrix& matrix, base::MemoryBudget& budget,
                                                   const char* label, base::ThreadPool* pool) const;

private:
    const AnalysisModel* m_model;
    std::unique_ptr<assembly::MpcEquations> m_mpc;
    std::unique_ptr<assembly::FastenerConstraints> m_fasteners;
    std::unique_ptr<assembly::GlueConstraints> m_glue;
    std::shared_ptr<assembly::RigidElimination> m_gm;
    std::shared_ptr<const assembly::FormulationConstraints> m_formulation;
    std::unique_ptr<assembly::SpcSet> m_ownSpc;
    const assembly::SpcSet* m_spc = nullptr;     // m_ownSpc, or the caller's
    std::vector<base::DofIndex> m_permanentDofs; // the sg DOFs with the external units' held DOFs (empty: sgDofs())
    std::vector<base::DofIndex> m_supportDofs;
    // The x set: the DOFs the element formulation excludes (grid rotations of the mixed hybrid shells that nothing
    // else uses), filled after the solution; empty for every other formulation.
    std::vector<base::DofIndex> m_excludedDofs;
    std::unique_ptr<assembly::DofSets> m_sets;
    std::shared_ptr<assembly::DofSets> m_solveSets;
    std::unique_ptr<linalg::NodeGraph> m_graph;
    std::shared_ptr<const linalg::SparsePattern> m_pattern;
    // Kgg as it is assembled, then Knn written over it, and the blocks of Kgg the elimination changed (none without
    // an m set: the two matrices are the same).
    std::shared_ptr<linalg::BlockSparseMatrix> m_stiffness;
    std::shared_ptr<const linalg::SavedBlocks> m_savedStiffness;
    std::string m_singularityTable;
    base::BudgetedBuffer<std::uint8_t> m_isConstrained;
    AnalysisPartTimings m_timings;
    bool m_isPatternReused = false;
};

} // namespace oos::solutions
