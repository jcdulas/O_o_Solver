#pragma once

#include "oos/assembly/assemble/MassAssembler.hpp"
#include "oos/assembly/assemble/NonStructuralMassShares.hpp"
#include "oos/assembly/assemble/PreloadState.hpp"
#include "oos/base/ids/EntityId.hpp"
#include "oos/linalg/sparse/BlockProduct.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/linalg/sparse/OwnedBlocks.hpp"
#include "oos/solutions/common/AnalysisModel.hpp"
#include "oos/solutions/common/ConstrainedSystem.hpp"
#include "oos/solutions/common/EigenMethod.hpp"
#include "oos/solutions/common/FsetOrdering.hpp"

#include <cstddef>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace oos::design::detail
{

// The fixed component of the solver's Point/Max normalisation, or no component for Mass.
// An equal maximum has no unique derivative and is refused for field responses.
[[nodiscard]] std::optional<std::size_t> modalNormalisationPivot(
    const solutions::EigenMethod& method, std::span<const double> shape,
    const linalg::DofSelection& selection, const assembly::DofMap& dofMap);

// A preload on the DOFs of an analysis that has entity DOFs after those it was solved on (the interior fields of the
// solids in normal modes), where it is zero: no differential stiffness reads them. Borrows what the state names.
class ExtendedPreload
{
public:
    ExtendedPreload() = default;
    ExtendedPreload(const assembly::PreloadState& state, const assembly::DofMap& dofMap);

    [[nodiscard]] assembly::PreloadState state() const noexcept
    {
        assembly::PreloadState extended = m_state;
        if (!m_extended.empty())
            extended.displacements = m_extended;
        return extended;
    }

private:
    assembly::PreloadState m_state;
    std::vector<double> m_extended; // one value per g-set DOF, empty when the state holds them all
};

// The original vibration pencil on the solved equations, shared by modal field gradients and eigenvalue Hessians.
// It borrows the analysis model and budget. Dependent DOFs use the same Gm reduction as the eigensolution, and the
// mass carries the non-structural mass set the subcase selects (NonStructMassSelection), as the eigensolution's does:
// K − λ·M is then the pencil the modes of the analysis satisfy. `constantPreload` (empty: none): the static state whose
// differential stiffness the analysis adds to K (a prestress, the constant preload of buckling), on the DOFs of the
// static analysis.
//
// The matrices stay in the node blocks the assembly left them in: their products and the bordered systems made from
// them read the blocks on the solved equations (linalg::BlockProduct, linalg::BorderedEigenSystem); the scalar copies
// are not made.
// PERFORMANCE: the scalar copies of K and of M held 12 bytes a term each beside the blocks of K, where the mass now
// holds the 8 bytes a term of its blocks alone.
class ModalSystem
{
public:
    ModalSystem(const solutions::AnalysisModel& model, std::int32_t subcase, base::MemoryBudget& budget,
                base::ThreadPool* pool, bool needsMass = true, const assembly::PreloadState& constantPreload = {});

    [[nodiscard]] const solutions::ConstrainedSystem& constraints() const noexcept { return *m_constraints; }
    [[nodiscard]] const linalg::DofSelection& selection() const noexcept { return m_ordering->selection(); }
    // The stiffness and the mass of the n set in their node blocks, and the index of the blocks of their pattern
    // on the solved equations (those of selection()). The mass is not to be read of a system made without it.
    [[nodiscard]] const linalg::BlockSparseMatrix& stiffness() const noexcept { return m_constraints->knn(); }
    [[nodiscard]] const linalg::BlockSparseMatrix& mass() const noexcept { return *m_mass; }
    [[nodiscard]] const linalg::OwnedBlocks& blocks() const noexcept { return *m_blocks; }
    // y = K·x and y = M·x on the solved equations.
    void multiplyStiffness(std::span<const double> x, std::span<double> y) const;
    void multiplyMass(std::span<const double> x, std::span<double> y) const;
    // A matrix of the g set assembled on the pattern of the system (a differential stiffness), brought to the n set
    // in place: itself when the model has no dependent DOF.
    [[nodiscard]] linalg::BlockSparseMatrix toAnalysisSet(linalg::BlockSparseMatrix gg, base::MemoryBudget& budget,
                                                          base::ThreadPool* pool) const;
    [[nodiscard]] const assembly::MassAssemblyOptions& massOptions() const noexcept { return m_massOptions; }
    // The non-structural mass set the subcase selects, or nothing.
    [[nodiscard]] std::optional<base::EntityId> selectedNonStructuralMass() const noexcept { return m_selectedMass; }
    // The mass that set adds to each row of batch `batchIndex` of the model's element set (elements::MassOptions::
    // addedNonStructuralMass, for the derivatives of the element masses of this pencil); empty when the batch takes
    // none, or when the system was made without its mass.
    [[nodiscard]] std::span<const double> addedNonStructuralMass(std::size_t batchIndex) const noexcept
    {
        return m_shares ? m_shares->sharesOf(batchIndex) : std::span<const double>();
    }

private:
    std::unique_ptr<solutions::ConstrainedSystem> m_constraints;
    std::unique_ptr<solutions::FsetOrdering> m_ordering;
    std::optional<linalg::OwnedBlocks> m_blocks;
    std::optional<linalg::BlockSparseMatrix> m_mass;
    // The products with K and with M (the second when the system has its mass).
    std::optional<linalg::BlockProduct> m_stiffnessProduct;
    std::optional<linalg::BlockProduct> m_massProduct;
    assembly::MassAssemblyOptions m_massOptions;
    std::optional<base::EntityId> m_selectedMass;
    std::optional<assembly::NonStructuralMassShares> m_shares; // of the selected set, made with the mass
};

} // namespace oos::design::detail
