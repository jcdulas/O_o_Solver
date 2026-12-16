#include "oos/reduction/scheduling/EigenPhaseFootprint.hpp"

#include "oos/linalg/eigen/BlockLanczos.hpp"
#include "oos/linalg/eigen/EigenRequest.hpp"

#include <algorithm>
#include <stdexcept>

namespace oos::reduction
{

namespace
{

constexpr std::uint64_t VALUE_BYTES = sizeof(double);
constexpr std::uint64_t INDEX_BYTES = sizeof(std::int32_t);
constexpr std::uint64_t BLOCK_VALUES = 36;
// The modal coordinates of a unit are points of six DOFs of the interface problem (InterfaceProblem).
constexpr std::uint64_t MODAL_POINT_DOFS = 6;
// What an indefinite factorisation (a shifted matrix) holds beside that of the same structure without pivoting: a
// front is held whole while its pivots are chosen, and its old contents while it grows with the pivots delayed to
// it. Measured on the full path (solutions/common/FullPathMemory.cpp: 36 MB for 30 MB, 105 MB for 92 MB).
constexpr double INDEFINITE_FRONT_SHARE = 1.25;
// The block matrices the interface problem holds at once while it is made: its stiffness with the stiffness of its
// singularity check, then its stiffness with its second matrix.
constexpr std::uint64_t INTERFACE_BLOCK_MATRICES = 2;
// The matrices of the reduced eigenvalue problem on its equations: the stiffness and the second matrix.
constexpr std::uint64_t PENCIL_MATRICES = 2;

std::uint64_t asBytes(std::int64_t count)
{
    return count > 0 ? static_cast<std::uint64_t>(count) : 0;
}

std::uint64_t indefinite(std::uint64_t factorisationBytes)
{
    return static_cast<std::uint64_t>(INDEFINITE_FRONT_SHARE * static_cast<double>(factorisationBytes));
}

// The basis of the Lanczos solver for `modes` roots of a problem of `dimension` equations, with their vectors.
std::uint64_t lanczosBytes(std::uint64_t dimension, std::uint64_t modes)
{
    if (dimension == 0 || modes == 0)
        return 0;
    linalg::EigenRequest request;
    request.modeCount = static_cast<std::size_t>(std::min(modes, dimension));
    return linalg::BlockLanczos(linalg::LanczosOptions{})
        .estimateMemoryBytes(static_cast<std::size_t>(dimension), request, request.modeCount);
}

} // namespace

std::uint64_t EigenPhaseFootprint::laterBytes() const noexcept
{
    return keptBytes + std::max({unitPeakBytes, interfacePeakBytes, recoveryPeakBytes});
}

std::vector<base::MemoryConsumer> EigenPhaseFootprint::consumers() const
{
    std::vector<base::MemoryConsumer> list{
        {"the modal parts and the fixed-interface modes the units keep", keptBytes},
        {"the fixed-interface modes of one unit being solved (its shifted factorisation and its Lanczos basis)",
         unitPeakBytes},
        {"the reduced eigenvalue problem (the interface problem with its second matrix, its shifted factorisation "
         "and its Lanczos basis)",
         interfacePeakBytes},
        {"the recovery of the shapes (the interface problem, the shapes on every degree of freedom, one unit)",
         recoveryPeakBytes}};
    std::sort(list.begin(), list.end(),
              [](const base::MemoryConsumer& a, const base::MemoryConsumer& b) { return a.bytes > b.bytes; });
    return list;
}

EigenPhaseFootprint EigenPhaseFootprint::estimate(const EigenPhaseInputs& inputs)
{
    if (inputs.interface == nullptr)
        throw std::invalid_argument("EigenPhaseFootprint::estimate: the plan's interface estimate is needed; give "
                                    "CondensationPlan::interfaceEstimate");
    const std::uint64_t requested = static_cast<std::uint64_t>(inputs.requestedModeCount);
    EigenPhaseFootprint footprint;
    std::uint64_t modalCoordinates = 0;
    std::uint64_t secondBytes = 0;       // every unit's second matrix on its boundary and modal coordinates
    std::uint64_t modalBlocks = 0;       // the node blocks the modal coordinates add to the interface problem
    std::uint64_t modalValues = 0;       // the entries they add to its matrices and to its factor
    std::uint64_t projectionBytes = 0;   // buckling: the projection of the unit that needs the most
    std::uint64_t unitRecoveryBytes = 0; // the recovery of the unit that needs the most
    for (const EigenPhaseUnit& unit : inputs.units)
    {
        if (unit.footprint == nullptr || unit.cost == nullptr)
            throw std::invalid_argument("EigenPhaseFootprint::estimate: a unit needs its footprint and its cost");
        const std::uint64_t interior = asBytes(unit.cost->interiorDofCount);
        const std::uint64_t boundary = asBytes(unit.cost->boundaryDofCount);
        const std::uint64_t equations = interior + boundary;
        const std::uint64_t modes = std::min(asBytes(unit.modeCount), interior);
        const std::uint64_t modeBytes = interior * modes * VALUE_BYTES;
        // The interior factor made again when it was released, or held: the larger of the two.
        const std::uint64_t factor = std::max(unit.footprint->factorisationBytes, unit.footprint->factorBytes);

        // What it keeps: M_aq, K_qq and M_qq with the eigenvalues, and its modes.
        footprint.keptBytes += (boundary * modes + 2 * modes * modes + modes) * VALUE_BYTES;
        footprint.keptBytes += unit.keepsModes ? modeBytes : 0;

        // Its modes solved: the factorisation of K_oo − σ·M_oo, the diagonal of the mass for its products, the basis
        // and the copy of the modes; then its reduction: its interior factor, the products M·Φ and K·Φ and the modes
        // on its equations. The modes are counted in keptBytes when kept: once more here while they are made.
        const std::uint64_t solve = indefinite(unit.cost->factorisationBytes) + interior * VALUE_BYTES +
                                    lanczosBytes(interior, modes) + modeBytes;
        const std::uint64_t reduction = factor + 3 * equations * modes * VALUE_BYTES + modeBytes;
        footprint.unitPeakBytes = std::max({footprint.unitPeakBytes, solve, reduction});

        modalCoordinates += modes;
        secondBytes += inputs.reducedMatrixCount * (boundary + modes) * (boundary + modes) * VALUE_BYTES;
        const std::uint64_t modalPoints = (modes + MODAL_POINT_DOFS - 1) / MODAL_POINT_DOFS;
        modalBlocks += modalPoints * (asBytes(unit.cost->boundaryNodeCount) + modalPoints);
        modalValues += modes * (boundary + modes);
        // With a preload: its differential stiffness on its equations, its interior factor, the products of the
        // constraint modes and of its modes by it.
        if (inputs.hasPreload)
            projectionBytes =
                std::max(projectionBytes, asBytes(unit.cost->matrixValueCount) * (INDEX_BYTES + VALUE_BYTES) + factor +
                                              2 * equations * (modes + boundary) * VALUE_BYTES);
        // Its recovery: its boundary and modal values, its equations and its local DOFs for every shape, its factor.
        const std::uint64_t shapes = requested * VALUE_BYTES;
        unitRecoveryBytes =
            std::max(unitRecoveryBytes, (boundary + modes + equations + asBytes(unit.localDofCount)) * shapes + factor);
    }

    // The interface problem with the modal coordinates: made in node blocks, then on its equations.
    const InterfaceFootprint& interface = inputs.interfaceFootprint;
    const std::uint64_t equations = asBytes(inputs.interface->dofCount) + modalCoordinates;
    const std::uint64_t modalMatrixBytes = modalValues * (INDEX_BYTES + VALUE_BYTES);
    const std::uint64_t made = interface.problemWithoutFactorBytes + interface.matrixBytes +
                               INTERFACE_BLOCK_MATRICES * modalBlocks * BLOCK_VALUES * VALUE_BYTES +
                               PENCIL_MATRICES * modalMatrixBytes;
    const std::uint64_t held =
        interface.heldWithoutFactorBytes + interface.matrixBytes + PENCIL_MATRICES * modalMatrixBytes;
    // Its shifted factorisation: that of the interface on one thread, with the columns of the modal coordinates.
    const std::uint64_t pencil = indefinite(inputs.interface->factorisationBytes + modalValues * VALUE_BYTES) +
                                 lanczosBytes(equations, requested);
    footprint.interfacePeakBytes = std::max({secondBytes + projectionBytes, secondBytes + made, held + pencil});

    // The shapes: the eigenvectors of the reduced problem, on the DOFs of the interface points and on the g set.
    const std::uint64_t shapeBytes =
        (equations + asBytes(inputs.interfaceLocalDofCount) + asBytes(inputs.modelDofCount)) * requested * VALUE_BYTES;
    footprint.recoveryPeakBytes = held + shapeBytes + unitRecoveryBytes;
    return footprint;
}

} // namespace oos::reduction
