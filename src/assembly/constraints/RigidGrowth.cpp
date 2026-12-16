#include "oos/assembly/constraints/RigidGrowth.hpp"

#include "oos/assembly/constraints/RigidExpansion.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/threading/ParallelFor.hpp"
#include "oos/elements/core/ElementMatrixBlock.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>

namespace oos::assembly
{

namespace
{

// The elements of one task.
constexpr std::int64_t PIECE_ROWS = 1024;

struct Piece
{
    std::size_t batch = 0;
    elements::ElementRange range;
};

// A term of K·u0: the case of the growth, the DOF and the force.
struct ForceTerm
{
    std::size_t growth = 0;
    base::DofIndex dof = 0;
    double force = 0.0;
};

// Whether an element has a DOF that grows in some case.
bool isOnGrowth(const DofMap& dofMap, std::span<const elements::ElementDof> dofs, std::span<const base::DofIndex> grown)
{
    return std::any_of(dofs.begin(), dofs.end(), [&](const elements::ElementDof& dof)
                       { return std::binary_search(grown.begin(), grown.end(), dofMap.dofOf(dof)); });
}

// The value of a growth at a DOF.
double valueAt(const RigidGrowth& growth, base::DofIndex dof)
{
    const auto found = std::lower_bound(growth.dofs.begin(), growth.dofs.end(), dof);
    return found != growth.dofs.end() && *found == dof
               ? growth.values[static_cast<std::size_t>(found - growth.dofs.begin())]
               : 0.0;
}

// K_e·u0 of the element `e` of a block, for every growth.
void appendForces(const DofMap& dofMap, const elements::ElementMatrixBlock& block, std::size_t e,
                  std::span<const RigidGrowth> growths, std::vector<ForceTerm>& terms)
{
    const std::span<const elements::ElementDof> dofs = block.dofs(e);
    const std::span<const double> stiffness = block.matrix(e);
    const std::size_t n = dofs.size();
    std::vector<double> displacements(n); // bounded by an element
    for (std::size_t g = 0; g < growths.size(); ++g)
    {
        for (std::size_t j = 0; j < n; ++j)
            displacements[j] = valueAt(growths[g], dofMap.dofOf(dofs[j]));
        if (std::all_of(displacements.begin(), displacements.end(), [](double value) { return value == 0.0; }))
            continue;
        for (std::size_t i = 0; i < n; ++i)
        {
            double force = 0.0;
            for (std::size_t j = 0; j < n; ++j)
                force += stiffness[i * n + j] * displacements[j];
            terms.push_back({g, dofMap.dofOf(dofs[i]), force});
        }
    }
}

} // namespace

void RigidGrowth::addTo(std::span<double> displacementsG) const
{
    for (std::size_t k = 0; k < dofs.size(); ++k)
        displacementsG[static_cast<std::size_t>(dofs[k])] += values[k];
}

void RigidGrowth::addForces(double factor, std::span<double> forcesG) const
{
    for (std::size_t k = 0; k < forceDofs.size(); ++k)
        forcesG[static_cast<std::size_t>(forceDofs[k])] += factor * forces[k];
}

RigidGrowth rigidGrowthOf(const input::RigidTable& table, const RigidElimination& gm,
                          const FormulationRelations* formulation, const DofMap& dofMap,
                          const input::PointIndex& points, const elements::ElementTemperatures& temperatures,
                          base::MemoryBudget& budget)
{
    RigidGrowth growth;
    if (!hasRigidExpansion(table) || !temperatures.hasTemperatureLoad)
        return growth;
    base::BudgetedBuffer<double> displacements(budget, static_cast<std::size_t>(dofMap.gSetSize()),
                                               "growth of the rigid elements");
    addRigidExpansion(table, gm, dofMap, points, temperatures, displacements.span(), formulation);
    for (std::size_t dof = 0; dof < displacements.size(); ++dof)
        if (displacements[dof] != 0.0)
        {
            growth.dofs.push_back(static_cast<base::DofIndex>(dof));
            growth.values.push_back(displacements[dof]);
        }
    return growth;
}

void makeGrowthForces(const ElementSet& set, const DofMap& dofMap, std::span<RigidGrowth> growths,
                      base::ThreadPool* pool, const base::CancellationToken* cancellation)
{
    std::vector<base::DofIndex> grown; // of any case
    for (const RigidGrowth& growth : growths)
        grown.insert(grown.end(), growth.dofs.begin(), growth.dofs.end());
    std::sort(grown.begin(), grown.end());
    grown.erase(std::unique(grown.begin(), grown.end()), grown.end());
    if (grown.empty())
        return;
    std::vector<Piece> pieces; // bounded by the elements over PIECE_ROWS
    for (const std::size_t b : set.batchesWith(elements::Facet::Stiffness))
        for (std::int64_t first = 0; first < set.batches()[b].view.rowCount(); first += PIECE_ROWS)
            pieces.push_back({b, {first, std::min(first + PIECE_ROWS, set.batches()[b].view.rowCount())}});
    std::vector<std::vector<ForceTerm>> termsOfPiece(pieces.size()); // bounded by the elements on the growths
    const auto computePiece = [&](std::size_t p)
    {
        const AssemblyBatch& batch = set.batches()[pieces[p].batch];
        elements::ElementMatrixBlock block;
        if (batch.family->appendStiffnessDofs(batch.view, pieces[p].range, block))
        {
            std::vector<std::int64_t> rows; // of the elements on a growth, increasing
            for (std::size_t e = 0; e < block.size(); ++e)
                if (isOnGrowth(dofMap, block.dofs(e), grown) && (rows.empty() || rows.back() != block.elementRow(e)))
                    rows.push_back(block.elementRow(e));
            block.clear();
            for (const std::int64_t row : rows)
                batch.family->computeStiffness(batch.view, {row, row + 1}, block);
        }
        else
            batch.family->computeStiffness(batch.view, pieces[p].range, block);
        for (std::size_t e = 0; e < block.size(); ++e)
            if (isOnGrowth(dofMap, block.dofs(e), grown))
                appendForces(dofMap, block, e, growths, termsOfPiece[p]);
    };
    base::parallelFor(
        pool, pieces.size(), 1,
        [&](std::size_t begin, std::size_t end)
        {
            for (std::size_t p = begin; p < end; ++p)
                computePiece(p);
        },
        cancellation);
    // Summed in the order of the elements, whatever the threads.
    std::vector<std::map<base::DofIndex, double>> forces(growths.size()); // bounded by the elements on the growths
    for (const std::vector<ForceTerm>& terms : termsOfPiece)
        for (const ForceTerm& term : terms)
            forces[term.growth][term.dof] += term.force;
    for (std::size_t g = 0; g < growths.size(); ++g)
        for (const auto& [dof, force] : forces[g])
        {
            growths[g].forceDofs.push_back(dof);
            growths[g].forces.push_back(force);
        }
}

} // namespace oos::assembly
