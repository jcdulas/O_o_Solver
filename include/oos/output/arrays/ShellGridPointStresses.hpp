#pragma once

#include "oos/assembly/assemble/ElementSet.hpp"
#include "oos/assembly/assemble/ElementVolumes.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/elements/core/ElementFamily.hpp"
#include "oos/elements/core/ElementResultBlock.hpp"
#include "oos/output/arrays/StressTensor.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace oos::output
{

// What a subcase asks of one table of the stresses of the shells at their grid points: whether it is on, and its grid
// points or its elements (all of them, or the sorted members of its SET; borrowed).
struct GridPointKindSelection
{
    bool isRequested = false;
    bool isAll = true;
    std::span<const std::int32_t> members;

    [[nodiscard]] bool takes(std::int32_t id) const;
    // Whether the two take the same grid points or elements.
    [[nodiscard]] bool selectsSameAs(const GridPointKindSelection& other) const;
};

// The tables of the stresses of the shells at their grid points a subcase asks for (OutputPlan: the requests
// NodeStressOutput, NodeStressDiscontinuityOutput and ElemStressDiscontinuityOutput): the stresses at the grid points
// (a SET of grid points), their discontinuities there (a SET of grid points) and the discontinuity of each element (a
// SET of elements).
struct ShellGridPointSelection
{
    GridPointKindSelection stress;
    GridPointKindSelection discontinuity;
    GridPointKindSelection elementDiscontinuity;

    [[nodiscard]] bool isRequested() const noexcept
    {
        return stress.isRequested || discontinuity.isRequested || elementDiscontinuity.isRequested;
    }
    [[nodiscard]] bool selectsSameAs(const ShellGridPointSelection& other) const;
};

// The element type of the two tables of the grid points ("stress" and "stressDiscontinuity"), and the kind of the
// tables of the discontinuities (those of the grid points, and those of the elements under their own element type).
inline constexpr const char* SHELL_GRID_POINT_TYPE = "ShellGridPoints";
inline constexpr const char* STRESS_DISCONTINUITY_KIND = "stressDiscontinuity";
// The element type of the one row per case that gathers the discontinuities of the elements asked for (the shells and
// the continuum elements: StressErrorSums), with element ID 0 and the columns `volume` (that of these elements),
// `stress` and `vonMises` (the root mean square over that volume of the von Mises values of the smoothed stress and of
// the difference to it) and `relative`.
inline constexpr const char* MODEL_DISCONTINUITY_TYPE = "Model";

// The rows of one case: those of the grid points, and those of the elements per element type, in the order of the
// batches of the element set. A block without rows makes no table.
struct ShellGridPointBlocks
{
    elements::ElementResultBlock stress;
    elements::ElementResultBlock discontinuity;
    std::vector<std::pair<std::string, elements::ElementResultBlock>> elementDiscontinuities;
    // The discontinuities of the elements written, weighted by their volumes (recover() with the volumes given).
    StressErrorSums errorSums;
};

// The stresses of the shells at their grid points, from the stresses each shell has at its corners.
//
// Sectors. The shells around a grid point are cut into sectors: two shells are in one sector when they share an edge
// at the grid point across which the surface is smooth. An edge separates its two shells when
//   - it has one shell (the outline) or more than two (a junction: a stiffener on a skin);
//   - its two shells have different properties (the thickness or the material changes: the stresses jump);
//   - its two shells turn opposite ways around it (their normals are on opposite sides: the fibres Z1 and Z2 of one
//     are those of the other exchanged);
//   - the surface folds there: the formulation model of the snapshot reads the edge sharp (the geometry declarations
//     of MixedHybridFormulation, FormulationModel::surfaceEdges); without such a reading, the normals of the two
//     shells at a grid point of the edge are further apart than PARAM ShellNormalAngle (20 degrees by default; the
//     angle within which ClassicFormulation shares the normals of its shells).
// A grid point on a stiffener line of a skin has three sectors: the skin on each side and the stiffener.
//
// Stresses. The stress of a shell at a corner and a fibre (its corner row of recover(), or its centre row for a shell
// that writes no corner row: a shell of uniform stress) is turned from the axes of its rows
// (ElementFamily::recoverRowAxes) to the basic system: six components. The tangent plane of a sector is the plane
// normal to the mean of the normals of its shells at the grid point; the stress of each shell is turned to it by the
// smallest rotation that takes its normal to that of the plane, so that the flat shells of a curved surface are
// compared in one plane (nothing is turned where the shells share their normal). The stress of a sector at a fibre is
// the mean over its shells of these stresses, with its two principal values in the tangent plane and its von Mises
// value. In MixedHybridFormulation the shells of a sector agree at the grid point (the
// element carries a stress field of the degree of the model, and the normal stress is continuous across the edges):
// the mean is the stress of each. In ClassicFormulation the corner stresses of the shells differ and the mean is the
// usual grid point value.
//
// Discontinuities (an error indicator of the kind of O. C. Zienkiewicz, J. Z. Zhu, A simple error estimator and
// adaptive procedure for practical engineering analysis, IJNME 24, 1987: the distance between the stresses of the
// elements and a smoothed stress field). With Δ_e = σ_e − σ̄ the difference of the stress of shell e at a grid point
// and the stress of its sector there, and vm(·) the von Mises value of a tensor:
//   - of a sector at a fibre: for each component the root of the mean of Δ_e² over its shells; `vonMises` the root of
//     the mean of vm(Δ_e)²; `relative` that value over the largest vm(σ_e) of its shells (0 when they are all zero);
//   - of an element at a fibre: `vonMises` the root of the mean over its corners of vm(Δ_e)²; `relative` that value
//     over the largest von Mises value of the sectors at its corners (0 when they are all zero).
// A sector of one shell has no discontinuity. A large relative value marks a mesh too coarse for the gradient of the
// stresses there, or a singularity (a re-entrant corner, a point load, the end of a stiffener), where it does not
// decrease as the mesh is refined.
//
// Rows. A grid point row has the ID of its grid point as element ID and as grid point of the place, its fibre (1, 2)
// as layer, and the columns `sector` (the lowest element ID of the sector, which tells the sectors of one grid point
// apart), `elements` (the number of shells of the sector), `fiberDistance`, the six components in the basic system
// (`oxx`, `oyy`, `ozz`, `txy`, `tyz`, `txz`), then `major`, `minor`, `vonMises` (the stress table) or `vonMises`,
// `relative` (the discontinuity table). An element row has its element ID, grid point 0, its fibre as layer and the
// columns `fiberDistance`, `vonMises`, `relative`.
//
// Not covered: the plies of the laminates (they have no stress at two fibres) and the shells whose family gives no
// axes; they are in no sector.
//
// Memory: the places and the sectors (about 100 bytes per corner of a shell) are reserved in the budget given at
// construction once the shells are read, and the stresses of a case (about 110 bytes per corner) before recover()
// allocates them.
//
// Thread-safety: immutable once built; recover() is const and uses the pool given. Ownership: borrows the element set
// and the DOF map; the budget must outlive it.
class ShellGridPointStresses
{
public:
    // Reads the shells of the element set and cuts them into sectors (the axes of each shell, from its family).
    // Throws MemoryBudgetError when the sectors do not fit.
    ShellGridPointStresses(const assembly::ElementSet& set, const assembly::DofMap& dofMap, base::MemoryBudget& budget,
                           base::ThreadPool* pool = nullptr);

    // Whether the set has no shell with a stress at its grid points.
    [[nodiscard]] bool isEmpty() const noexcept { return m_shells.empty(); }

    // The rows of the tables `chosen` asks for, for one case (class comment). The stresses of every shell are
    // recovered at its corners, whatever the stress request of the case. Throws MemoryBudgetError when the stresses
    // of the case do not fit. `volumes` (of the batches of the set), when given, weights the discontinuities of the
    // elements written into ShellGridPointBlocks::errorSums.
    [[nodiscard]] ShellGridPointBlocks recover(const elements::NodalDisplacements& displacements,
                                               const ShellGridPointSelection& chosen, base::MemoryBudget& budget,
                                               base::ThreadPool* pool = nullptr,
                                               const assembly::ElementVolumes* volumes = nullptr) const;
    // The batches (ElementSet::batches) that hold a shell of these.
    [[nodiscard]] std::vector<std::size_t> batches() const;

private:
    // One shell: its batch and row, and its places (the centre, then the corners) in m_places.
    struct Shell
    {
        std::size_t batch = 0;
        std::int64_t row = 0;
        std::int32_t elementId = 0;
        std::int32_t propertyId = 0;
        std::size_t firstPlace = 0;
        std::size_t cornerCount = 0;
    };
    // One corner of a shell in a sector.
    struct SectorCorner
    {
        std::size_t shell = 0;
        std::size_t corner = 0;
    };
    // The shells of a grid point across whose edges the surface is smooth, by increasing element ID.
    struct Sector
    {
        std::int32_t gridId = 0;
        std::vector<SectorCorner> corners; // bounded by the shells at a grid point
    };
    // The stresses of the shells of one case at their places: six basic components per place and fibre, and the
    // fibre distances; `fibreCount` the fibres the shell has rows for (0: no row, the shell is left out).
    struct ShellStresses;
    struct SectorFibre;
    struct ElementSums;

    void readShells(base::ThreadPool* pool);
    void cutSectors();
    [[nodiscard]] ShellStresses stressesOf(const elements::NodalDisplacements& displacements,
                                           base::ThreadPool* pool) const;
    // The place (in m_places) of a corner of a shell.
    [[nodiscard]] std::size_t placeOf(const SectorCorner& corner) const noexcept
    {
        return m_shells[corner.shell].firstPlace + 1 + corner.corner;
    }
    // The normal of the tangent plane of a sector: the mean of the normals of its shells at the grid point.
    [[nodiscard]] base::Vec3 tangentNormalOf(const Sector& sector) const;
    // The stress of a sector at a fibre and its discontinuity; `differences` gets, for each shell of the sector, the
    // von Mises value of its difference to the mean (0 for a shell without the fibre).
    [[nodiscard]] SectorFibre fibreOf(const Sector& sector, base::Vec3 normal, std::size_t fibre,
                                      const ShellStresses& stresses, std::vector<double>& differences) const;
    // The rows of the elements `chosen` takes, from what each gathered at its corners.
    void appendElementRows(const ShellStresses& stresses, const std::vector<ElementSums>& sums,
                           const GridPointKindSelection& chosen, const assembly::ElementVolumes* volumes,
                           ShellGridPointBlocks& blocks) const;

    const assembly::ElementSet* m_set;
    const assembly::DofMap* m_dofMap;
    std::vector<Shell> m_shells;                    // by batch, then row
    std::vector<elements::ElementRowAxes> m_places; // the axes of the places of the shells
    std::vector<Sector> m_sectors;                  // by grid point ID, then lowest element ID
    base::MemoryReservation m_reservation;          // the bytes of the three arrays above
};

} // namespace oos::output
