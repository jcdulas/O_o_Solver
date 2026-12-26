#pragma once

#include "GlueShells.hpp"
#include "oos/assembly/constraints/GlueBoundaryRows.hpp"
#include "oos/assembly/constraints/GlueSearch.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/elements/core/SnapshotIndex.hpp"

#include <memory>
#include <span>

namespace oos::assembly
{

// The primary surface of a glued pair, as the ties of the edges and faces of its secondary surface read it.
struct PrimarySurface
{
    std::span<const GlueFace> faces;
    double positionTolerance = 0.0;
    double inPlaneTolerance = 0.0;
    double typicalElementSize = 0.0;
    bool tiesRotations = false; // IGLUE 3 and 4
};

// The rows of the edges and faces of `surfaces`, over the primary surfaces of the glued pairs of its contact table (in
// their order), `skins` those of the shells of the model, the faces with those of the contact. Made on the pool (null:
// one thread), the same bits for any number of threads. `index`: the index of the model, which keeps the last rows made
// and gives them again for the same surfaces; null: made each time (a perturbed model of a sensitivity), nothing kept.
// PERFORMANCE: they are most of the cost of a glue (6.3 s of 7 for two glued sheets of 42 342 DOFs at degree 4, on one
// thread), and a run on the condensed path asks for them five times (the constraints common to the subcases, then those
// of the units and of the interface, for the plan and for the analysis), each time with the same surfaces.
[[nodiscard]] std::shared_ptr<const GlueBoundaryRows> glueBoundaryRowsOf(
    GluedSurfaces surfaces, std::span<const PrimarySurface> primaries, const ContactSkins& skins, const DofMap& dofMap,
    const elements::SnapshotIndex* index, base::ThreadPool* pool, base::MemoryBudget& budget);

} // namespace oos::assembly
