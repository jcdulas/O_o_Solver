#pragma once

#include "oos/base/diagnostics/Diagnostic.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"
#include "oos/output/arrays/ResultArrays.hpp"

#include <string_view>
#include <unordered_map>
#include <vector>

namespace oos::api
{

// The model parameter that asks for the auxiliary points of the fasteners in the nodal tables of a run: the ID of the
// first of them (0, or no parameter: none, the default). The input format numbers the points it makes for a fastener
// from a fixed ID; the elements of the solver eliminate them (elements/fasteners/FastenerConnection.hpp), and this
// gives them back as rows of the tables.
inline constexpr std::string_view FASTENER_AUXILIARY_POINTS_PARAMETER = "FastenerAuxiliaryPoints";
// The IDs a fastener takes: the piercing points A and B, then the four corners of the footprint of side A and the four
// of side B (input/tables/PiercingFootprint.hpp, in the order of the corners of the square).
inline constexpr std::int32_t FASTENER_AUXILIARY_POINT_COUNT = 10;

// Appends the auxiliary points of every Fastener of the model to the nodal tables of a run that hold every point of
// the model, when the model parameter FastenerAuxiliaryPoints gives the ID of the first. The fasteners take their IDs
// in the order of their element IDs, ten each from the first (a side without corners leaves its four unused). Each
// point is a grid point in the basic system:
// - in the displacements and the shapes of the modes: A and B move as the fastener reads them (u, θ), the corners by
//   the translations of the shells under them, with no rotation;
// - in the forces of multipoint constraint: A and B take the forces of the fastener on them (force, then moment), the
//   corners nothing;
// - in the other nodal tables (applied loads, forces of single-point constraint): zeros.
// A table of forces of multipoint constraint whose case has no table of displacements or of mode shapes gets no
// auxiliary point: their motions are not known. Reports the model parameter when it is not an integer of zero or
// more (`fastener-auxiliary-points`, an error the run's support check also gives).
void addFastenerAuxiliaryPoints(const input::ModelSnapshot& snapshot, output::ResultArrays& tables,
                                base::MemoryBudget& budget, std::vector<base::Diagnostic>& diagnostics);

// The positions in the basic system of the auxiliary points the model asks for, by their IDs: the piercing points of
// the fastener piercing table, and the corners at Σ N_j·x_j over the grid points of the element each is on. Empty
// when the model asks for none.
[[nodiscard]] std::unordered_map<std::int32_t, base::Vec3> fastenerAuxiliaryPositions(
    const input::ModelSnapshot& snapshot);

} // namespace oos::api
