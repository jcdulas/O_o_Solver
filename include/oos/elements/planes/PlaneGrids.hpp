#pragma once

// What the families of the elements of a plane (PlaneElement, AxisymElement) share about their grid points: the
// coordinate plane of the basic system they lie in, their resolution from the batch, the passage of the matrices and
// of the displacements between the two in-plane axes and the translations of the displacement systems, and the
// reading of a real field that may be blank.

#include "oos/base/math/Mat3.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/elements/core/ElementFamily.hpp"
#include "oos/elements/planes/PlaneKernel.hpp"
#include "oos/elements/shells/ShellConnectivity.hpp"

#include <optional>
#include <span>
#include <vector>

namespace oos::elements
{

// A real field of a row, or nothing when it is blank: null, or NaN (O_o_Model gives some blank reals without a
// default as NaN).
[[nodiscard]] std::optional<double> givenRealValue(std::span<const double> values, const base::ValidityView& valid,
                                                   std::int64_t row);

// The coordinate plane of the basic system the grid points lie in, if any: one Y for all (X-Z) or one Z for all
// (X-Y), within 10⁻⁶ of the largest extent of the element.
[[nodiscard]] std::optional<BasicPlane> basicPlaneOf(std::span<const base::Vec3> positions);

// The unit vectors of the two in-plane axes: X, then Z (X-Z plane) or Y (X-Y plane).
[[nodiscard]] base::Vec3 firstPlaneAxis() noexcept;
[[nodiscard]] base::Vec3 secondPlaneAxis(BasicPlane plane) noexcept;

// The grid points of an element: their node table rows, their IDs, their positions in basic and the rotations of
// their displacement systems.
struct PlaneGridPoints
{
    std::vector<std::int32_t> rows;
    std::vector<std::int32_t> ids;
    std::vector<base::Vec3> positions;
    std::vector<base::Mat3> cdFrames;
};

// The grid points of the element of batch row `row`, every one of the `count` of the card given and distinct (an
// unknown grid point or one named twice is a problem); count is 3, 4, 6 or 8.
[[nodiscard]] Resolution<PlaneGridPoints> resolvePlaneGridPoints(const ElementBatchView& view,
                                                                 const ShellConnectivity& connectivity,
                                                                 std::int64_t row, std::size_t count);

// The translations of the grid points (components 1-3), node by node.
[[nodiscard]] std::vector<ElementDof> planeTranslationDofs(std::span<const std::int32_t> gridRows);

// A matrix of the in-plane DOFs (two per grid point) carried to the translations of the displacement systems:
// K_CD(i, j) = T_iᵀ K(i, j) T_j, T_i = [e_aᵀ; e_bᵀ] R_i (2 × 3), R_i the displacement frame of grid point i.
[[nodiscard]] std::vector<double> planeToDisplacementSystems(const PlaneMatrix& local, BasicPlane plane,
                                                             std::span<const base::Mat3> cdFrames);

// The in-plane displacements q = T_i u_i of the grid points (two per grid point).
[[nodiscard]] std::vector<double> planeDisplacementsOf(const NodalDisplacements& displacements, BasicPlane plane,
                                                       std::span<const std::int32_t> gridRows,
                                                       std::span<const base::Mat3> cdFrames);

// The temperature changes of the grid points of an element under a thermal load: the temperature of the load set less
// that of the initial set, or the reference temperature of the material. Zero in a subcase with element deformations
// alone; a grid point without a temperature is a problem.
[[nodiscard]] Resolution<std::vector<double>> resolvePlaneTemperatures(const ElementBatchView& view, std::int64_t row,
                                                                       std::span<const std::int32_t> gridRows,
                                                                       std::span<const std::int32_t> gridIds,
                                                                       double referenceTemperature,
                                                                       const ElementTemperatures& temperatures);

// The in-plane forces of the grid points (2 N values) on their translations in their displacement systems (3 N).
[[nodiscard]] std::vector<double> planeForcesToDisplacementSystems(std::span<const double> forces, BasicPlane plane,
                                                                   std::span<const base::Mat3> cdFrames);

} // namespace oos::elements
