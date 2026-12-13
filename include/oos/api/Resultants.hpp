#pragma once

#include "oos/base/math/Mat3.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"
#include "oos/output/arrays/NodalResultTable.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <unordered_map>

namespace oos::api
{

// The resultant about the origin of the basic system of a nodal table of forces (applied loads, forces of single-
// or multipoint constraint), broken down by the component of the forces it comes from.
//
// The force f and the moment m of each grid point, given in its displacement system CD, are brought to the basic
// system, F = R·f and M = R·m (R the CD-to-basic rotation of the snapshot); with (x, y, z) the position of the point
// in the basic system, the six basic components of the forces of the points (rows FX, FY, FZ, MX, MY, MZ) give the
// six components of the resultant (columns T1, T2, T3, R1, R2, R3):
//     FX: T1 = Σ Fx,  R2 = Σ z·Fx,  R3 = −Σ y·Fx
//     FY: T2 = Σ Fy,  R1 = −Σ z·Fy, R3 = Σ x·Fy
//     FZ: T3 = Σ Fz,  R1 = Σ y·Fz,  R2 = −Σ x·Fz
//     MX: R1 = Σ Mx;  MY: R2 = Σ My;  MZ: R3 = Σ Mz
// (the moment of F about the origin is r × F); the other terms are zero. The totals are the sums of the columns. A
// scalar point and a row of a point the model does not define give nothing.
struct NodalResultant
{
    std::array<double, 36> contributions{}; // row by row: the row of a basic component, the column of the resultant
    std::array<double, 6> totals{};
};

// The resultants of the nodal tables of one model: the positions and the rotations of its grid points read once, and
// those of the auxiliary points of its fasteners when it asks for them (Parameter FastenerAuxiliaryPoints; in the basic
// system, src/api/FastenerAuxiliaryPoints.hpp). Thread-safety: immutable once built. Ownership: copies what it reads.
class NodalResultants
{
public:
    explicit NodalResultants(const input::ModelSnapshot& snapshot);

    // The resultant of the rows of a table: an ID, a point type (1 grid point, 2 scalar point) and six values each.
    [[nodiscard]] NodalResultant of(std::span<const std::int32_t> ids, std::span<const std::int8_t> pointTypes,
                                    std::span<const double> values) const;

private:
    struct Point
    {
        base::Vec3 position;
        base::Mat3 rotation; // CD to basic
    };
    std::unordered_map<std::int32_t, Point> m_points;
};

// The resultant of a table of the solver.
[[nodiscard]] NodalResultant nodalResultantOf(const input::ModelSnapshot& snapshot,
                                              const output::NodalResultTable& table);

} // namespace oos::api
