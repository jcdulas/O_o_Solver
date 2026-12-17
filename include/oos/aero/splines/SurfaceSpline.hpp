#pragma once

#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/dense/DenseLu.hpp"
#include "oos/linalg/dense/DenseMatrix.hpp"

#include <array>
#include <memory>
#include <span>
#include <vector>

namespace oos::aero
{

// The infinite plate spline (IPS) of AeroSurfaceSpline and AeroSurfaceSplineBoxList (Harder & Desmarais, "Interpolation
// using surface splines", J. Aircraft 9 (1972) 189; the surface spline of Rodden, Harder & Bellinger, NASA CR-3094,
// 1979): the deflection normal to the plane of a panel is that of an infinite plate loaded by point forces P_i at the
// structural points,
//     w(x, y) = a0 + a1 x + a2 y + Σ_i P_i K(r_i),    K(r) = r² ln r² / (16π D),    r_i the distance to point i,
// with the forces in equilibrium (Σ P_i = Σ x_i P_i = Σ y_i P_i = 0) and the plate attached to the structure by springs
// of flexibility DZ (AeroSurfaceSpline DZ, 0: the plate passes through every point): a0 + a1 x_j + a2 y_j + Σ_i K_ji
// P_i + DZ P_j = u_j. D = 1, as in NASA CR-3094: the interpolation does not depend on it when DZ = 0, and DZ is a
// flexibility relative to it. The polynomial part holds the rigid motions (a plunge and the rotations about x and y),
// which the spline reproduces exactly, whatever DZ. TPS (the thin plate spline of METH) has the same kernel up to a
// factor, so the same interpolation.
//
// The radial interpolation of AeroSurfaceSplineBoxList (method RigidSurfaceSpline, the radial interpolation spline) is
// the same system with another function of the distance in place of K: a function of Wendland ("Piecewise polynomial,
// positive definite and compactly supported radial functions of minimal degree", Advances in Computational
// Mathematics 4 (1995) 389), which vanishes beyond a radius R, the core radius of the card. With ρ = r / R < 1,
//     WendlandFunction0: φ(ρ) = (1 − ρ)²,          continuous, its slope broken at the structural points;
//     WendlandFunction2: φ(ρ) = (1 − ρ)⁴·(4ρ + 1), twice continuously differentiable.
// A structural point then acts on the boxes within R of it only; the polynomial part still carries the rigid motions
// to every box. That the polynomial part is kept, as for the plate, is a choice of this solver.
//
// Thread-safety: stateless.
class SurfaceSpline
{
public:
    // The deflection and its slope ∂w/∂x at each target point (x, y) for a unit displacement of each structural point:
    // plunge (targets × points) and slope (targets × points), w_target = Σ_i plunge(t, i) u_i. Throws SolverError when
    // the points are fewer than three or all on a line (the plane of the spline is then undetermined).
    struct Interpolation
    {
        linalg::DenseMatrix plunge;
        linalg::DenseMatrix slope;
    };
    // The function of the distance between two points the spline is made of: the plate's, or a Wendland function of
    // radius `radius`.
    enum class KernelKind : std::uint8_t
    {
        Plate,
        Wendland0,
        Wendland2
    };
    struct Kernel
    {
        KernelKind kind = KernelKind::Plate;
        double radius = 0.0; // of a Wendland function; not read for the plate

        // The function for a squared distance, and its derivative along x for the offset (dx, dy) (0 at no distance).
        [[nodiscard]] double value(double rSquared) const;
        [[nodiscard]] double slope(double dx, double dy) const;
    };
    struct Geometry
    {
        std::vector<std::array<double, 2>> points, targets;
        std::unique_ptr<linalg::DenseLu> factor;
        linalg::DenseMatrix coefficients;
        [[nodiscard]] Interpolation derivative(std::span<const std::array<double, 2>> velocities,
                                               base::MemoryBudget& budget) const;
    };
    // The plate spline.
    [[nodiscard]] static Interpolation interpolate(std::span<const std::array<double, 2>> points, double dz,
                                                   std::span<const std::array<double, 2>> targets,
                                                   base::MemoryBudget& budget, Geometry* keep = nullptr);
    // The same with the function of the distance `kernel`. `keep` (the geometry a shape derivative reads) is for the
    // plate's function only: std::invalid_argument with another one.
    [[nodiscard]] static Interpolation interpolate(std::span<const std::array<double, 2>> points, double dz,
                                                   std::span<const std::array<double, 2>> targets,
                                                   base::MemoryBudget& budget, Geometry* keep, const Kernel& kernel);

    // Whether the points lie on a line (or are fewer than two apart): the plane of a spline through them is then
    // undetermined.
    [[nodiscard]] static bool areOnALine(std::span<const std::array<double, 2>> points);
    // K(r) for r² (0 at r = 0, its limit) and ∂K/∂x for the offset (dx, dy).
    [[nodiscard]] static double kernel(double rSquared);
    [[nodiscard]] static double kernelSlope(double dx, double dy);
};

} // namespace oos::aero
