#pragma once

#include "oos/aero/splines/SurfaceSpline.hpp"
#include "oos/base/memory/MemoryBudget.hpp"

#include <array>
#include <cstddef>
#include <span>

namespace oos::aero
{

// The finite plate spline of AeroSurfaceSpline and AeroSurfaceSplineBoxList (method FiniteSurfaceSpline), after Appa,
// "Finite-surface spline", Journal of Aircraft 26 (1989) 495: the deflection normal to the plane of a panel is that of
// a rectangular plate of finite extent, cut into elements laid over the structural points (not the elements of the
// structure), which passes through those points, or is tied to them by springs of flexibility DZ, and is free
// everywhere else. Of all the deflections the mesh can take, it is the one of least bending energy
//     U = ½ ∫ (w_xx² + 2·w_xy² + w_yy²) dA,
// the energy of a plate of unit stiffness without the Poisson coupling: the functional the infinite plate spline
// (SurfaceSpline) minimises over the whole plane, here over a rectangle.
//
// The element is the rectangle of Bogner, Fox and Schmit ("The generation of interelement compatible stiffness and
// mass matrices by the use of interpolation formulas", Proc. Conf. Matrix Methods in Structural Mechanics, 1965): the
// bicubic Hermite element, four values a corner (w, w_x, w_y, w_xy), whose deflection and slopes are continuous from
// one element to the next. Its shape functions are products of the cubic Hermite functions H of each variable, so its
// stiffness is made of three matrices of one variable (Przemieniecki, Theory of Matrix Structural Analysis, 1968: the
// stiffness, geometric stiffness and consistent mass matrices of a beam),
//     A = ∫ H''·H''ᵀ,  B = ∫ H'·H'ᵀ,  C = ∫ H·Hᵀ:   K = A_x ⊗ C_y + 2·B_x ⊗ B_y + C_x ⊗ A_y.
//
// With N the shape functions at the structural points and u their deflections, the plate solves
//     [K Nᵀ; N −DZ·I]·[q; λ] = [0; u]
// (λ the forces of the points on the plate), and the deflection and slope at a target are those of its element. K has
// the three rigid motions of the plane as its only motions without energy, so three points not on a line make the
// system regular, and a plane is carried exactly. The plate covers the rectangle of the structural points and of the
// targets, widened by MARGIN_RATIO of its sides.
//
// Cost: a dense system of 4·(countX + 1)·(countY + 1) + points unknowns, factored once.
//
// Thread-safety: stateless.
class FinitePlateSpline
{
public:
    // The elements of the plate along x and y.
    struct Mesh
    {
        std::size_t countX = DEFAULT_ELEMENT_COUNT;
        std::size_t countY = DEFAULT_ELEMENT_COUNT;
    };
    // The elements along a side when the card gives none.
    static constexpr std::size_t DEFAULT_ELEMENT_COUNT = 10;
    // The plate goes beyond the rectangle of the points and of the targets by this share of each side.
    static constexpr double MARGIN_RATIO = 0.05;

    // The deflection and its slope ∂w/∂x at each target for a unit displacement of each structural point, as
    // SurfaceSpline::interpolate gives them. Throws SolverError when the points do not hold the plate (fewer than
    // three, or on a line), std::invalid_argument for a mesh without an element.
    [[nodiscard]] static SurfaceSpline::Interpolation interpolate(std::span<const std::array<double, 2>> points,
                                                                  double dz,
                                                                  std::span<const std::array<double, 2>> targets,
                                                                  const Mesh& mesh, base::MemoryBudget& budget);
};

} // namespace oos::aero
