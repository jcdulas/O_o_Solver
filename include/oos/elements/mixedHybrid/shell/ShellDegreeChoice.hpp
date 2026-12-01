#pragma once

#include "oos/elements/mixedHybrid/shell/ShellElementData.hpp"

#include <cstddef>

namespace oos::elements::mixedHybrid
{

// The shape indicator can flag distortion but cannot estimate the error in the solution on an affine cell.
// Auto therefore starts with cubic displacements, including cubic traces across shared edges. This also gives
// the quadratic edge rotation required by a rigid rotation of a conic edge.
//
// The departure of an element measures that distance on its surface alone: with A the affine map of its corners (for
// a quadrilateral the map through the mean of its corners whose two directions are the means of its opposite sides;
// for a triangle the flat triangle of its corners), it is the largest distance |X − A| at the corners, at the middles
// of the edges and at the centre, over the square root of the area of A. It is zero for a flat parallelogram and for
// a flat triangle, |c| / √area for a quadrilateral with straight edges whose bilinear term is c (a quarter of
// X0 − X1 + X2 − X3: for a trapezoid of parallel sides a and b as high as it is wide, |a − b| / (2 (a + b))), and
// about the sagitta of the element over its size for a curved one (an eighth of the angle it subtends). It does not
// change with the size of the element nor with a rigid motion.
//
// The departure above which a cell takes the enriched degree: 0.20, a trapezoid whose parallel sides are in a ratio
// of 2.3. It was 0.05 on the cells that are not thin and curved (0.20 on those already), which put at degree 4 most
// quadrilaterals of a mesh whose grid points are moved by 0.3 of a cell, for nothing: measured on 8 x 8 such cells
// against 16 x 16 regular cells of degree 4, a displacement of the membrane of Cook is off by 0.068 % at degree 3,
// 0.026 % at degree 4, and by 0.070 % with the 35 cells of 64 that a limit of 0.10 enriches (the error is at the
// corner of the panel, not in the distorted cells); on a clamped plate under pressure and on the twisted beam the
// cubic cells are within 0.011 % whatever the distortion, and the limit of 0.05 enriched 52 and 58 cells of 64.
// What pays is the row of thin curved cells along the outline: on the pinched cylinder (8 x 8 triangles) the 30
// cells of that row take the error from 3.2 % at degree 3 to 0.85 %, against 0.82 % with every cell at degree 4,
// and on the roof of Scordelis and Lo from 0.26 % to 0.18 % against 0.17 %.
//
// layerQuadrilateralSize, layerTriangleSize: a cell with transverse shear on a side of the outline where an edge
// layer forms (a side whose grid points hold no rotation: a soft support, a free side) takes the enriched degree when
// its size, the square root of its area, is larger than this many thicknesses. The layer is as wide as the
// thickness, and a cubic cell larger than it misses it. Measured on a square plate under pressure, softly supported,
// against cells of degree 4 with a row one thickness wide along the sides, at a thickness of a twentieth of the
// side; the error of the central deflection at degree 3, at degree 4, by the size of the cells in thicknesses:
//   quadrilaterals   2.5: 0.26 %, 0.042 %    1.25: 0.022 %, 0.001 %    0.83: 0.003 %, 0.000 %
//   triangles       1.77: 0.63 %, 0.15 %     0.88: 0.136 %, 0.011 %    0.59: 0.042 %, 0.001 %    0.44: 0.016 %
// and the outline row alone at degree 4 gives the error of degree 4 everywhere (0.042 % with 28 quadrilaterals of
// 64). The limits keep a cubic cell under 0.05 %: a triangle misses the layer down to a smaller size than a
// quadrilateral. Free sides behave the same on errors of 0.01 to 0.05 %. With hard supports (the rotation about the
// normal of the side held), clamped sides and symmetry planes there is no layer and every degree is exact to 1e-5:
// the row would cost half as much time again for nothing, hence the sides.
struct ShellDegreeChoice
{
    std::size_t baseDegree = 3;
    std::size_t enrichedDegree = 4;
    double enrichmentDeparture = 0.20;
    double layerQuadrilateralSize = 1.5;
    double layerTriangleSize = 0.6;
};

// Distances from the affine map, sampled on the same surface. The normal distance is the sagitta in length units.
struct ShellShapeDeparture
{
    double relative;
    double normal;
    double size; // square root of the affine area
};

[[nodiscard]] ShellShapeDeparture shellShapeDeparture(std::size_t cornerCount, const SurfaceAt& surface);

// Enrich for in-plane distortion or for curvature whose sagitta exceeds the local thickness.
// `onBoundary`: the cell has a side on the outline. `onLayerSide`: it has transverse shear, one of these sides
// holds no rotation and it is larger than the layer (ShellDegreeChoice::layerQuadrilateralSize, layerTriangleSize).
[[nodiscard]] std::size_t chooseShellDegree(const ShellShapeDeparture& departure, double thickness,
                                            const ShellDegreeChoice& choice, bool onBoundary = false,
                                            bool onLayerSide = false);

} // namespace oos::elements::mixedHybrid
