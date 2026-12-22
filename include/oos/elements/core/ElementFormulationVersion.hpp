#pragma once

#include <cstdint>

namespace oos::elements
{

// The version of the element formulations: what the facets of every ElementFamily compute from a
// given input (stiffness, mass, differential stiffness, pressure, line and thermal loads). What is kept beyond a run
// and was computed from them carries it, so that a result of another formulation is never reused: the key of the
// condensation cache (reduction::CacheKey::elementFormulation: K*, the reduced mass, the condensed load patterns and
// the rigid-body mass properties of a unit all come from its elements' matrices and loads). O_o_Model's revision
// stamps and the solver's version text see the model and the release, not a change of a formulation between two
// builds of one release: without this number, a cache filled before such a change keeps the old K*.
//
// Increase it in the commit that changes, for some input, a matrix or a load any element computes (a formulation, a
// node order, an integration rule, a default, a tolerance that decides a branch), and record it in the history below;
// ElementFormulationVersionTest's fingerprint of a few element matrices is the tripwire that fails when they change
// and this number does not.
//
// History:
// - 1: the first formulations (never written in a cache file, whose format 3 had no such field);
// - 2: the warped ShellQuad4 on its corrected in-plane field; a ShellTria3 with tied shortest edges takes the median
//   by the basic position of the edge's middle;
// - 3: the mass of offset shells, bars and beams at their grid points by default, under ModelParams OffsetDefinition
//   ElemOffsetsOnly (on the offsets under LoadRecoveryOffsets and ElemOffsetZ, as every formulation before);
// - 4: the thermal, pressure and BeamDistributedLoad loads of offset shells, bars and beams at their grid points under
//   ElemOffsetsOnly, the default (through the offsets under LoadRecoveryOffsets and ElemOffsetZ);
// - 5: a Beam2 on a BeamShapeProp has its axis at the shear centre of its section and its neutral axis offset from
//   it; a BeamProp's N1, N2 and M1, M2 taken (refused before);
// - 6: the ShellQuad4 and ShellTria3 of NASTRAN-95 (their former formulations kept for the ShellQuad4Drilling and
//   ShellTria3Drilling only); the ShellQuad8 and ShellTria6 (MindlinShell); the defaults of the SolidHexa of 8 and
//   20 grid points and of the SolidPenta of 6; the fasteners; the warped ShellQuad4Drilling formed flat in its mean
//   plane and joined to its grid points by rigid offsets;
// - 7: the ShellQuad4 of docs/shell-quad4-formulation.md and the ShellTria3 of docs/shell-tria3-formulation.md
//   (enhanced strains, a stabilised rotation about the normal, the rotary inertia in the coupled mass, no transverse
//   shear flexibility without a shear material);
// - 8: the ShellTria3 on the director kinematics of the ShellQuad4; the normals of the grid points shared between
//   the ShellQuad4 and ShellTria3 (PARAM ShellNormalAngle); their drilling factor from PARAM ShellDrillingStiffness
//   (1e-4 by default, 4e-4 before); the thermal loads of a dilatation as the loads of the homothety of the element;
// - 9: the ShellQuad8 and ShellTria6 of docs/shell-quad8-tria6-formulation.md: the normals of the grid points and the
//   drilling factor of the ShellQuad4 and ShellTria3 (the normals of the four cards grouped in direction), the tied
//   transverse shears and membrane strains of the ShellTria6 with the seven-point rule, the thermal loads of a
//   dilatation as the loads of the homothety; the x axis of a ShellQuad8 along its edge G1-G2;
// - 10: a Fastener or a Weld on a grid point or on a side of the shell it pierces reads the rotation of the sheet
//   from the shell elements all around the point (FastenerPiercingTable::patchGrids), not from the pierced element
//   alone; the default y-axis of a fastener along a basic axis no longer depends on round-off (FASTENER_AXIS_TIE);
//   the diagonal of the mass of a shell carried to the displacement systems is not negative;
// - 11: a Fastener, and a Weld of the forms PartPatch and ElemPatch, is tied to the shells over the square of the
//   area of its cross-section (input/tables/PiercingFootprint.hpp): in the ClassicFormulation the shell is read at
//   the four corners of the square, each on the element it falls on, in place of the grid points of the pierced
//   element; in the MixedHybridFormulation (every fastener and weld that pierces a shell) by the mean of the motion
//   of the shells over the square, not at the point alone. In the ClassicFormulation the piercing point of a
//   Fastener or a Weld takes the rotation of the shell about the axes of its plane (the rotations of the grid
//   points, by the shape functions), not the slope of the sheet between its grid points; its rotation about the
//   normal is still that of the translations around it;
// - 12: the thermal loads of an offset ShellQuad4 or ShellTria3 at their grid points under ElemOffsetsOnly, as those
//   of every other family since 4 (through the offset before, whatever OffsetDefinition); a laminate rigid in
//   transverse shear in a direction only when every one of its plies is, a ply with a blank G1Z or G2Z adding no
//   shear flexibility (one such ply made the laminate rigid before); a ShellQuad8 or ShellTria6 without shear
//   material on the in-plane shear modulus of its bending material in the material axes (the term of the element
//   axes before, which turned with the element);
// - 13: the lumped mass of a Bar2 is two point masses, without the rotary inertia ρ·I1, ρ·I2 of its section, and that
//   of a Beam2 two point masses with the polar inertia ρ·(I1 + I2) of its section alone (both inertias kept in the
//   coupled masses);
// - 14: the stiffness of the 10-node SolidTetra with the eight-point rule of positive weights (another matrix with
//   curved edges); the differential stiffness of the bars and beams with the moments, the shear forces, the torque
//   and the Wagner effect of the preload and with their offsets, and that of the solids and of the quadrilateral and
//   six-node shells with the stresses of their integration points in place of those of their centre;
// - 15: the offset of a ShellQuad4 or a ShellTria3 along the directors of its grid points, its reference surface moved
//   with it (along the element normal before, the surface left at the grid points: a curved shell then sheared its
//   membranes by the rotations about its normals); the mass and the pressure loads of an offset ShellQuad8 or
//   ShellTria6 on the surface of its grid points under ElemOffsetsOnly (on the offset surface before, whose area is
//   another one); the free dilatation of the four shells about their grid points; the skin of the solids of the
//   MixedHybridFormulation whose faces are quadrilaterals, its mesh lines ended at the folds they cross (smooth
//   across them before, between quadrilaterals only), and the rows of a RigidInterpolation on these solids, read over
//   their faces (at their grid points before);
// - 16: the shells of the MixedHybridFormulation: the bending and kink measures of their differential stiffness on
//   the director of the shell, whose products with the tangents are the shear (on the normal of the deformed surface
//   before, the shear added linearly); and, changed in version 0.10.3 without raising this number, their section law
//   on a curved surface formed about the middle of their material and the remainder of the membrane-bending coupling
//   of their sections kept in their stiffness, thermal loads and differential stiffness.
inline constexpr std::uint32_t ELEMENT_FORMULATION_VERSION = 16;

} // namespace oos::elements
