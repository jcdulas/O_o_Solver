#pragma once

#include <cstdint>
#include <optional>
#include <string_view>

namespace oos::input
{

// How a model's element offsets behave (the OffsetDefinition parameter of the ModelParams card): the shell ZOFFS of
// ShellQuad4, ShellQuad4Drilling, ShellTria3, ShellTria3Drilling, ShellQuad8, ShellTria6 and the WA, WB of Bar2 and
// Beam2. The stiffness is the same in the three values O_o_Solver takes: the ZOFFS of a ShellQuad4, ShellTria3,
// ShellQuad8 or ShellTria6 is along the director of each grid point (the normal it shares with the neighbouring shells
// on a smooth surface, the element normal on a flat one), that of a ShellQuad4Drilling or a ShellTria3Drilling, which
// have no directors, along the element normal; a bar's or beam's offsets are fixed. The mass of an offset element is
// on its offset under every value (carriesMassOnOffsets). They differ by where the element loads of an offset element
// act and by its differential stiffness:
//
// - ElementOffsets (ElemOffsetsOnly, the default). The offsets act on the stiffness and the mass only: the element
//   loads (pressure: ShellPressureLoad, FacePressureLoad; and the distributed loads
//   BeamDistributedLoad of a bar or beam, applied at the grid points' positions) are computed as on the offset (a
//   bar's between its offset ends, a shell's on its reference plane) and carried to the grid points by the rotation of
//   the frames alone, without the rigid offset. The differential stiffness of an offset bar or beam goes through its
//   offsets, as the stiffness does, with the turning of the offsets (elements/bars_beams/BeamDifferential); none is
//   formed for an offset shell, so one in a buckling analysis is refused, naming ElemOffsetZ.
// - LargeRotationOffsets (LoadRecoveryOffsets): the loads and the differential stiffness go through the rigid
//   offset, as the stiffness and the mass do (the differential stiffness of an offset shell is the element's carried
//   through the offset, without a term for the offset itself; that of a bar or beam has the term of its offsets). The
//   offset direction of a shell under this value is its normal at the grid points, the direction of the shells with
//   directors; it is refused on a ShellQuad4Drilling or a ShellTria3Drilling with a ZOFFS, naming ElemOffsetZ.
// - ElementZ (ElemOffsetZ): as LoadRecoveryOffsets, for every shell. The element z direction it names is that of the
//   directors where the surface is flat. On a curved one it would turn the elements that meet at a grid point by the
//   rotation about its normal (docs/shell-quad4-formulation.md, section 11), and the directors are kept.
//
// The other OffsetDefinition values (NoOffsetDifference, NoThermalOffsets, NoTemperatureGradientOffsets, NoMassOffsets,
// NoDampingOffsets) turn off parts of the differential stiffness, thermal loads or mass of LoadRecoveryOffsets that
// O_o_Solver does not form apart: refused.
enum class OffsetDefinition : std::uint8_t
{
    ElementOffsets,
    LargeRotationOffsets,
    ElementZ
};

// Whether the mass of an offset element is on its offset rather than at its grid points: under every definition. The
// mass is not a load applied to the element, which the definition places, but the inertia of its material, which is
// where the offset puts it: carried to the grid points by the rotations alone, it lost the products of the mass by
// the offset, and the first frequencies of a free plate offset by twice its thickness fell by a half, those of a bar
// offset by the depth of its section by up to 7 %, and the weight of a cylinder offset outward was that of the
// cylinder of its grid points.
[[nodiscard]] constexpr bool carriesMassOnOffsets(OffsetDefinition /*definition*/) noexcept
{
    return true;
}

// Whether the element loads of an offset element (pressure: ShellPressureLoad, FacePressureLoad;
// BeamDistributedLoad on a bar or beam) act through its offset (LoadRecoveryOffsets, ElemOffsetZ) rather than at its
// grid points (ElemOffsetsOnly), and whether the differential stiffness of an offset shell is formed (under
// ElemOffsetsOnly it is refused).
[[nodiscard]] constexpr bool carriesLoadsOnOffsets(OffsetDefinition definition) noexcept
{
    return definition != OffsetDefinition::ElementOffsets;
}

// The thermal loads and those of the element deformations go through the offset under every definition. They are
// not loads applied to the element, which the definition places, but K d of its free deformation d: with the
// stiffness Tᵀ K T of the offset element they are Tᵀ K d, and an element free to expand has no stress. Carried by
// the rotations alone they would bend it (a free plate under a rise ΔT by the curvature 12 α ΔT ZOFFS / t²).
inline constexpr bool THERMAL_LOADS_ON_OFFSETS = true;

// The ModelParams OffsetDefinition value of a definition ("ElemOffsetsOnly", "LoadRecoveryOffsets", "ElemOffsetZ").
[[nodiscard]] std::string_view offsetDefinitionName(OffsetDefinition definition) noexcept;

// The definition a ModelParams OffsetDefinition value names (case-sensitive; surrounding blanks ignored);
// nothing for a value O_o_Solver does not take (the other OffsetDefinition values, or a misspelt one).
[[nodiscard]] std::optional<OffsetDefinition> offsetDefinitionOf(std::string_view value) noexcept;

} // namespace oos::input
