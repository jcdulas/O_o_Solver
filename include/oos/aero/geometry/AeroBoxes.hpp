#pragma once

#include "oos/aero/geometry/AeroBodies.hpp"
#include "oos/aero/geometry/AeroReference.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>
#include <span>

namespace oos::aero
{

// The steady method the boxes of a model are laid out for: the doublet lattice below Mach 1 (DoubletLatticeSteady),
// the panels of constant pressure above (ConstantPressurePanels). The two read the same boxes with their control and
// force points at different places, so a set of boxes serves one regime: a run with Mach numbers on both sides of 1
// lays the boxes of its model out twice.
enum class FlowRegime
{
    Subsonic,
    Supersonic
};

// The regime of a Mach number (Mach 1 itself belongs to neither: the analyses refuse it).
[[nodiscard]] constexpr FlowRegime flowRegimeOf(double mach) noexcept
{
    return mach > 1.0 ? FlowRegime::Supersonic : FlowRegime::Subsonic;
}

// One box of the doublet-lattice method in the aerodynamic frame (Albano & Rodden, AIAA J. 7 (1969) 279): the lifting
// element is a line of doublets on the quarter chord of the box, from `boundStart` to `boundEnd` (at zero frequency the
// horseshoe vortex of the vortex-lattice method, Hedman 1966), the boundary condition is met at the control point at
// three quarters of the chord at mid span, and the pressure acts at the force point, the middle of the quarter-chord
// line. The quarter-chord line runs in the direction of n × x (x the flow), so that a positive pressure coefficient Δcp
// (lower minus upper surface) lifts the box along its normal n.
//
// In the supersonic regime the box is a panel of constant pressure (ConstantPressurePanels) between its four corners:
// the boundary condition is met at 95 % of the chord at mid span and the pressure acts at the middle of that chord,
// the center of the box; `boundStart` and `boundEnd` are then the middles of its two sides, the line of that force
// (SupersonicBodies takes the images of the box in the tubes of the bodies from it).
struct AeroBox
{
    std::int32_t id = 0;
    // The corners: the leading and the trailing edge on one side (`Start`, the inboard side of the panel), then on the
    // other (`End`). The two sides are along the flow. The boxes of the bodies have none.
    base::Vec3 leadingStart;
    base::Vec3 trailingStart;
    base::Vec3 leadingEnd;
    base::Vec3 trailingEnd;
    base::Vec3 boundStart;
    base::Vec3 boundEnd;
    base::Vec3 controlPoint;
    base::Vec3 forcePoint;
    base::Vec3 center; // the aerodynamic grid point of the box (the average of its corners), where the splines move it
    base::Vec3 normal;
    double area = 0.0;
    double chord = 0.0; // along the flow at mid span
    // The interference group of its panel (0 when the panel gives none): boxes and bodies of different groups do not
    // act on each other (the convention of the interference group of NASTRAN-95, NASA's open-source release).
    std::int32_t groupId = 0;
};

// The boxes of the AeroLiftingPanel1 panels of a model (aeroBoxesTable, aeroPanelsTable), in the
// aerodynamic frame of the AeroStaticParams and in the order O_o_Model gives them (by panel, then span strip, then
// chordwise), the order of the aerodynamic j set.
//
// The slender bodies of the model (AeroBodies) follow the lifting boxes as boxes of their own, one per degree of
// freedom of each slender element (its motion along z, or along y): the normal is that direction, the center, the
// control point and the force point are the middle of the element on the axis, the area is 1 and the chord the length
// of the element. With these, what moves the boxes (the splines, the trim variables) and what carries their loads
// reads a body as it reads a wing: the "pressure" of such a box is the normalwash of its element, and its force comes
// from the forces of the slender body theory (SlenderBodyTheory::forceTerms). A body that moves along z and y has two
// boxes of the same ID, the element's.
//
// The interference elements of the bodies whose interference is computed (AeroBody::hasInterference) follow, one box
// per element and direction (AeroBodies::interferenceDofs()), with the IDs after those of the slender elements of
// their body: the "pressure" of such a box is the strength of its doublets (BodyInterference), an unknown of the
// lattice. It has no normal (the zero vector), an area of 1 and the length of the element as its chord: nothing moves
// it, no spline takes it, and it carries no load of its own.
//
// Thread-safety: immutable. Ownership: owns its boxes (budgeted: one per box of the model).
class AeroBoxes
{
public:
    // The boxes laid out for a regime. Throws SolverError when the snapshot has no boxes table or a panel has no
    // boxes (an AeroFactorList missing), what AeroBodies throws, in the supersonic regime for a box whose sides are
    // not along the flow or that has no span, and UnsupportedCardError
    // for a panel other than AeroLiftingPanel1 and AeroBody2 (AeroMachBoxPanel3 Mach boxes, AeroStripPanel4 and
    // AeroPistonPanel5 strips: not supported yet).
    AeroBoxes(const input::ModelSnapshot& snapshot, const AeroReference& reference, base::MemoryBudget& budget,
              FlowRegime regime = FlowRegime::Subsonic);
    // From given boxes (tests, and the image models of the symmetry checks).
    AeroBoxes(std::span<const AeroBox> boxes, base::MemoryBudget& budget, FlowRegime regime = FlowRegime::Subsonic);

    [[nodiscard]] FlowRegime regime() const noexcept { return m_regime; }

    [[nodiscard]] std::size_t size() const noexcept { return m_boxes.size(); }
    [[nodiscard]] const AeroBox& operator[](std::size_t i) const noexcept { return m_boxes[i]; }
    [[nodiscard]] std::span<const AeroBox> boxes() const noexcept { return m_boxes.span(); }
    // The place of box `id` (the first of the two of an element of a body that moves along z and y), or nothing.
    [[nodiscard]] std::optional<std::size_t> find(std::int32_t id) const;
    // The places of every box of ID `id`: one, or the two degrees of freedom of an element of such a body.
    [[nodiscard]] std::vector<std::size_t> findAll(std::int32_t id) const;

    // The lifting boxes come first: their number; the boxes after them are the slender degrees of freedom, in the
    // order of AeroBodies::dofs(), then the interference elements, in the order of AeroBodies::interferenceDofs().
    [[nodiscard]] std::size_t liftingCount() const noexcept { return m_liftingCount; }
    [[nodiscard]] std::size_t firstInterferenceBox() const noexcept
    {
        return m_liftingCount + m_bodies.dofs().size();
    }
    [[nodiscard]] bool hasBodies() const noexcept { return !m_bodies.isEmpty(); }
    [[nodiscard]] const AeroBodies& bodies() const noexcept { return m_bodies; }
    [[nodiscard]] bool isSlenderDof(std::size_t box) const noexcept
    {
        return box >= m_liftingCount && box < firstInterferenceBox();
    }
    [[nodiscard]] bool isInterferenceDof(std::size_t box) const noexcept { return box >= firstInterferenceBox(); }
    // The interference element of a box that is one (isInterferenceDof).
    [[nodiscard]] const InterferenceDof& interferenceDofOf(std::size_t box) const noexcept
    {
        return m_bodies.interferenceDofs()[box - firstInterferenceBox()];
    }
    // The degree of freedom of a box that is one (isSlenderDof).
    [[nodiscard]] const SlenderDof& slenderDofOf(std::size_t box) const noexcept
    {
        return m_bodies.dofs()[box - m_liftingCount];
    }
    // The area of the element of a box that is a slender degree of freedom (isSlenderDof) seen along its motion: its
    // length times the width 2a of its section when it moves along z, its height 2·AR·a along y (a the half-width of
    // the element, the mean of those at its ends). A pressure coefficient given on the element acts on it.
    [[nodiscard]] double projectedAreaOf(std::size_t box) const noexcept;

private:
    base::BudgetedBuffer<AeroBox> m_boxes;
    std::size_t m_liftingCount = 0;
    AeroBodies m_bodies;
    FlowRegime m_regime = FlowRegime::Subsonic;
};

} // namespace oos::aero
