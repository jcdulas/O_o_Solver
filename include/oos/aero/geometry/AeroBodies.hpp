#pragma once

#include "oos/aero/geometry/AeroReference.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace oos::aero
{

// A slender body of the aerodynamic model (AeroBody2 with its AeroBodyProp2): an axis along the flow from its nose,
// cut into slender elements, with the half-width of its section at each cut. The section is an ellipse of half-width
// a and half-height AR·a. The body moves along z, along y, or both (the orientation of its property).
struct AeroBody
{
    std::int32_t id = 0;      // the AeroBody2, and the ID of its first slender element (they follow from it)
    std::int32_t groupId = 0; // its interference group
    bool movesAlongZ = true;
    bool movesAlongY = false;
    base::Vec3 nose; // in the aerodynamic frame
    double aspectRatio = 1.0;
    std::vector<double> stations;   // x of the ends of its slender elements, aerodynamic frame (one more than them)
    std::vector<double> halfWidths; // at the stations
    // The interference tube of the body, which carries the effect of the lifting surfaces of its group on it: a
    // cylinder about the axis cut into interference elements, whose section is an ellipse of the aspect ratio of the
    // body, with the half-width of each and the angles (radians) of the points of its mid section where the flow
    // through it is read: the point of the angle θ is at (a·cos θ, AR·a·sin θ) from the axis. Empty without
    // interference elements.
    std::vector<double> tubeStations;            // x of the ends of the interference elements (one more than them)
    std::vector<double> tubeRadii;               // per interference element: its half-width
    std::vector<std::vector<double>> tubeAngles; // per interference element

    [[nodiscard]] std::size_t elementCount() const noexcept { return stations.size() - 1; }
    [[nodiscard]] std::size_t tubeElementCount() const noexcept
    {
        return tubeStations.empty() ? 0 : tubeStations.size() - 1;
    }
    // Whether the interference of the lifting surfaces on the body is computed: a tube with its elements and their
    // angles.
    [[nodiscard]] bool hasInterference() const noexcept { return isTubeComputed; }
    bool isTubeComputed = false;
    // The half-width of a slender element: the mean of those at its two ends.
    [[nodiscard]] double halfWidthOf(std::size_t element) const noexcept
    {
        return 0.5 * (halfWidths[element] + halfWidths[element + 1]);
    }
    // The slender element whose length holds the station x (the first or the last one beyond the body).
    [[nodiscard]] std::size_t elementAt(double x) const noexcept;
    // The interference element whose length holds the station x, or nothing ahead of the tube and behind it.
    [[nodiscard]] std::optional<std::size_t> tubeElementAt(double x) const noexcept;
};

// One degree of freedom of the interference tubes: the element `element` of the tube of the body `body`, for the flow
// through it along z, or along y.
struct InterferenceDof
{
    std::size_t body = 0;
    std::size_t element = 0;
    bool isAlongY = false;
};

// One degree of freedom of the slender bodies: the element `element` of the body `body` moving along z, or along y.
struct SlenderDof
{
    std::size_t body = 0;
    std::size_t element = 0;
    bool isAlongY = false;
};

// The slender bodies of a model, from O_o_Model's aeroPanelsTable (the AeroBody2 rows: nose, length, divisions) and
// the card tables of AeroBodyProp2 (orientation, width, aspect ratio, the lists of half-widths and of angles) and
// AeroFactorList. The elements are equal divisions of the length, or those of a list of fractions of it; the
// half-widths are the width of the property, or a list with one value at each end of the elements. The interference
// tube is cut the same way by its own count or list; its half-width is the width of the property, or the mean of the
// two values of a list at the ends of each element; the angles of an element are those of the list (degrees) whose
// range of elements, counted from 1, holds it.
//
// Thread-safety: immutable. Ownership: owns its bodies (bounded by the AeroBody2 cards).
class AeroBodies
{
public:
    AeroBodies() = default;
    // Throws SolverError for a body without its property or its lists among the tables of the snapshot, with fewer
    // than two slender elements, whose list of half-widths has not one value at each end of its elements, or whose
    // aspect ratio is not positive.
    AeroBodies(const input::ModelSnapshot& snapshot, const AeroReference& reference);

    [[nodiscard]] bool isEmpty() const noexcept { return m_bodies.empty(); }
    [[nodiscard]] const std::vector<AeroBody>& bodies() const noexcept { return m_bodies; }
    // The degrees of freedom, by body: its elements along z, then its elements along y.
    [[nodiscard]] const std::vector<SlenderDof>& dofs() const noexcept { return m_dofs; }
    [[nodiscard]] const AeroBody& bodyOf(const SlenderDof& dof) const noexcept { return m_bodies[dof.body]; }
    // The degrees of freedom of the interference tubes that are computed, by body: its elements along z, then along
    // y.
    [[nodiscard]] const std::vector<InterferenceDof>& interferenceDofs() const noexcept { return m_interferenceDofs; }
    // The slender degree of freedom of the body `body` at the station x in the direction asked for (a position in
    // dofs()), or nothing when the body does not move that way.
    [[nodiscard]] std::optional<std::size_t> slenderDofAt(std::size_t body, double x, bool isAlongY) const;
    // The degree of freedom of the element `element` of the body of `dof` in the same direction (a position in dofs()).
    [[nodiscard]] std::size_t indexOf(const SlenderDof& dof, std::size_t element) const;

private:
    std::vector<AeroBody> m_bodies;
    std::vector<SlenderDof> m_dofs;
    std::vector<InterferenceDof> m_interferenceDofs;
    std::vector<std::size_t> m_firstDofOfBody; // per body: its first degree of freedom
};

} // namespace oos::aero
