#pragma once

#include "oos/assembly/assemble/ElementConnectivity.hpp"
#include "oos/base/ids/EntityId.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"
#include "oos/reduction/plan/CondensationPlan.hpp"
#include "oos/reduction/units/ClusterAbsorption.hpp"
#include "oos/reduction/units/UnitSet.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace oos::solutions
{

// What the placement reads of the analysis model.
struct GlueLayerPlacementInputs
{
    const input::ModelSnapshot* snapshot = nullptr;
    const assembly::ElementConnectivity* connectivity = nullptr;
    std::span<const base::EntityId> nodeIds; // per node of the DOF map (negative for a node of an entity)
    std::span<const std::int32_t> dofCounts; // per node: its unconstrained DOFs
};

// The unit each element of the interface layer of a glued contact belongs to (elements/glue/GlueLayerElement). The
// solver makes these elements, so that the units of O_o_Model do not hold them, and one between two units is on
// neither: left to the interface problem it would put on the boundaries the points of both faces. In a unit, it brings
// there the points of the other face alone (reduction::UnitBoundaries: a point two units hold), and the condensation
// is exact whichever unit holds it.
//
// The unit of an element is, in this order:
// 1. one of the two units it joins that the request keeps full: a unit a design drives is kept full so that no
//    condensed unit follows the design, and the layer follows the sections of both faces;
// 2. the unit its points are interior to, when there is one alone (the automatic units: the separators hold the rest);
// 3. between two units, the one whose points in the layer have more DOFs, one choice for all the elements between
//    them: the fewer go to the interface.
//
// Empty for a model without an interface layer.
[[nodiscard]] std::vector<reduction::PlacedElement> placeGlueLayer(const GlueLayerPlacementInputs& inputs,
                                                                   const reduction::UnitSet& units,
                                                                   const reduction::PlanRequest& request);

} // namespace oos::solutions
