#pragma once

#include "oos/elements/core/SnapshotIndex.hpp"
#include "oos/input/tables/GlueLayerTable.hpp"

#include <string>
#include <vector>

namespace oos::elements
{

// The moduli of the material beside the interface layer at one face: E along the normal of the layer, G along it.
struct GlueLayerModuli
{
    double young = 0.0;
    double shear = 0.0;
    std::string problem; // why the element of the face gives none; empty when it does
};

// The moduli at each face of the layer of the snapshot, computed once per index: those of the material of a solid (for
// an anisotropic one, the inverses of the mean compliances of its three axes), those of the plane of a shell (the
// inverses of the compliances of its membrane, of its bending without a membrane: a shell has no others).
[[nodiscard]] const std::vector<GlueLayerModuli>& glueLayerModuli(const SnapshotIndex& index,
                                                                  const input::GlueLayerTable& layer);

} // namespace oos::elements
