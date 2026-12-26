#pragma once

#include "oos/elements/core/SnapshotIndex.hpp"
#include "oos/input/tables/GlueLayerTable.hpp"

#include <cstdint>
#include <memory>
#include <string>
#include <unordered_map>

namespace oos::elements
{

// The moduli of the material beside the interface layer at one face: E along the normal of the layer, G along it. Those
// of the material of a solid (for an anisotropic one, the inverses of the mean compliances of its three axes), those of
// the plane of a shell (the inverses of the compliances of its membrane, of its bending without a membrane: a shell has
// no others).
struct GlueLayerModuli
{
    double young = 0.0;
    double shear = 0.0;
    std::string problem; // why the element of the face gives none; empty when it does
};

// A face of the layer as its element is in a snapshot: the shell with its thickness and its offset there (those the
// layer was found with where its section gives none), and the moduli of its material.
struct GlueLayerFaceState
{
    input::GlueLayerFace face;
    GlueLayerModuli moduli;
};

// Reads the faces of the layer of the snapshot of an index from the sections of their elements. The snapshots of a
// design share the layer (input::GlueLayerTable) and differ by these sections.
//
// Thread-safety: used by one facet call, on one thread. Ownership: none (the index outlives it).
class GlueLayerFaces
{
public:
    explicit GlueLayerFaces(const SnapshotIndex& index);
    GlueLayerFaces(const GlueLayerFaces&) = delete;
    GlueLayerFaces& operator=(const GlueLayerFaces&) = delete;
    ~GlueLayerFaces();

    [[nodiscard]] const input::GlueLayerTable& layer() const noexcept { return *m_layer; }
    // The state of a face of layer().faces(), read each time.
    [[nodiscard]] GlueLayerFaceState read(std::int32_t face);
    // The same, kept: the elements of a piece of the assembly share their faces.
    [[nodiscard]] const GlueLayerFaceState& at(std::int32_t face);

private:
    struct BatchColumns;

    [[nodiscard]] BatchColumns& columnsOf(std::int32_t batch);

    const SnapshotIndex* m_index;
    const input::GlueLayerTable* m_layer;
    std::unordered_map<std::int32_t, std::unique_ptr<BatchColumns>> m_columns; // bounded by the element batches
    std::unordered_map<std::int32_t, GlueLayerFaceState> m_states;             // bounded by the faces of the call
};

} // namespace oos::elements
