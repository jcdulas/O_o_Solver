#pragma once

#include "oos/base/arrow/ContractReader.hpp"
#include "oos/input/tables/ContactTable.hpp"
#include "oos/input/tables/ElementBatch.hpp"
#include "oos/input/tables/GlueLayerGeometry.hpp"
#include "oos/input/tables/NodeTable.hpp"
#include "oos/input/tables/ParamTable.hpp"
#include "oos/input/tables/SubcaseTable.hpp"

#include <array>
#include <cstdint>
#include <optional>
#include <span>
#include <string_view>
#include <vector>

namespace oos::input
{

// How the glued contact of a model is made (the model parameter GlueMethod):
//   - PointTie, the default in ClassicFormulation: the grid points of the secondary surface follow the primary surface
//     (assembly::GlueConstraints);
//   - InterfaceLayer, the default in MixedHybridFormulation: an elastic layer between the two surfaces, integrated over
//     their common area (elements/glue/GlueLayerElement). The elements of that formulation are exact enough on coarse
//     cells for the error of a point tie between two meshes to be the largest one of the model.
enum class GlueMethod : std::uint8_t
{
    PointTie,
    InterfaceLayer
};
inline constexpr std::string_view GLUE_METHOD_PARAMETER = "GlueMethod";
inline constexpr std::string_view GLUE_METHOD_POINT_TIE = "PointTie";
inline constexpr std::string_view GLUE_METHOD_INTERFACE_LAYER = "InterfaceLayer";

// The method of a model: what its parameter asks for, else the default of its formulation (isMixedHybridChosen);
// nothing for a value that is not one of the two names (the support check refuses it).
[[nodiscard]] std::optional<GlueMethod> glueMethodOf(const ParamTable* params, bool isMixedHybrid);

// The card name of the batch of the elements of the layer, which no deck holds: the solver makes them.
inline constexpr std::string_view GLUE_LAYER_CARD = "GlueLayer";

// Two faces of the two bodies of a glued pair that meet: one element of the layer.
struct GlueLayerContact
{
    std::int32_t pair = 0;      // index into pairs()
    std::int32_t firstFace = 0; // indices into faces()
    std::int32_t secondFace = 0;
    std::int8_t firstEdge = -1;  // EdgeOnFace, EdgeOnEdge: the edge of the first face
    std::int8_t secondEdge = -1; // EdgeOnEdge: that of the second
    std::uint8_t firstSide = 0;  // 0: the first face is of the secondary body, 1: of the primary body
    GlueContact kind = GlueContact::FaceOnFace;
};

// What the layer of one glued pair is, for its stiffness and its report.
struct GlueLayerPair
{
    std::int64_t pairRow = 0; // of contactPairsTable
    std::int32_t secondaryBody = 0;
    std::int32_t primaryBody = 0;
    GlueLayerTolerances tolerances;
    // The mean over the faces of each body in the layer of their longest side (secondary, primary): one stiffness for
    // the whole pair, whatever the local size of the cells.
    std::array<double, 2> cellSizes{};
    std::int64_t contactCount = 0;
    double faceArea = 0.0; // of the common parts of the two surfaces
    double edgeArea = 0.0; // of the sections of the edges glued
};

// The interface layer of a model glued with InterfaceLayer: the pairs of faces of the glued bodies that meet, found
// from the whole surfaces of the bodies (O_o_Model contactFacesTable). Each is an element of the batch
// GLUE_LAYER_CARD, whose row r is contacts()[r]; its points are computed when they are read (appendPoints), about
// fifty numbers each. The glue has no roles: the two bodies may be exchanged.
//
// Which faces meet (GlueLayerGeometry gives the points of each case):
//   - two faces that lie on one another;
//   - a free edge of a shell (of no other shell of its body) that stands on a face of the other body;
//   - two free edges of shells end to end.
// The distance between the surfaces is measured between the skins of the shells, against the position tolerance of the
// pair: its errorTolerance when given, else GLUE_LAYER_TOLERANCE_SHARE of the mean side of the primary faces, the
// tolerance of the tie (assembly::GlueConstraints).
//
// The layer is found once, in the model: the snapshots of a design (ColumnOverlay), which change the values of some
// properties, share it. The bodies stay glued where they are in the model, whatever the thickness of their shells in
// the design (GlueLayerGeometry).
//
// Thread-safety: immutable once the snapshot is built; concurrent reads are safe. Ownership: owns its copies of the
// faces that meet another one.
class GlueLayerTable
{
public:
    // Finds the layer of the pairs the subcases select. `contactFaces`: contactFacesTable. Throws ContractError when
    // that table names an element the batches do not have or a grid point the model does not define.
    GlueLayerTable(const base::ContractReader& contactFaces, const ContactTable& contact, const SubcaseTable* subcases,
                   const NodeTable& nodes, std::span<const ElementBatch> batches);

    // The contact table the subcases select (the first given: the layer is part of the stiffness, one for every
    // subcase, so assembly::GlueConstraints refuses a subcase that selects another one); nothing when none does.
    [[nodiscard]] std::optional<std::int32_t> contactId() const noexcept { return m_contactId; }
    // The pairs that contact glues: none for a contact without a glued pair, whose layer is empty.
    [[nodiscard]] std::span<const GlueLayerPair> pairs() const noexcept { return m_pairs; }
    [[nodiscard]] std::span<const GlueLayerFace> faces() const noexcept { return m_faces; }
    [[nodiscard]] std::span<const GlueLayerContact> contacts() const noexcept { return m_contacts; }
    // Appends the points of a contact, `first` and `second` its two faces: those of faces(), the shells with the
    // thickness and the offset they have now.
    void appendPoints(const GlueLayerContact& contact, const GlueLayerFace& first, const GlueLayerFace& second,
                      std::vector<GlueLayerPoint>& points) const;

private:
    std::optional<std::int32_t> m_contactId;
    std::vector<GlueLayerPair> m_pairs;
    std::vector<GlueLayerFace> m_faces;
    std::vector<GlueLayerContact> m_contacts;
};

// The default position tolerance of the layer and its tolerance along the surfaces, as a share of the mean side of the
// primary faces: those of the tie.
inline constexpr double GLUE_LAYER_TOLERANCE_SHARE = 0.025;

} // namespace oos::input
