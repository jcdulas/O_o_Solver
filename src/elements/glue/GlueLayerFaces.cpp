#include "GlueLayerFaces.hpp"

#include "oos/elements/core/ElementBatchView.hpp"
#include "oos/elements/core/MatrixKernels.hpp"
#include "oos/elements/shells/ShellPlace.hpp"
#include "oos/elements/shells/ShellSection.hpp"
#include "oos/elements/solids/SolidConnectivity.hpp"
#include "oos/elements/solids/SolidSection.hpp"

#include <array>
#include <cmath>
#include <optional>
#include <string_view>
#include <utility>

namespace oos::elements
{

namespace
{

struct SolidCard
{
    std::string_view card;
    SolidCardShapes shapes;
};
constexpr std::array<SolidCard, 4> SOLID_CARDS{{{"SolidTetra", {SolidShape::Tetra4, SolidShape::Tetra10}},
                                                {"SolidPyramid", {SolidShape::Pyram5, SolidShape::Pyram13}},
                                                {"SolidPenta", {SolidShape::Penta6, SolidShape::Penta15}},
                                                {"SolidHexa", {SolidShape::Hexa8, SolidShape::Hexa20}}}};

GlueLayerModuli withProblem(std::string problem)
{
    GlueLayerModuli moduli;
    moduli.problem = std::move(problem);
    return moduli;
}

// The moduli of a compliance: the inverse of its mean normal and of its mean shear terms.
GlueLayerModuli moduliOf(double normalCompliance, double shearCompliance)
{
    if (!(normalCompliance > 0.0) || !(shearCompliance > 0.0) || !std::isfinite(normalCompliance + shearCompliance))
        return withProblem("its material has no positive stiffness");
    GlueLayerModuli moduli;
    moduli.young = 1.0 / normalCompliance;
    moduli.shear = 1.0 / shearCompliance;
    return moduli;
}

GlueLayerModuli shellModuli(const ShellSection& section)
{
    const base::Mat3& stiffness = section.hasMembrane ? section.membraneMatrix : section.bendingMatrix;
    if (!(base::determinant(stiffness) > 0.0))
        return withProblem("the stiffness of its section is singular");
    const base::Mat3 compliance = base::inverse(stiffness);
    return moduliOf(0.5 * (compliance(0, 0) + compliance(1, 1)), compliance(2, 2));
}

GlueLayerModuli solidModuli(const ElementBatchView& view, const SolidSectionColumns& columns,
                            const SolidConnectivity& connectivity, std::int64_t row, SolidCardShapes shapes)
{
    const Resolution<SolidNodes> nodes = resolveSolidNodes(view, connectivity, row, shapes);
    if (!nodes)
        return withProblem(nodes.problem.message);
    const Resolution<SolidSection> section = resolveSolidSection(view, columns, row, nodes.value->shape);
    if (!section)
        return withProblem(section.problem.message);
    if (!isPositiveDefinite(section.value->elasticity))
        return withProblem("the matrix of its material is not positive definite");
    const Mat6 compliance = inverted(section.value->elasticity);
    return moduliOf((compliance(0, 0) + compliance(1, 1) + compliance(2, 2)) / 3.0,
                    (compliance(3, 3) + compliance(4, 4) + compliance(5, 5)) / 3.0);
}

const SolidCard* findSolidCard(std::string_view name)
{
    for (const SolidCard& card : SOLID_CARDS)
        if (card.card == name)
            return &card;
    return nullptr;
}

} // namespace

// The columns of one element batch, each group read at its first use.
struct GlueLayerFaces::BatchColumns
{
    explicit BatchColumns(const input::ElementBatch& batch, const SnapshotIndex& index)
        : view(batch, index), solidCard(findSolidCard(batch.card()))
    {
    }

    ElementBatchView view;
    const SolidCard* solidCard; // null for another card
    std::optional<ShellSectionColumns> shells;
    std::optional<ShellPlaceColumns> places;
    std::optional<SolidSectionColumns> solids;
    std::optional<SolidConnectivity> connectivity;
};

GlueLayerFaces::GlueLayerFaces(const SnapshotIndex& index) : m_index(&index), m_layer(index.snapshot().glueLayer()) {}

GlueLayerFaces::~GlueLayerFaces() = default;

GlueLayerFaces::BatchColumns& GlueLayerFaces::columnsOf(std::int32_t batch)
{
    std::unique_ptr<BatchColumns>& columns = m_columns[batch];
    if (!columns)
        columns = std::make_unique<BatchColumns>(m_index->snapshot().elementBatches()[static_cast<std::size_t>(batch)],
                                                 *m_index);
    return *columns;
}

GlueLayerFaceState GlueLayerFaces::read(std::int32_t face)
{
    GlueLayerFaceState state;
    state.face = m_layer->faces()[static_cast<std::size_t>(face)];
    BatchColumns& columns = columnsOf(state.face.batch);
    const std::int64_t row = state.face.batchRow;
    if (state.face.isShell)
    {
        if (!columns.shells)
        {
            columns.shells.emplace(columns.view);
            columns.places.emplace(columns.view);
        }
        const Resolution<ShellSection> section = resolveShellSection(columns.view, *columns.shells, row);
        if (!section)
        {
            state.moduli = withProblem(section.problem.message);
            return state;
        }
        if (const std::optional<ShellPlace> place = columns.places->of(row, section.required()))
        {
            state.face.halfThickness = place->halfThickness;
            state.face.offset = place->offset;
        }
        state.moduli = shellModuli(section.required());
    }
    else if (columns.solidCard != nullptr)
    {
        if (!columns.solids)
        {
            columns.solids.emplace(columns.view);
            columns.connectivity.emplace(columns.view);
        }
        state.moduli =
            solidModuli(columns.view, *columns.solids, *columns.connectivity, row, columns.solidCard->shapes);
    }
    else
    {
        state.moduli = withProblem("its card is neither a shell nor a solid of the solver");
    }
    return state;
}

const GlueLayerFaceState& GlueLayerFaces::at(std::int32_t face)
{
    const auto found = m_states.find(face);
    return found != m_states.end() ? found->second : m_states.emplace(face, read(face)).first->second;
}

} // namespace oos::elements
