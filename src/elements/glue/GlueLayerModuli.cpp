#include "GlueLayerModuli.hpp"

#include "oos/elements/core/ElementBatchView.hpp"
#include "oos/elements/core/MatrixKernels.hpp"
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

// A type of its own for SnapshotIndex::computedOnce, which keeps one value per type.
struct ModuliOfFaces
{
    std::vector<GlueLayerModuli> values;
};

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

GlueLayerModuli shellModuli(const ElementBatchView& view, const ShellSectionColumns& columns, std::int64_t row)
{
    const Resolution<ShellSection> section = resolveShellSection(view, columns, row);
    if (!section)
        return withProblem(section.problem.message);
    const base::Mat3& stiffness =
        section.value->hasMembrane ? section.value->membraneMatrix : section.value->bendingMatrix;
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

ModuliOfFaces moduliOfFaces(const SnapshotIndex& index, const input::GlueLayerTable& layer)
{
    ModuliOfFaces moduli;
    moduli.values.resize(layer.faces().size());
    const std::vector<input::ElementBatch>& batches = index.snapshot().elementBatches();
    // batch by batch: the columns of a batch are read once
    for (std::size_t b = 0; b < batches.size(); ++b)
    {
        const ElementBatchView view(batches[b], index);
        std::optional<ShellSectionColumns> shells;
        std::optional<SolidSectionColumns> solids;
        std::optional<SolidConnectivity> connectivity;
        const SolidCard* solid = nullptr;
        for (const SolidCard& card : SOLID_CARDS)
            if (card.card == batches[b].card())
                solid = &card;
        for (std::size_t f = 0; f < layer.faces().size(); ++f)
        {
            const input::GlueLayerFace& face = layer.faces()[f];
            if (face.batch != static_cast<std::int32_t>(b))
                continue;
            if (face.isShell)
            {
                if (!shells)
                    shells.emplace(view);
                moduli.values[f] = shellModuli(view, *shells, face.batchRow);
            }
            else if (solid != nullptr)
            {
                if (!solids)
                {
                    solids.emplace(view);
                    connectivity.emplace(view);
                }
                moduli.values[f] = solidModuli(view, *solids, *connectivity, face.batchRow, solid->shapes);
            }
            else
            {
                moduli.values[f] = withProblem("its card is neither a shell nor a solid of the solver");
            }
        }
    }
    return moduli;
}

} // namespace

const std::vector<GlueLayerModuli>& glueLayerModuli(const SnapshotIndex& index, const input::GlueLayerTable& layer)
{
    return index.computedOnce<ModuliOfFaces>([&] { return moduliOfFaces(index, layer); }).values;
}

} // namespace oos::elements
