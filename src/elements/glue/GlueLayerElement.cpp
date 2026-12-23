#include "oos/elements/glue/GlueLayerElement.hpp"

#include "GlueLayerModuli.hpp"
#include "GlueLayerMotion.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/elements/core/ElementProblem.hpp"
#include "oos/input/tables/GlueLayerTable.hpp"

#include <algorithm>
#include <cstddef>
#include <tuple>
#include <vector>

namespace oos::elements
{

namespace
{

constexpr std::size_t AXES = 3;

const input::GlueLayerTable& layerOf(const ElementBatchView& view)
{
    // The batch is made with the layer (input::SnapshotBuilder).
    return *view.snapshot().glueLayer();
}

struct LayerStiffness
{
    double normal = 0.0;
    double shear = 0.0;
};

// The stiffnesses per unit area of the layer at a contact (GlueLayerElement.hpp, "Stiffness").
LayerStiffness stiffnessOf(const input::GlueLayerTable& layer, const input::GlueLayerContact& contact,
                           const std::vector<GlueLayerModuli>& moduli)
{
    const std::array<std::size_t, 2> index{static_cast<std::size_t>(contact.firstFace),
                                           static_cast<std::size_t>(contact.secondFace)};
    const input::GlueLayerPair& pair = layer.pairs()[static_cast<std::size_t>(contact.pair)];
    const std::array<const input::GlueLayerFace*, 2> faces{&layer.faces()[index[0]], &layer.faces()[index[1]]};
    const std::array<std::size_t, 2> sides{contact.firstSide, 1U - contact.firstSide};
    // The length of material each side stands for.
    std::array<double, 2> lengths{};
    for (std::size_t s = 0; s < 2; ++s)
        lengths[s] = faces[s]->isShell ? GLUE_LAYER_SHELL_SHARE * faces[s]->halfThickness
                                       : GLUE_LAYER_SOLID_SHARE * pair.cellSizes[sides[s]];
    if (contact.kind == input::GlueContact::EdgeOnFace)
        lengths[0] = faces[1]->isShell ? lengths[1] : 0.0;
    else if (contact.kind == input::GlueContact::EdgeOnEdge)
        lengths[0] = lengths[1] = 0.25 * (lengths[0] + lengths[1]);
    double normalCompliance = 0.0;
    double shearCompliance = 0.0;
    for (std::size_t s = 0; s < 2; ++s)
    {
        normalCompliance += lengths[s] / moduli[index[s]].young;
        shearCompliance += lengths[s] / moduli[index[s]].shear;
    }
    LayerStiffness stiffness{1.0 / normalCompliance, 1.0 / shearCompliance};
    if (contact.kind == input::GlueContact::FaceOnFace && faces[0]->isShell && faces[1]->isShell)
    {
        const double young = 2.0 / (1.0 / moduli[index[0]].young + 1.0 / moduli[index[1]].young);
        const double h = 2.0 * (faces[0]->halfThickness + faces[1]->halfThickness);
        const double side = std::max(pair.cellSizes[0], pair.cellSizes[1]);
        const double membrane = young * h / (side * side);
        stiffness.normal = std::min(stiffness.normal, GLUE_LAYER_BENDING_BOUND * membrane * (h * h) / (side * side));
        stiffness.shear = std::min(stiffness.shear, GLUE_LAYER_MEMBRANE_BOUND * membrane);
    }
    return stiffness;
}

bool isBefore(const ElementDof& a, const ElementDof& b)
{
    return std::make_tuple(static_cast<int>(a.kind), a.row, a.component) <
           std::make_tuple(static_cast<int>(b.kind), b.row, b.component);
}

} // namespace

std::string_view GlueLayerElement::card() const noexcept
{
    return input::GLUE_LAYER_CARD;
}

void GlueLayerElement::check(const ElementBatchView& view, base::DiagnosticSink& sink) const
{
    const input::GlueLayerTable& layer = layerOf(view);
    const std::vector<GlueLayerModuli>& moduli = glueLayerModuli(view.index(), layer);
    for (std::size_t f = 0; f < moduli.size(); ++f)
    {
        if (moduli[f].problem.empty())
            continue;
        base::Diagnostic diagnostic;
        diagnostic.severity = base::Severity::Error;
        diagnostic.code = "glue-layer-without-material";
        diagnostic.card = std::string(card());
        diagnostic.message = base::concatenate(
            {"the interface layer of the glued contact takes its stiffness from the elements it joins, and element ",
             std::to_string(layer.faces()[f].elementId), " gives none: ", moduli[f].problem});
        sink.report(std::move(diagnostic));
        return; // the elements report their own problems: the first is enough here
    }
}

void GlueLayerElement::computeStiffness(const ElementBatchView& view, ElementRange range,
                                        ElementMatrixBlock& block) const
{
    const input::GlueLayerTable& layer = layerOf(view);
    const std::vector<GlueLayerModuli>& moduli = glueLayerModuli(view.index(), layer);
    std::vector<input::GlueLayerPoint> points;
    std::vector<std::vector<GlueMotionTerm>> gaps; // per point, the terms of u_2 − u_1
    std::vector<ElementDof> dofs;
    std::vector<double> matrix;
    std::vector<base::Vec3> gap;
    std::vector<base::Vec3> force;
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const input::GlueLayerContact& contact = layer.contacts()[static_cast<std::size_t>(row)];
        const input::GlueLayerFace& first = layer.faces()[static_cast<std::size_t>(contact.firstFace)];
        const input::GlueLayerFace& second = layer.faces()[static_cast<std::size_t>(contact.secondFace)];
        for (const std::int32_t face : {contact.firstFace, contact.secondFace})
            if (const std::string& problem = moduli[static_cast<std::size_t>(face)].problem; !problem.empty())
                throwUncheckedElement(elementProblem(view, row, "glue-layer-without-material", "", problem));
        const LayerStiffness stiffness = stiffnessOf(layer, contact, moduli);

        points.clear();
        layer.appendPoints(contact, points);
        gaps.assign(points.size(), {});
        dofs.clear();
        for (std::size_t p = 0; p < points.size(); ++p)
        {
            std::vector<GlueMotionTerm>& terms = gaps[p];
            bool hasBoth = appendSurfaceMotion(view, first, points[p].at[0], points[p].position, terms);
            for (GlueMotionTerm& term : terms)
                term.motion = (-1.0) * term.motion;
            hasBoth = hasBoth && appendSurfaceMotion(view, second, points[p].at[1], points[p].position, terms);
            if (!hasBoth)
                throwUncheckedElement(elementProblem(
                    view, row, problem_code::DEGENERATE_GEOMETRY, "",
                    base::concatenate({"the interface layer reads the motion of the faces of elements ",
                                       std::to_string(first.elementId), " and ", std::to_string(second.elementId),
                                       ", which the formulation of the model does not have"})));
            for (const GlueMotionTerm& term : terms)
                dofs.push_back(term.dof);
        }
        std::sort(dofs.begin(), dofs.end(), isBefore);
        dofs.erase(std::unique(dofs.begin(), dofs.end()), dofs.end());

        // K = Σ_points weight · Gᵀ·D·G, G the gap of the point for a unit value of each DOF, D = k_t I + (k_n − k_t) n
        // nᵀ
        const std::size_t size = dofs.size();
        matrix.assign(size * size, 0.0);
        for (std::size_t p = 0; p < points.size(); ++p)
        {
            gap.assign(size, base::Vec3{});
            for (const GlueMotionTerm& term : gaps[p])
            {
                const auto at = std::lower_bound(dofs.begin(), dofs.end(), term.dof, isBefore);
                base::Vec3& sum = gap[static_cast<std::size_t>(at - dofs.begin())];
                sum = sum + term.motion;
            }
            force.resize(size);
            const base::Vec3& n = points[p].normal;
            for (std::size_t i = 0; i < size; ++i)
                force[i] = points[p].weight * (stiffness.shear * gap[i] +
                                               ((stiffness.normal - stiffness.shear) * base::dot(n, gap[i])) * n);
            for (std::size_t i = 0; i < size; ++i)
                for (std::size_t j = i; j < size; ++j)
                    matrix[i * size + j] += base::dot(gap[i], force[j]);
        }
        for (std::size_t i = 0; i < size; ++i)
            for (std::size_t j = 0; j < i; ++j)
                matrix[i * size + j] = matrix[j * size + i];
        block.append(row, dofs, matrix);
    }
}

} // namespace oos::elements
