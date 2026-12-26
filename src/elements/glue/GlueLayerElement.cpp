#include "oos/elements/glue/GlueLayerElement.hpp"

#include "GlueLayerFaces.hpp"
#include "GlueLayerMotion.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/elements/core/ElementProblem.hpp"
#include "oos/input/tables/GlueLayerTable.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace oos::elements
{

namespace
{

struct LayerStiffness
{
    double normal = 0.0;
    double shear = 0.0;
};

// The stiffnesses per unit area of the layer at a contact (GlueLayerElement.hpp, "Stiffness").
LayerStiffness stiffnessOf(const input::GlueLayerPair& pair, const input::GlueLayerContact& contact,
                           const std::array<const GlueLayerFaceState*, 2>& states)
{
    const std::array<const input::GlueLayerFace*, 2> faces{&states[0]->face, &states[1]->face};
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
        normalCompliance += lengths[s] / states[s]->moduli.young;
        shearCompliance += lengths[s] / states[s]->moduli.shear;
    }
    LayerStiffness stiffness{1.0 / normalCompliance, 1.0 / shearCompliance};
    if (contact.kind == input::GlueContact::FaceOnFace && faces[0]->isShell && faces[1]->isShell)
    {
        const double young = 2.0 / (1.0 / states[0]->moduli.young + 1.0 / states[1]->moduli.young);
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

// The faces of a layer of two sides, each read in its own snapshot, and the arrays of an element used again.
//
// Thread-safety: used by one facet call, on one thread.
class LayerMatrices
{
public:
    // Precondition: the two views are of the batch GlueLayer of two snapshots of one model (the same one twice, but
    // for the derivative with respect to one side alone).
    LayerMatrices(const ElementBatchView& first, const ElementBatchView& second)
        : m_views{&first, &second},
          m_first(first.index()),
          m_second(&second == &first ? nullptr : std::make_unique<GlueLayerFaces>(second.index()))
    {
    }

    void append(std::int64_t row, ElementMatrixBlock& block)
    {
        const input::GlueLayerTable& layer = m_first.layer();
        const input::GlueLayerContact& contact = layer.contacts()[static_cast<std::size_t>(row)];
        GlueLayerFaces& secondFaces = m_second ? *m_second : m_first;
        const std::array<const GlueLayerFaceState*, 2> states{&m_first.at(contact.firstFace),
                                                              &secondFaces.at(contact.secondFace)};
        for (const GlueLayerFaceState* state : states)
            if (!state->moduli.problem.empty())
                throwUncheckedElement(
                    elementProblem(*m_views[0], row, "glue-layer-without-material", "", state->moduli.problem));
        const LayerStiffness stiffness =
            stiffnessOf(layer.pairs()[static_cast<std::size_t>(contact.pair)], contact, states);
        m_points.clear();
        layer.appendPoints(contact, states[0]->face, states[1]->face, m_points);
        findGaps(row, states);
        appendMatrix(row, stiffness, block);
    }

private:
    // The gap u_2 − u_1 at each point by the DOFs it depends on, and these DOFs.
    void findGaps(std::int64_t row, const std::array<const GlueLayerFaceState*, 2>& states)
    {
        m_gaps.assign(m_points.size(), {});
        m_dofs.clear();
        for (std::size_t p = 0; p < m_points.size(); ++p)
        {
            const input::GlueLayerPoint& point = m_points[p];
            std::vector<GlueMotionTerm>& terms = m_gaps[p];
            bool hasBoth = appendSurfaceMotion(*m_views[0], states[0]->face, point.at[0], point.position, terms);
            for (GlueMotionTerm& term : terms)
                term.motion = (-1.0) * term.motion;
            hasBoth = hasBoth && appendSurfaceMotion(*m_views[1], states[1]->face, point.at[1], point.position, terms);
            if (!hasBoth)
                throwUncheckedElement(
                    elementProblem(*m_views[0], row, problem_code::DEGENERATE_GEOMETRY, "",
                                   base::concatenate({"the interface layer reads the motion of the faces of elements ",
                                                      std::to_string(states[0]->face.elementId), " and ",
                                                      std::to_string(states[1]->face.elementId),
                                                      ", which the formulation of the model does not have"})));
            for (const GlueMotionTerm& term : terms)
                m_dofs.push_back(term.dof);
        }
        std::sort(m_dofs.begin(), m_dofs.end(), isBefore);
        m_dofs.erase(std::unique(m_dofs.begin(), m_dofs.end()), m_dofs.end());
    }

    // K = Σ_points weight · Gᵀ·D·G, G the gap of the point for a unit value of each DOF, D = k_t I + (k_n − k_t) n nᵀ.
    void appendMatrix(std::int64_t row, const LayerStiffness& stiffness, ElementMatrixBlock& block)
    {
        const std::size_t size = m_dofs.size();
        m_matrix.assign(size * size, 0.0);
        for (std::size_t p = 0; p < m_points.size(); ++p)
        {
            m_gap.assign(size, base::Vec3{});
            for (const GlueMotionTerm& term : m_gaps[p])
            {
                const auto at = std::lower_bound(m_dofs.begin(), m_dofs.end(), term.dof, isBefore);
                base::Vec3& sum = m_gap[static_cast<std::size_t>(at - m_dofs.begin())];
                sum = sum + term.motion;
            }
            m_force.resize(size);
            const base::Vec3& n = m_points[p].normal;
            for (std::size_t i = 0; i < size; ++i)
                m_force[i] = m_points[p].weight * (stiffness.shear * m_gap[i] +
                                                   ((stiffness.normal - stiffness.shear) * base::dot(n, m_gap[i])) * n);
            for (std::size_t i = 0; i < size; ++i)
                for (std::size_t j = i; j < size; ++j)
                    m_matrix[i * size + j] += base::dot(m_gap[i], m_force[j]);
        }
        for (std::size_t i = 0; i < size; ++i)
            for (std::size_t j = 0; j < i; ++j)
                m_matrix[i * size + j] = m_matrix[j * size + i];
        block.append(row, m_dofs, m_matrix);
    }

    std::array<const ElementBatchView*, 2> m_views;
    GlueLayerFaces m_first;
    std::unique_ptr<GlueLayerFaces> m_second; // null when both sides are read in one snapshot
    std::vector<input::GlueLayerPoint> m_points;
    std::vector<std::vector<GlueMotionTerm>> m_gaps; // per point, the terms of u_2 − u_1
    std::vector<ElementDof> m_dofs;
    std::vector<double> m_matrix;
    std::vector<base::Vec3> m_gap;
    std::vector<base::Vec3> m_force;
};

} // namespace

std::string_view GlueLayerElement::card() const noexcept
{
    return input::GLUE_LAYER_CARD;
}

FieldUse GlueLayerElement::designFieldUse(const DesignedField& field) const
{
    FieldUse use;
    use.changesStiffness = commonFieldUse(field).changesStiffness;
    return use;
}

void GlueLayerElement::check(const ElementBatchView& view, base::DiagnosticSink& sink) const
{
    GlueLayerFaces faces(view.index());
    for (std::size_t f = 0; f < faces.layer().faces().size(); ++f)
    {
        const GlueLayerFaceState state = faces.read(static_cast<std::int32_t>(f));
        if (state.moduli.problem.empty())
            continue;
        base::Diagnostic diagnostic;
        diagnostic.severity = base::Severity::Error;
        diagnostic.code = "glue-layer-without-material";
        diagnostic.card = std::string(card());
        diagnostic.message = base::concatenate(
            {"the interface layer of the glued contact takes its stiffness from the elements it joins, and element ",
             std::to_string(state.face.elementId), " gives none: ", state.moduli.problem});
        sink.report(std::move(diagnostic));
        return; // the elements report their own problems: the first is enough here
    }
}

void GlueLayerElement::computeStiffness(const ElementBatchView& view, ElementRange range,
                                        ElementMatrixBlock& block) const
{
    LayerMatrices matrices(view, view);
    for (std::int64_t row = range.first; row < range.last; ++row)
        matrices.append(row, block);
}

void GlueLayerElement::computeStiffnessBetween(const ElementBatchView& firstSide, const ElementBatchView& secondSide,
                                               std::int64_t row, ElementMatrixBlock& block)
{
    LayerMatrices(firstSide, secondSide).append(row, block);
}

} // namespace oos::elements
