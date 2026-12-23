#include "GlueLayerMotion.hpp"

#include "oos/base/math/Mat3.hpp"
#include "oos/elements/core/FormulationModel.hpp"
#include "oos/elements/core/MatrixKernels.hpp"

#include <cstddef>
#include <optional>
#include <span>

namespace oos::elements
{

namespace
{

constexpr std::size_t AXES = 3;

// The surface of a face at one of its points.
struct SurfacePoint
{
    input::FaceShapeValues shape;
    base::Vec3 point;
    base::Vec3 normal;
    std::array<base::Vec3, input::MAX_GLUE_FACE_POINTS> gradients{}; // ∇N_i, in the tangent plane
};

SurfacePoint surfaceAt(const input::GlueLayerFace& face, input::FaceCoordinates at)
{
    SurfacePoint surface;
    surface.shape = face.shapeAt(at);
    surface.point = face.pointAt(at);
    const std::array<base::Vec3, 2> tangents = face.tangentsAt(at);
    const base::Vec3 across = base::cross(tangents[0], tangents[1]);
    const double area = base::norm(across);
    surface.normal = across / area; // not zero: the points of the layer are on faces that have a normal there
    // the contravariant vectors of the tangents: a¹ = (x_,η × n) / area, a² = (n × x_,ξ) / area
    const base::Vec3 first = base::cross(tangents[1], surface.normal) / area;
    const base::Vec3 second = base::cross(surface.normal, tangents[0]) / area;
    const input::FaceShapeDerivatives d = input::faceShapeDerivatives(face.grids(), at.xi, at.eta);
    for (std::size_t k = 0; k < d.count; ++k)
        surface.gradients[k] = d.dXi[k] * first + d.dEta[k] * second;
    return surface;
}

// The function of an edge of a linear face: N_a·N_b along the edge, zero on the others.
double edgeFunction(const input::GlueLayerFace& face, std::size_t edge, input::FaceCoordinates at,
                    const input::FaceShapeValues& shape)
{
    if (face.cornerCount() == 3)
        return shape.values[edge] * shape.values[(edge + 1) % 3];
    const double x = at.xi;
    const double y = at.eta;
    switch (edge)
    {
    case 0:
        return (1.0 - x * x) * (1.0 - y) / 8.0;
    case 1:
        return (1.0 - y * y) * (1.0 + x) / 8.0;
    case 2:
        return (1.0 - x * x) * (1.0 + y) / 8.0;
    default:
        return (1.0 - y * y) * (1.0 - x) / 8.0;
    }
}

// The terms of a face carried by the translations and, on a shell, the rotations of its grid points.
void appendGridMotion(const ElementBatchView& view, const input::GlueLayerFace& face, input::FaceCoordinates at,
                      const base::Vec3& position, std::vector<GlueMotionTerm>& terms)
{
    const SurfacePoint surface = surfaceAt(face, at);
    const base::Vec3& n = surface.normal;
    const base::Vec3 arm = position - surface.point;
    const std::size_t corners = face.cornerCount();
    const bool isLinear = static_cast<std::size_t>(face.pointCount) == corners;

    // θ_i × d and the deflection between the grid points, both on the rotations: the motion is R_i·θ_i.
    std::array<base::Mat3, input::MAX_GLUE_FACE_POINTS> ofRotations{};
    if (face.isShell)
    {
        // θ × d = −[d]× θ, θ in the plane of the shell: (I − n nᵀ) θ
        base::Mat3 inPlane = base::Mat3::identity();
        for (std::size_t r = 0; r < AXES; ++r)
            for (std::size_t c = 0; c < AXES; ++c)
                inPlane(r, c) -= n[r] * n[c];
        const base::Mat3 carried = (-1.0) * (crossProductMatrix(arm) * inPlane);
        for (std::size_t i = 0; i < surface.shape.count; ++i)
            ofRotations[i] = surface.shape.values[i] * carried;
        for (std::size_t edge = 0; isLinear && edge < corners; ++edge)
        {
            const std::size_t a = edge;
            const std::size_t b = (edge + 1) % corners;
            const base::Vec3 across = (0.5 * edgeFunction(face, edge, at, surface.shape)) *
                                      base::cross(face.positions[b] - face.positions[a], n);
            for (std::size_t r = 0; r < AXES; ++r)
                for (std::size_t c = 0; c < AXES; ++c)
                {
                    ofRotations[a](r, c) += n[r] * across[c];
                    ofRotations[b](r, c) -= n[r] * across[c];
                }
        }
    }
    const base::Vec3 turned = base::cross(n, arm); // the motion of x for a unit rotation about n
    for (std::size_t i = 0; i < surface.shape.count; ++i)
    {
        if (face.gridIds[i] == 0)
            continue;                                                                  // an absent mid-side point
        const std::int32_t gridRow = *view.index().points().findGrid(face.gridIds[i]); // GlueLayerTable checked it
        const base::Vec3 turn = base::cross(n, surface.gradients[i]);
        // N_i·u_i + ½ (n × d) (turn·u_i) and, for a solid, the slope of its surface: θ = −turn (n·u_i)
        base::Mat3 ofTranslations = surface.shape.values[i] * base::Mat3::identity();
        const base::Vec3 sloped = base::cross(turn, arm);
        for (std::size_t r = 0; r < AXES; ++r)
            for (std::size_t c = 0; c < AXES; ++c)
                ofTranslations(r, c) += 0.5 * turned[r] * turn[c] - (face.isShell ? 0.0 : sloped[r] * n[c]);
        const base::Mat3 frame = view.displacementFrame(gridRow);
        const auto append = [&](const base::Mat3& motion, int firstComponent)
        {
            const base::Mat3 inFrame = motion * frame;
            for (std::size_t c = 0; c < AXES; ++c)
                terms.push_back({ElementDof::grid(gridRow, firstComponent + static_cast<int>(c)),
                                 {inFrame(0, c), inFrame(1, c), inFrame(2, c)}});
        };
        append(ofTranslations, 1);
        if (face.isShell)
            append(ofRotations[i], 4);
    }
}

// The terms of a face of an element whose formulation has its own unknowns.
bool appendFormulationMotion(const ElementBatchView& view, const input::GlueLayerFace& face, input::FaceCoordinates at,
                             const base::Vec3& position, std::vector<GlueMotionTerm>& terms)
{
    const auto count = static_cast<std::size_t>(face.pointCount);
    const input::FaceShapeValues shape = face.shapeAt(at);
    std::array<std::int32_t, input::MAX_GLUE_FACE_POINTS> gridRows{};
    for (std::size_t k = 0; k < count; ++k)
        gridRows[k] = face.gridIds[k] == 0 ? -1 : *view.index().points().findGrid(face.gridIds[k]);
    const std::optional<FormulationModel::PointMotion> motion = view.formulation()->facePointMotion(
        {gridRows.data(), count}, {shape.values.data(), count}, position, FormulationModel::FaceRotation::OfSurface);
    if (!motion || !motion->point)
        return false;
    const base::Vec3 arm = position - *motion->point;
    for (std::size_t r = 0; r < AXES; ++r)
    {
        base::Vec3 axis{};
        axis[r] = 1.0;
        for (const FormulationRelationTerm& term : motion->rows[r])
            terms.push_back({term.dof, term.coefficient * axis});
        const base::Vec3 turned = base::cross(axis, arm);
        for (const FormulationRelationTerm& term : motion->rows[AXES + r])
            terms.push_back({term.dof, term.coefficient * turned});
    }
    return true;
}

} // namespace

bool appendSurfaceMotion(const ElementBatchView& view, const input::GlueLayerFace& face, input::FaceCoordinates at,
                         const base::Vec3& position, std::vector<GlueMotionTerm>& terms)
{
    if (view.formulation() != nullptr)
        return appendFormulationMotion(view, face, at, position, terms);
    appendGridMotion(view, face, at, position, terms);
    return true;
}

} // namespace oos::elements
