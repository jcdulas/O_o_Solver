#include "oos/elements/solids/SolidElementKernel.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/elements/solids/SolidIsoparametric.hpp"
#include "oos/elements/solids/SolidPressure.hpp"
#include "oos/elements/solids/SolidRecovery.hpp"
#include "oos/elements/solids/solidHexa/SolidHexaIncompatibleModes.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace oos::elements
{

namespace
{

// Relative degeneracy tolerance at the mass rule points and all nonsingular reference corners.
constexpr double SOLID_JACOBIAN_TOLERANCE = 1.0e-6;

// Start with the HRZ diagonal and preserve the consistent matrix's mass and first moments.
// The affine correction is the weighted least-squares change of the nodal masses. Damping
// keeps every mass positive on distorted elements. If positive lumping cannot reproduce the
// centroid, keep the consistent matrix, which still gives the correct work under gravity.
void lumpSolidMass(SolidMatrix& mass, std::span<const base::Vec3> nodes)
{
    const auto n = nodes.size();
    std::array<double, MAX_SOLID_NODES> weights{}, rowSums{};
    double total = 0.0, trace = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        for (std::size_t j = 0; j < n; ++j)
            rowSums[i] += mass(i, j);
        total += rowSums[i];
        trace += mass(i, i);
    }
    if (!(total > 0.0 && trace > 0.0))
        return;
    std::array<base::Vec3, MAX_SOLID_NODES> x{};
    base::Vec3 size{}, target{};
    for (std::size_t i = 0; i < n; ++i)
    {
        x[i] = nodes[i] - nodes[0];
        for (std::size_t c = 0; c < 3; ++c)
            size[c] = std::max(size[c], std::abs(x[i][c]));
    }
    for (std::size_t i = 0; i < n; ++i)
    {
        for (std::size_t c = 0; c < 3; ++c)
            x[i][c] /= size[c];
        target = target + (rowSums[i] / total) * x[i];
        weights[i] = mass(i, i) / trace;
    }
    for (std::size_t iteration = 0; iteration < 32; ++iteration)
    {
        base::Vec3 centre{};
        for (std::size_t i = 0; i < n; ++i)
            centre = centre + weights[i] * x[i];
        const auto residual = target - centre;
        if (base::norm(residual) <= 1e-13)
        {
            mass.reset(n);
            for (std::size_t i = 0; i < n; ++i)
                mass(i, i) = weights[i] * total;
            return;
        }
        base::Mat3 covariance{};
        for (std::size_t i = 0; i < n; ++i)
        {
            const auto delta = x[i] - centre;
            for (std::size_t r = 0; r < 3; ++r)
                for (std::size_t c = 0; c < 3; ++c)
                    covariance(r, c) += weights[i] * delta[r] * delta[c];
        }
        if (!(base::determinant(covariance) > 0.0))
            return;
        const auto direction = base::inverse(covariance) * residual;
        std::array<double, MAX_SOLID_NODES> correction{};
        double step = 1.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            correction[i] = base::dot(direction, x[i] - centre);
            if (correction[i] < -0.9)
                step = std::min(step, -0.9 / correction[i]);
        }
        double sum = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            weights[i] *= 1.0 + step * correction[i];
            sum += weights[i];
        }
        for (std::size_t i = 0; i < n; ++i)
            weights[i] /= sum;
    }
}

// The response of one element by its formulation, the thermal modes cleared first (a formulation without internal
// modes leaves them so; the response is reused across the elements of a range, whose SolidProps may differ).
void formulate(SolidFormulation formulation, const SolidElementData& data, SolidResponseParts parts,
               SolidResponse& response)
{
    response.hasThermalModes = false;
    formulation(data, parts, response);
}

// D·ε for a strain in the material system.
[[nodiscard]] Voigt6 stressOf(const SolidSection& section, const Voigt6& strain)
{
    Voigt6 stress{};
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 6; ++j)
            stress[i] += section.elasticity(i, j) * strain[j];
    return stress;
}

// T_a = axesᵀ·R_a, the map from the displacement system CD of node a to the material system.
[[nodiscard]] base::Mat3 toMaterialSystem(const SolidElementData& data, std::size_t node)
{
    return data.section.axes.transposed() * data.nodes.cdFrames[node];
}

// The three translation DOFs of every node the element has.
[[nodiscard]] std::vector<ElementDof> translationDofs(const SolidNodes& nodes)
{
    std::vector<ElementDof> dofs;
    dofs.reserve(3 * nodes.count);
    for (std::size_t a = 0; a < nodes.count; ++a)
        if (!nodes.isAbsent(a))
            for (int c = 1; c <= 3; ++c)
                dofs.push_back(ElementDof::grid(nodes.rows[a], c));
    return dofs;
}

// How the motion of a node follows those of the nodes the element has, u_a = Σ M·u_b, each in its displacement system:
// itself, or for an absent mid-side node half of each corner of its edge turned into the basic system. `place`: the
// node b among those of translationDofs.
struct NodeShare
{
    std::size_t place = 0;
    base::Mat3 motion = base::Mat3::identity();
};
struct NodeShares
{
    std::size_t count = 0;
    std::array<NodeShare, 2> terms;
};
[[nodiscard]] std::array<NodeShares, MAX_SOLID_NODES> sharesOf(const SolidNodes& nodes)
{
    std::array<std::size_t, MAX_SOLID_NODES> places{};
    std::size_t next = 0;
    for (std::size_t a = 0; a < nodes.count; ++a)
        if (!nodes.isAbsent(a))
            places[a] = next++;
    std::array<NodeShares, MAX_SOLID_NODES> shares{};
    for (std::size_t a = 0; a < nodes.count; ++a)
    {
        if (!nodes.isAbsent(a))
        {
            shares[a].count = 1;
            shares[a].terms[0].place = places[a];
            continue;
        }
        for (const std::size_t end : nodes.ends[a])
            shares[a].terms[shares[a].count++] = {places[end], 0.5 * nodes.cdFrames[end]};
    }
    return shares;
}

// Appends a matrix of every node of the shape (3n × 3n, in the displacement systems) on the nodes the element has:
// K' = Pᵀ·K·P, P the motion of the absent ones (sharesOf).
void appendOnNodes(ElementMatrixBlock& block, std::int64_t row, const SolidNodes& nodes,
                   const std::vector<double>& values)
{
    const std::vector<ElementDof> dofs = translationDofs(nodes);
    if (!nodes.hasAbsent)
    {
        block.append(row, dofs, values);
        return;
    }
    const std::array<NodeShares, MAX_SOLID_NODES> shares = sharesOf(nodes);
    const std::size_t full = 3 * nodes.count;
    const std::size_t size = dofs.size();
    std::vector<double> reduced(size * size, 0.0);
    for (std::size_t a = 0; a < nodes.count; ++a)
        for (std::size_t b = 0; b < nodes.count; ++b)
        {
            base::Mat3 term;
            for (std::size_t i = 0; i < 3; ++i)
                for (std::size_t j = 0; j < 3; ++j)
                    term(i, j) = values[(3 * a + i) * full + 3 * b + j];
            for (std::size_t p = 0; p < shares[a].count; ++p)
                for (std::size_t q = 0; q < shares[b].count; ++q)
                {
                    const NodeShare& left = shares[a].terms[p];
                    const NodeShare& right = shares[b].terms[q];
                    const base::Mat3 carried = left.motion.transposed() * term * right.motion;
                    for (std::size_t i = 0; i < 3; ++i)
                        for (std::size_t j = 0; j < 3; ++j)
                            reduced[(3 * left.place + i) * size + 3 * right.place + j] += carried(i, j);
                }
        }
    block.append(row, dofs, reduced);
}

// The same for the forces on every node (3n values): f' = Pᵀ·f.
void appendOnNodes(ElementVectorBlock& block, std::int64_t row, const SolidNodes& nodes,
                   const std::vector<double>& values)
{
    const std::vector<ElementDof> dofs = translationDofs(nodes);
    if (!nodes.hasAbsent)
    {
        block.append(row, dofs, values);
        return;
    }
    const std::array<NodeShares, MAX_SOLID_NODES> shares = sharesOf(nodes);
    std::vector<double> reduced(dofs.size(), 0.0);
    for (std::size_t a = 0; a < nodes.count; ++a)
        for (std::size_t p = 0; p < shares[a].count; ++p)
        {
            const NodeShare& share = shares[a].terms[p];
            const base::Vec3 force =
                share.motion.transposed() * base::Vec3{values[3 * a], values[3 * a + 1], values[3 * a + 2]};
            for (std::size_t i = 0; i < 3; ++i)
                reduced[3 * share.place + i] += force[i];
        }
    block.append(row, dofs, reduced);
}

// The displacement of node a in its displacement system: that of its grid point, or of the middle of its edge.
[[nodiscard]] base::Vec3 displacementOf(const SolidNodes& nodes, std::size_t a, const NodalDisplacements& displacements)
{
    const auto ofGrid = [&](std::size_t node)
    {
        base::Vec3 cd{};
        for (std::size_t i = 0; i < 3; ++i)
            cd[i] = displacements.valueAt(ElementDof::grid(nodes.rows[node], static_cast<int>(i) + 1));
        return cd;
    };
    if (!nodes.isAbsent(a))
        return ofGrid(a);
    const std::size_t first = nodes.ends[a][0];
    const std::size_t second = nodes.ends[a][1];
    return 0.5 * (nodes.cdFrames[first] * ofGrid(first) + nodes.cdFrames[second] * ofGrid(second));
}

// K_CD = Tᵀ·K·T, block by block, into `values` (row-major, 3n × 3n).
void toDisplacementSystems(const SolidElementData& data, const SolidMatrix& k, std::vector<double>& values)
{
    const std::size_t n = data.nodes.count;
    const std::size_t size = 3 * n;
    values.assign(size * size, 0.0);
    std::array<base::Mat3, MAX_SOLID_NODES> t{};
    for (std::size_t a = 0; a < n; ++a)
        t[a] = toMaterialSystem(data, a);
    for (std::size_t a = 0; a < n; ++a)
        for (std::size_t b = 0; b < n; ++b)
        {
            base::Mat3 block;
            for (std::size_t i = 0; i < 3; ++i)
                for (std::size_t j = 0; j < 3; ++j)
                    block(i, j) = k(3 * a + i, 3 * b + j);
            const base::Mat3 carried = t[a].transposed() * block * t[b];
            for (std::size_t i = 0; i < 3; ++i)
                for (std::size_t j = 0; j < 3; ++j)
                    values[(3 * a + i) * size + 3 * b + j] = carried(i, j);
        }
}

// The temperature change T − T0 of each node of an element (SolidElementKernel.hpp, thermal loads).
using NodeTemperatureChanges = std::array<double, MAX_SOLID_NODES>;

[[nodiscard]] Resolution<NodeTemperatureChanges> resolveTemperatureChanges(const ElementBatchView& view,
                                                                           std::int64_t row,
                                                                           const SolidElementData& data,
                                                                           const ElementTemperatures& temperatures)
{
    using Result = Resolution<NodeTemperatureChanges>;
    NodeTemperatureChanges changes{};
    if (temperatures.isCombination())
        return combinedChangeOf(
            temperatures, changes,
            [&](const ElementTemperatures& term) { return resolveTemperatureChanges(view, row, data, term); },
            [](NodeTemperatureChanges& sum, const NodeTemperatureChanges& part, double factor)
            {
                for (std::size_t a = 0; a < sum.size(); ++a)
                    sum[a] += factor * part[a];
            });
    // A subcase with element deformations and no temperature load: no thermal strain (DEFORM loads no solid).
    if (!temperatures.hasTemperatureLoad)
        return Result::success(changes);
    for (std::size_t a = 0; a < data.nodes.count; ++a)
    {
        if (data.nodes.isAbsent(a))
        {
            // Its corners come before it.
            changes[a] = 0.5 * (changes[data.nodes.ends[a][0]] + changes[data.nodes.ends[a][1]]);
            continue;
        }
        const std::int32_t node = data.nodes.rows[a];
        const std::optional<double> load = temperatures.load.atGridRow(node);
        if (!load)
            return Result::failure(elementProblem(
                view, row, problem_code::INVALID_FIELD, "TemperatureSelection(LOAD)",
                base::concatenate({"expected a temperature at grid point ", std::to_string(data.nodes.ids[a]),
                                   " of the solid in the thermal load set, found none (no NodeTemperatureLoad, no "
                                   "DefaultTemperatureLoad); "
                                   "give the grid point a NodeTemperatureLoad or the set a DefaultTemperatureLoad"})));
        const double initial = temperatures.initial.isEmpty()
                                   ? data.section.referenceTemperature
                                   : temperatures.initial.atGridRow(node).value_or(data.section.referenceTemperature);
        changes[a] = *load - initial;
    }
    return Result::success(changes);
}

// D·ε_T for a temperature change ΔT (ε_T = a·ΔT, SolidSection::expansion), in the material system.
[[nodiscard]] Voigt6 thermalStressOf(const SolidSection& section, double change)
{
    Voigt6 stress{};
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 6; ++j)
            stress[i] += section.elasticity(i, j) * section.expansion[j] * change;
    return stress;
}

// The temperature change at a parent point: Σ N_a(point)·ΔT_a.
[[nodiscard]] double changeAt(const SolidElementData& data, const NodeTemperatureChanges& changes, ParentPoint point)
{
    const SolidShapeValues values = solidShapeAt(data.nodes.shape, point);
    double change = 0.0;
    for (std::size_t a = 0; a < data.nodes.count; ++a)
        change += values.n[a] * changes[a];
    return change;
}

// The thermal stress at each recovery place of the formulation (SolidResponse: the centre, then the corners, whose
// temperature change is that of their node).
[[nodiscard]] std::array<Voigt6, MAX_SOLID_RECOVERY_POINTS> placeThermalStresses(const SolidElementData& data,
                                                                                 const NodeTemperatureChanges& changes)
{
    std::array<Voigt6, MAX_SOLID_RECOVERY_POINTS> stresses{};
    stresses[0] = thermalStressOf(data.section, changeAt(data, changes, solidCentre(data.nodes.shape)));
    const std::size_t corners = solidCornerCount(data.nodes.shape);
    for (std::size_t c = 0; c < corners; ++c)
        stresses[1 + c] = thermalStressOf(data.section, changes[c]);
    return stresses;
}

// The stresses of a preload at the points of the rule of the differential stiffness (solidMassRule), in the material
// system.
using PreloadStresses = std::array<Voigt6, std::tuple_size_v<decltype(SolidRule::points)>>;

// Whether the stresses of a formulation are those of its 2 × 2 × 2 Gauss points, which its corner values extrapolate
// (hexaGaussExtrapolationWeight): the 8-node SolidHexa with its incompatible modes, and the 20-node one with the
// reduced rule, whose strains away from these points show its zero-energy modes. The trilinear functions of the corners
// then give them back at the Gauss points, and their linear variation anywhere else.
bool takesPreloadStressFromCorners(const SolidElementData& data) noexcept
{
    return (data.nodes.shape == SolidShape::Hexa8 && data.section.integration == SolidIntegration::Standard) ||
           (data.nodes.shape == SolidShape::Hexa20 && data.section.integration == SolidIntegration::ReducedGauss);
}

// The preload stresses from the corner values of the recovery, D·(ε_c + ε_modes,c − a·ΔT_c), D the elasticity of the
// section (that of the element, or its rate for a designed constant). Without `hasFreeStrain` the strains are rates,
// which the free strain a·ΔT does not enter.
PreloadStresses preloadStressesFromCorners(const SolidElementData& data, const SolidResponse& response,
                                           std::span<const double> displacement,
                                           const std::optional<NodeTemperatureChanges>& changes, const SolidRule& rule,
                                           bool hasFreeStrain = true)
{
    constexpr std::size_t CORNERS = 8;
    std::array<Voigt6, CORNERS> atCorners{};
    for (std::size_t c = 0; c < CORNERS; ++c)
    {
        Voigt6 strain = response.strain[1 + c].apply(displacement);
        if (changes)
        {
            for (std::size_t k = 0; k < 6 && hasFreeStrain; ++k)
                strain[k] -= data.section.expansion[k] * (*changes)[c];
            if (response.hasThermalModes)
            {
                const Voigt6 modes =
                    response.thermalStrain[1 + c].apply(std::span<const double>(changes->data(), data.nodes.count));
                for (std::size_t k = 0; k < 6; ++k)
                    strain[k] += modes[k];
            }
        }
        atCorners[c] = stressOf(data.section, strain);
    }
    PreloadStresses stresses{};
    for (std::size_t p = 0; p < rule.count; ++p)
    {
        const SolidShapeValues corners = solidShapeAt(SolidShape::Hexa8, rule.points[p].point);
        for (std::size_t c = 0; c < CORNERS; ++c)
            for (std::size_t k = 0; k < 6; ++k)
                stresses[p][k] += corners.n[c] * atCorners[c][k];
    }
    return stresses;
}

// The preload stresses D·(B(p)·u − a·ΔT(p)) of an isoparametric solid at each point.
PreloadStresses preloadStressesAtPoints(const SolidElementData& data, std::span<const double> displacement,
                                        const std::optional<NodeTemperatureChanges>& changes, const SolidRule& rule)
{
    PreloadStresses stresses{};
    for (std::size_t p = 0; p < rule.count; ++p)
    {
        const ParentPoint& point = rule.points[p].point;
        Voigt6 strain = isoparametricStrainAt(data.nodes.shape, data.positionsInMaterialSystem(), point, displacement);
        if (changes)
        {
            const double change = changeAt(data, *changes, point);
            for (std::size_t k = 0; k < 6; ++k)
                strain[k] -= data.section.expansion[k] * change;
        }
        stresses[p] = stressOf(data.section, strain);
    }
    return stresses;
}

[[nodiscard]] std::string unsupportedPressure(const ElementBatchView& view, const ElementPressure& pressure,
                                              const SolidElementData* data, const char*& field)
{
    field = "frameId";
    if (pressure.hasDirection)
        return "expected a pressure normal to the face, found a direction (FacePressureLoad.frameId or "
               "FacePressureLoad.directionX-FacePressureLoad.directionZ); loads along a vector are not "
               "supported on solids yet";
    field = "node1";
    if (pressure.faceNodes.empty())
        return "expected the face of the solid (face_nodes of pressureTable, from FacePressureLoad.node1 and "
               "FacePressureLoad.node3 or "
               "FacePressureLoad.node4), found none; a FacePressureLoad on a solid needs "
               "FacePressureLoad.node1 and "
               "FacePressureLoad.node3 (FacePressureLoad.node4 for a tetrahedron)";
    if (data != nullptr && !findSolidFace(data->nodes.shape, data->nodes.ids, pressure.faceNodes))
    {
        std::string corners;
        for (const std::int32_t id : pressure.faceNodes)
            corners.append(corners.empty() ? "" : ", ").append(std::to_string(id));
        return base::concatenate({"expected the corners of a face of ", view.card(), " ",
                                  std::to_string(view.elementId(pressure.elementRow)), ", found grid points ", corners,
                                  "; give FacePressureLoad.node1 and FacePressureLoad.node3 "
                                  "(FacePressureLoad.node4) of one of its faces"});
    }
    return {};
}

} // namespace

const SolidRule& solidMassRule(SolidShape shape)
{
    switch (shape)
    {
    case SolidShape::Tetra4:
        return tetrahedronRule(2);
    case SolidShape::Tetra10:
        return tetrahedronRule(4);
    case SolidShape::Penta6:
        return pentahedronRule(2, 2);
    case SolidShape::Penta15:
        return pentahedronRule(4, 3);
    case SolidShape::Pyram5:
        return hexahedronRule(3);
    case SolidShape::Pyram13:
        return hexahedronRule(4);
    case SolidShape::Hexa8:
        return hexahedronRule(2);
    case SolidShape::Hexa20:
        return hexahedronRule(3);
    }
    return hexahedronRule(2);
}

SolidElementKernel::Columns::Columns(const ElementBatchView& view) : connectivity(view), sections(view) {}

Resolution<SolidElementData> SolidElementKernel::resolve(const ElementBatchView& view, const Columns& columns,
                                                         std::int64_t row) const
{
    using Result = Resolution<SolidElementData>;
    Resolution<SolidNodes> nodes = resolveSolidNodes(view, columns.connectivity, row, m_shapes);
    if (!nodes)
        return Result::failure(std::move(nodes.problem));
    Resolution<SolidSection> section = resolveSolidSection(view, columns.sections, row, nodes.value->shape);
    if (!section)
        return Result::failure(std::move(section.problem));
    SolidElementData data;
    data.nodes = *nodes.value;
    data.section = *section.value;
    const base::Mat3 axesT = data.section.axes.transposed();
    for (std::size_t a = 0; a < data.nodes.count; ++a)
        data.materialPositions[a] = axesT * (data.nodes.positions[a] - data.nodes.positions[0]);

    const SolidShape shape = data.nodes.shape;
    if (solidJacobianSign(shape, data.positionsInMaterialSystem(), solidMassRule(shape), true,
                          SOLID_JACOBIAN_TOLERANCE) == 0)
        return Result::failure(elementProblem(
            view, row, problem_code::DEGENERATE_GEOMETRY, "node1",
            base::concatenate({"expected a ", view.card(),
                               " whose volume map keeps one orientation (a Jacobian of one sign, away from zero), "
                               "found it flat, folded or with its corners out of the card's order; correct the grid "
                               "points or their order"})));
    return Result::success(std::move(data));
}

void SolidElementKernel::check(const ElementBatchView& view, base::DiagnosticSink& sink) const
{
    const Columns columns(view);
    checkEveryRow(view, sink, [&](std::int64_t row) { return resolve(view, columns, row); });
}

void SolidElementKernel::computeStiffness(const ElementBatchView& view, ElementRange range,
                                          ElementMatrixBlock& block) const
{
    const Columns columns(view);
    const auto response = std::make_unique<SolidResponse>();
    std::vector<double> values;
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const SolidElementData data = resolve(view, columns, row).required();
        formulate(m_formulation, data, SolidResponseParts::Stiffness, *response);
        toDisplacementSystems(data, response->stiffness, values);
        appendOnNodes(block, row, data.nodes, values);
    }
}

namespace
{

// The mass of an element without some of its mid-side nodes, from the scalar mass of every node of its shape: reduced
// to the nodes it has (half of an absent one to each corner of its edge), then lumped on them, so that a lumped mass
// stays diagonal.
void appendReducedMass(std::int64_t row, const SolidElementData& data, const MassOptions& options,
                       ElementMatrixBlock& block, const SolidMatrix& scalar)
{
    const SolidNodes& nodes = data.nodes;
    const std::array<NodeShares, MAX_SOLID_NODES> shares = sharesOf(nodes);
    std::vector<base::Vec3> positions; // of the nodes the element has
    std::vector<base::Mat3> frames;
    for (std::size_t a = 0; a < nodes.count; ++a)
        if (!nodes.isAbsent(a))
        {
            positions.push_back(data.positionsInMaterialSystem()[a]);
            frames.push_back(nodes.cdFrames[a]);
        }
    const std::size_t n = positions.size();
    const auto reduced = std::make_unique<SolidMatrix>();
    reduced->reset(n);
    for (std::size_t a = 0; a < nodes.count; ++a)
        for (std::size_t b = 0; b < nodes.count; ++b)
            for (std::size_t p = 0; p < shares[a].count; ++p)
                for (std::size_t q = 0; q < shares[b].count; ++q)
                    (*reduced)(shares[a].terms[p].place, shares[b].terms[q].place) +=
                        scalar(a, b) / static_cast<double>(shares[a].count * shares[b].count);
    if (options.formulation == MassFormulation::Lumped)
        lumpSolidMass(*reduced, positions);
    std::vector<double> values(9 * n * n, 0.0);
    for (std::size_t a = 0; a < n; ++a)
        for (std::size_t b = 0; b < n; ++b)
        {
            const base::Mat3 term = (*reduced)(a, b) * (frames[a].transposed() * frames[b]);
            for (std::size_t i = 0; i < 3; ++i)
                for (std::size_t j = 0; j < 3; ++j)
                    values[(3 * a + i) * 3 * n + 3 * b + j] = term(i, j);
        }
    block.append(row, translationDofs(nodes), values);
}

void appendMass(std::int64_t row, const SolidElementData& data, double density, const MassOptions& options,
                ElementMatrixBlock& block, SolidMatrix& scalar, SolidMatrix& mass, std::vector<double>& values)
{
    const std::size_t n = data.nodes.count;
    buildScalarMass(data.nodes.shape, data.positionsInMaterialSystem(), density, solidMassRule(data.nodes.shape),
                    scalar);
    if (data.nodes.hasAbsent)
    {
        appendReducedMass(row, data, options, block, scalar);
        return;
    }
    if (options.formulation == MassFormulation::Lumped)
        lumpSolidMass(scalar, data.positionsInMaterialSystem());
    mass.reset(3 * n);
    for (std::size_t a = 0; a < n; ++a)
        for (std::size_t b = 0; b < n; ++b)
            for (std::size_t i = 0; i < 3; ++i)
                mass(3 * a + i, 3 * b + i) = scalar(a, b);
    toDisplacementSystems(data, mass, values);
    block.append(row, translationDofs(data.nodes), values);
}
Mat6 poissonElasticityRate(double young, double nu)
{
    const double denominator = (1.0 + nu) * (1.0 - 2.0 * nu);
    const double lambdaRate = young * (1.0 + 2.0 * nu * nu) / (denominator * denominator);
    const double muRate = -young / (2.0 * (1.0 + nu) * (1.0 + nu));
    Mat6 rate;
    for (std::size_t i = 0; i < 3; ++i)
    {
        for (std::size_t j = 0; j < 3; ++j)
            rate(i, j) = lambdaRate;
        rate(i, i) += 2.0 * muRate;
        rate(i + 3, i + 3) = muRate;
    }
    return rate;
}
} // namespace

bool SolidElementKernel::stiffnessFieldDerivative(const ElementBatchView& view, std::int64_t row,
                                                  const DesignedField& field, ElementMatrixBlock& block) const
{
    if (field.card != "IsoMat" || (field.column != "youngsModulus" && field.column != "poissonRatio"))
        return false;
    auto data = resolve(view, Columns(view), row).required();
    const double young = data.section.youngModulus;
    if (field.id != data.section.materialId || !(young > 0.0))
        return false;
    const double nu = data.section.poissonRatio;
    auto response = std::make_unique<SolidResponse>();
    if (field.column == "youngsModulus")
    {
        // At fixed nu the whole element energy is homogeneous of degree one in E, including EAS condensation.
        data.section.elasticity = isotropicSolidMatrix(1.0, nu);
        formulate(m_formulation, data, SolidResponseParts::Stiffness, *response);
    }
    else
    {
        const Mat6 rate = poissonElasticityRate(young, nu);
        if (data.nodes.shape == SolidShape::Hexa8 && data.section.integration == SolidIntegration::Standard)
            incompatibleHexaStiffnessRate(data.positionsInMaterialSystem(), data.section.elasticity, rate,
                                          response->stiffness);
        else
        {
            data.section.elasticity = rate;
            formulate(m_formulation, data, SolidResponseParts::Stiffness, *response);
        }
    }
    std::vector<double> values;
    toDisplacementSystems(data, response->stiffness, values);
    appendOnNodes(block, row, data.nodes, values);
    return true;
}

bool SolidElementKernel::massFieldDerivative(const ElementBatchView& view, std::int64_t row, const DesignedField& field,
                                             const MassOptions& options, ElementMatrixBlock& block) const
{
    if (field.card == "IsoMat" && (field.column == "youngsModulus" || field.column == "poissonRatio"))
        return true; // fixed geometry: the classic mass depends only on density
    if ((field.card != "IsoMat" && field.card != "AnisoMat3D" && field.card != "OrthoMat3D") ||
        field.column != "density")
        return false;
    const auto data = resolve(view, Columns(view), row).required();
    if (field.id != data.section.materialId)
        return false;
    const auto scalar = std::make_unique<SolidMatrix>();
    const auto mass = std::make_unique<SolidMatrix>();
    std::vector<double> values;
    appendMass(row, data, 1.0, options, block, *scalar, *mass, values);
    return true;
}

void SolidElementKernel::computeMass(const ElementBatchView& view, ElementRange range, const MassOptions& options,
                                     ElementMatrixBlock& block) const
{
    const Columns columns(view);
    const auto scalar = std::make_unique<SolidMatrix>();
    const auto mass = std::make_unique<SolidMatrix>();
    std::vector<double> values;
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const SolidElementData data = resolve(view, columns, row).required();
        appendMass(row, data, data.section.density, options, block, *scalar, *mass, values);
    }
}

void SolidElementKernel::recover(const ElementBatchView& view, ElementRange range, ElementOutput output,
                                 const NodalDisplacements& displacements, ElementResultBlock& block) const
{
    const std::array<RecoveryOutput, 1> outputs{RecoveryOutput::of(output)};
    recoverOutputs(view, range, outputs, displacements, std::span<ElementResultBlock>(&block, 1));
}

// PERFORMANCE: the rows at rest of a block of cases formulated every element again for its stresses and for its
// strains; here once for both, each output's rows those of its recovery alone (the same response and displacements).
void SolidElementKernel::recoverOutputs(const ElementBatchView& view, ElementRange range,
                                        std::span<const RecoveryOutput> outputs,
                                        const NodalDisplacements& displacements,
                                        std::span<ElementResultBlock> blocks) const
{
    for (std::size_t k = 0; k < outputs.size(); ++k)
    {
        if (outputs[k].isLayer || solidOutputColumns(outputs[k].output).empty())
            throw std::invalid_argument(
                "solid recovery: expected stresses or strains, found another output kind (a bug of O_o_Solver: "
                "report it)");
        blocks[k].reset(solidOutputColumns(outputs[k].output));
    }
    const Columns columns(view);
    const auto response = std::make_unique<SolidResponse>();
    std::array<double, MAX_SOLID_DOFS> u{};
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const SolidElementData data = resolve(view, columns, row).required();
        formulate(m_formulation, data, SolidResponseParts::Recovery, *response);
        for (std::size_t a = 0; a < data.nodes.count; ++a)
        {
            const base::Vec3 material = toMaterialSystem(data, a) * displacementOf(data.nodes, a, displacements);
            for (std::size_t i = 0; i < 3; ++i)
                u[3 * a + i] = material[i];
        }
        std::array<Voigt6, MAX_SOLID_RECOVERY_POINTS> thermal{};
        std::array<Voigt6, MAX_SOLID_RECOVERY_POINTS> modeStrains{};
        std::span<const Voigt6> thermalStresses;
        std::span<const Voigt6> thermalModeStrains;
        if (displacements.temperatures != nullptr)
        {
            const NodeTemperatureChanges changes =
                resolveTemperatureChanges(view, row, data, *displacements.temperatures).required();
            thermal = placeThermalStresses(data, changes);
            thermalStresses = std::span<const Voigt6>(thermal.data(), response->pointCount);
            if (response->hasThermalModes)
            {
                // The internal modes' strain under the thermal load (SolidResponse): part of the total strain, and
                // of the stress D·(ε − ε_T).
                for (std::size_t p = 0; p < response->pointCount; ++p)
                {
                    modeStrains[p] =
                        response->thermalStrain[p].apply(std::span<const double>(changes.data(), data.nodes.count));
                    const Voigt6 modeStress = stressOf(data.section, modeStrains[p]);
                    for (std::size_t k = 0; k < 6; ++k)
                        thermal[p][k] -= modeStress[k];
                }
                thermalModeStrains = std::span<const Voigt6>(modeStrains.data(), response->pointCount);
            }
        }
        for (std::size_t k = 0; k < outputs.size(); ++k)
            appendSolidRows(blocks[k], row, view.elementId(row),
                            std::span<const std::int32_t>(data.nodes.ids.data(), solidCornerCount(data.nodes.shape)),
                            *response, std::span<const double>(u.data(), 3 * data.nodes.count), outputs[k].output,
                            thermalStresses, thermalModeStrains);
    }
}

// PERFORMANCE: the recovery matrices of a solid from the operators of one formulation, where the vectorised recovery
// would take 1 + 3n recoveries at unit displacements (each building the formulation again: 25 for a CHEXA8, 31 for a
// CTETRA10) per output.
bool SolidElementKernel::recoverySlopesOfOutputs(const ElementBatchView& view, std::int64_t row,
                                                 std::span<const RecoveryOutput> outputs,
                                                 std::span<RecoverySlopes> slopes) const
{
    for (const RecoveryOutput& output : outputs)
        if (output.isLayer || solidOutputColumns(output.output).empty())
            throw std::invalid_argument(
                "solid recovery slopes: expected stresses or strains, found another output kind (a bug of "
                "O_o_Solver: report it)");
    const Columns columns(view);
    const SolidElementData data = resolve(view, columns, row).required();
    const auto response = std::make_unique<SolidResponse>();
    formulate(m_formulation, data, SolidResponseParts::Recovery, *response);
    const std::vector<ElementDof> dofs = translationDofs(data.nodes);
    std::array<base::Mat3, MAX_SOLID_NODES> toMaterial{};
    for (std::size_t a = 0; a < data.nodes.count; ++a)
        toMaterial[a] = toMaterialSystem(data, a);
    const std::array<NodeShares, MAX_SOLID_NODES> shares = sharesOf(data.nodes);
    const std::size_t corners = solidCornerCount(data.nodes.shape);
    for (std::size_t k = 0; k < outputs.size(); ++k)
    {
        const bool isStress = outputs[k].output == ElementOutput::Stresses;
        RecoverySlopes& outputSlopes = slopes[k];
        outputSlopes.reset(dofs, solidOutputColumns(outputs[k].output).size());
        for (std::size_t point = 0; point < response->pointCount; ++point)
        {
            ResultPlace place;
            place.nodeId = point == 0 || point > corners ? 0 : data.nodes.ids[point - 1];
            const std::size_t r = outputSlopes.appendRow(place);
            const SolidOperator& op = isStress ? response->stress[point] : response->strain[point];
            for (std::size_t c = 0; c < 6; ++c)
            {
                const std::span<double> slope = outputSlopes.slopes(r, c);
                for (std::size_t a = 0; a < data.nodes.count; ++a)
                {
                    base::Vec3 ofNode{}; // along the displacement system of the node
                    for (std::size_t j = 0; j < 3; ++j)
                        for (std::size_t i = 0; i < 3; ++i)
                            ofNode[j] += op(c, 3 * a + i) * toMaterial[a](i, j);
                    if (!data.nodes.hasAbsent)
                    {
                        for (std::size_t j = 0; j < 3; ++j)
                            slope[3 * a + j] = ofNode[j];
                        continue;
                    }
                    for (std::size_t p = 0; p < shares[a].count; ++p)
                    {
                        const NodeShare& share = shares[a].terms[p];
                        const base::Vec3 carried = share.motion.transposed() * ofNode;
                        for (std::size_t j = 0; j < 3; ++j)
                            slope[3 * share.place + j] += carried[j];
                    }
                }
            }
        }
    }
    return true;
}

void SolidElementKernel::computeDifferentialStiffness(const ElementBatchView& view, ElementRange range,
                                                      const NodalDisplacements& preload,
                                                      ElementMatrixBlock& block) const
{
    differential(view, range, preload, nullptr, block);
}

bool SolidElementKernel::differentialStiffnessFieldDerivative(const ElementBatchView& view, std::int64_t row,
                                                              const DesignedField& field,
                                                              const NodalDisplacements& preload,
                                                              ElementMatrixBlock& block) const
{
    return differential(view, {row, row + 1}, preload, &field, block);
}

bool SolidElementKernel::differential(const ElementBatchView& view, ElementRange range,
                                      const NodalDisplacements& preload, const DesignedField* field,
                                      ElementMatrixBlock& block) const
{
    const Columns columns(view);
    const auto response = std::make_unique<SolidResponse>();
    const auto differential = std::make_unique<SolidMatrix>();
    std::array<double, MAX_SOLID_DOFS> u{};
    std::vector<double> values;
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        auto data = resolve(view, columns, row).required();
        if (field != nullptr &&
            (field->card == "IsoMat" || field->card == "AnisoMat3D" || field->card == "OrthoMat3D") &&
            field->column == "density" && field->id == data.section.materialId)
            continue;
        // The recovery of the formulation, made before a designed constant replaces the elasticity below: its strains
        // do not depend on Young's modulus (those of the incompatible modes depend on Poisson's ratio).
        const bool isFromCorners = takesPreloadStressFromCorners(data);
        std::unique_ptr<SolidResponse> strainRates;
        Mat6 elasticityOfRates;
        if (isFromCorners)
            formulate(m_formulation, data, SolidResponseParts::Recovery, *response);
        if (field != nullptr)
        {
            if (field->id != data.section.materialId || field->card != "IsoMat" || !(data.section.youngModulus > 0.0))
                return false;
            if (field->column == "youngsModulus")
                data.section.elasticity = isotropicSolidMatrix(1.0, data.section.poissonRatio);
            else if (field->column == "poissonRatio")
            {
                const Mat6 rate = poissonElasticityRate(data.section.youngModulus, data.section.poissonRatio);
                // The strains of the incompatible modes move with Poisson's ratio too.
                if (data.nodes.shape == SolidShape::Hexa8 && isFromCorners)
                {
                    strainRates = std::make_unique<SolidResponse>();
                    incompatibleHexaStrainRates(data.positionsInMaterialSystem(), data.section.elasticity,
                                                data.section.expansion, rate, *strainRates);
                }
                elasticityOfRates = data.section.elasticity;
                data.section.elasticity = rate;
            }
            else
                return false;
        }
        for (std::size_t a = 0; a < data.nodes.count; ++a)
        {
            const base::Vec3 material = toMaterialSystem(data, a) * displacementOf(data.nodes, a, preload);
            for (std::size_t i = 0; i < 3; ++i)
                u[3 * a + i] = material[i];
        }
        const auto displacement = std::span<const double>(u.data(), 3 * data.nodes.count);
        std::optional<NodeTemperatureChanges> changes;
        if (preload.temperatures != nullptr)
            changes = resolveTemperatureChanges(view, row, data, *preload.temperatures).required();
        const SolidRule& rule = solidMassRule(data.nodes.shape);
        PreloadStresses stresses = isFromCorners
                                       ? preloadStressesFromCorners(data, *response, displacement, changes, rule)
                                       : preloadStressesAtPoints(data, displacement, changes, rule);
        if (strainRates != nullptr)
        {
            data.section.elasticity = elasticityOfRates;
            const PreloadStresses moved =
                preloadStressesFromCorners(data, *strainRates, displacement, changes, rule, false);
            for (std::size_t p = 0; p < rule.count; ++p)
                for (std::size_t k = 0; k < 6; ++k)
                    stresses[p][k] += moved[p][k];
        }
        buildInitialStressStiffness(data.nodes.shape, data.positionsInMaterialSystem(),
                                    std::span<const Voigt6>(stresses.data(), rule.count), rule, *differential);
        toDisplacementSystems(data, *differential, values);
        appendOnNodes(block, row, data.nodes, values);
    }
    return true;
}

void SolidElementKernel::checkPressureLoads(const ElementBatchView& view, std::span<const ElementPressure> pressures,
                                            base::DiagnosticSink& sink) const
{
    const Columns columns(view);
    for (const ElementPressure& pressure : pressures)
    {
        const Resolution<SolidElementData> data = resolve(view, columns, pressure.elementRow);
        const char* field = "node1";
        std::string reason = unsupportedPressure(view, pressure, data ? &*data.value : nullptr, field);
        if (reason.empty())
            continue;
        base::Diagnostic diagnostic;
        diagnostic.code = "unsupported-load";
        diagnostic.card = std::string(pressure.card);
        diagnostic.id = pressure.setId;
        diagnostic.field = field;
        diagnostic.message = base::concatenate(
            {std::move(reason), " (on ", view.card(), " ", std::to_string(view.elementId(pressure.elementRow)), ")"});
        sink.report(std::move(diagnostic));
    }
}

void SolidElementKernel::computePressureLoads(const ElementBatchView& view, std::span<const ElementPressure> pressures,
                                              ElementVectorBlock& block) const
{
    const Columns columns(view);
    std::vector<ElementDof> dofs;
    std::vector<double> values;
    for (const ElementPressure& pressure : pressures)
    {
        const SolidElementData data = resolve(view, columns, pressure.elementRow).required();
        const char* field = "node1";
        const std::string reason = unsupportedPressure(view, pressure, &data, field);
        if (!reason.empty())
            throw std::invalid_argument(
                base::concatenate({view.card(), " ", std::to_string(view.elementId(pressure.elementRow)), ": ", reason,
                                   " (the loads facet was called on a pressure checkPressureLoads() refuses: a bug "
                                   "of O_o_Solver, report it)"}));
        const SolidFaceNodes face = *findSolidFace(data.nodes.shape, data.nodes.ids, pressure.faceNodes);
        const SolidFaceLoads loads = solidPressureLoads(
            data.nodes.shape, std::span<const base::Vec3>(data.nodes.positions.data(), data.nodes.count), face,
            pressure.cornerPressures);
        dofs.clear();
        values.clear();
        const auto add = [&](std::size_t node, const base::Vec3& force)
        {
            const base::Vec3 cd = data.nodes.cdFrames[node].transposed() * force;
            for (int c = 1; c <= 3; ++c)
            {
                dofs.push_back(ElementDof::grid(data.nodes.rows[node], c));
                values.push_back(cd[static_cast<std::size_t>(c - 1)]);
            }
        };
        for (std::size_t k = 0; k < loads.count; ++k)
        {
            const std::size_t node = loads.nodes[k];
            if (!data.nodes.isAbsent(node))
                add(node, loads.forces[k]);
            else
                for (const std::size_t end : data.nodes.ends[node])
                    add(end, 0.5 * loads.forces[k]);
        }
        block.append(pressure.elementRow, dofs, values);
    }
}

std::optional<PressureSurface> SolidElementKernel::pressureSurfaceOf(const ElementBatchView& view,
                                                                     const ElementPressure& pressure) const
{
    const Columns columns(view);
    const SolidElementData data = resolve(view, columns, pressure.elementRow).required();
    const std::optional<SolidFaceNodes> face = findSolidFace(data.nodes.shape, data.nodes.ids, pressure.faceNodes);
    if (!face)
        return std::nullopt;
    PressureSurface surface;
    surface.cornerCount = face->cornerCount;
    surface.nodeCount = face->count;
    for (std::size_t k = 0; k < face->count; ++k)
        surface.gridRows[k] = data.nodes.rows[face->nodes[k]];
    // A positive pressure acts against the outward normal.
    const std::span<const base::Vec3> positions(data.nodes.positions.data(), data.nodes.count);
    surface.side = isSolidFaceOutward(data.nodes.shape, positions, *face) ? -1.0 : 1.0;
    return surface;
}

void SolidElementKernel::checkThermalLoads(const ElementBatchView& view, const ElementTemperatures& temperatures,
                                           base::DiagnosticSink& sink) const
{
    const Columns columns(view);
    for (std::int64_t row = 0; row < view.rowCount(); ++row)
    {
        const Resolution<SolidElementData> data = resolve(view, columns, row);
        if (!data)
            continue; // check() reports the element itself
        Resolution<NodeTemperatureChanges> changes = resolveTemperatureChanges(view, row, *data.value, temperatures);
        if (!changes)
            sink.report(std::move(changes.problem));
    }
}

void SolidElementKernel::computeThermalLoads(const ElementBatchView& view, ElementRange range,
                                             const ElementTemperatures& temperatures, ElementVectorBlock& block) const
{
    const Columns columns(view);
    const auto response = std::make_unique<SolidResponse>();
    SolidOperator b;
    std::vector<double> values;
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const SolidElementData data = resolve(view, columns, row).required();
        const NodeTemperatureChanges changes = resolveTemperatureChanges(view, row, data, temperatures).required();
        const std::size_t n = data.nodes.count;
        const SolidShape shape = data.nodes.shape;
        const std::span<const base::Vec3> positions = data.positionsInMaterialSystem();
        const SolidRule& rule = solidMassRule(shape);
        // The mean change over the volume, ΔT̄ = ∫ ΔT dV / V.
        double volume = 0.0;
        double integral = 0.0;
        for (const SolidQuadraturePoint& point : rule.all())
        {
            const ShapeGradients gradients = shapeGradientsAt(shape, positions, point.point);
            const double weight = std::abs(gradients.determinant) * point.weight;
            double change = 0.0;
            for (std::size_t a = 0; a < n; ++a)
                change += gradients.shape.n[a] * changes[a];
            volume += weight;
            integral += weight * change;
        }
        const double mean = volume > 0.0 ? integral / volume : 0.0;
        // f = K·u_T + Σ_g Bᵀ·(D·a·(ΔT(g) − ΔT̄))·|det J|·w_g in the material system (initial strains, Zienkiewicz &
        // Taylor vol. 1 §6.2): the constant part through the element's own stiffness and the free expansion u_T of
        // the strain a·ΔT̄ (u_T(x) = ε̄·x, ε̄ the strain tensor), which every formulation reproduces exactly, so that a
        // uniform change loads the element as its own constant strain does; the variation inside the element through
        // the isoparametric B, plus, for a formulation with internal modes, their condensed share
        // (SolidResponse::thermalLoad; a uniform change does no work on the incompatible modes of the SolidHexa).
        std::array<double, MAX_SOLID_DOFS> material{};
        const bool isLoaded = std::any_of(changes.begin(), changes.begin() + static_cast<std::ptrdiff_t>(n),
                                          [](double change) { return change != 0.0; });
        if (isLoaded)
            formulate(m_formulation, data, SolidResponseParts::Stiffness, *response);
        if (isLoaded && mean != 0.0)
        {
            const Voigt6& a = data.section.expansion;
            const base::Mat3 strain = base::matrixFromRows(
                {a[0], 0.5 * a[3], 0.5 * a[5]}, {0.5 * a[3], a[1], 0.5 * a[4]}, {0.5 * a[5], 0.5 * a[4], a[2]});
            std::array<double, MAX_SOLID_DOFS> expansion{};
            for (std::size_t node = 0; node < n; ++node)
            {
                const base::Vec3 u = mean * (strain * positions[node]);
                for (std::size_t i = 0; i < 3; ++i)
                    expansion[3 * node + i] = u[i];
            }
            for (std::size_t i = 0; i < 3 * n; ++i)
                for (std::size_t j = 0; j < 3 * n; ++j)
                    material[i] += response->stiffness(i, j) * expansion[j];
        }
        if (isLoaded && response->hasThermalModes)
            for (std::size_t i = 0; i < 3 * n; ++i)
                for (std::size_t node = 0; node < n; ++node)
                    material[i] += response->thermalLoad[i * n + node] * changes[node];
        for (const SolidQuadraturePoint& point : rule.all())
        {
            const ShapeGradients gradients = shapeGradientsAt(shape, positions, point.point);
            double change = -mean;
            for (std::size_t a = 0; a < n; ++a)
                change += gradients.shape.n[a] * changes[a];
            if (change == 0.0)
                continue;
            fillStrainOperator(gradients, b);
            const Voigt6 stress = thermalStressOf(data.section, change);
            const double weight = std::abs(gradients.determinant) * point.weight;
            for (std::size_t j = 0; j < 3 * n; ++j)
            {
                double sum = 0.0;
                for (std::size_t r = 0; r < 6; ++r)
                    sum += b(r, j) * stress[r];
                material[j] += weight * sum;
            }
        }
        // F_CD(a) = T_aᵀ·F_material(a).
        values.assign(3 * n, 0.0);
        for (std::size_t a = 0; a < n; ++a)
        {
            const base::Vec3 cd = toMaterialSystem(data, a).transposed() *
                                  base::Vec3{material[3 * a], material[3 * a + 1], material[3 * a + 2]};
            for (std::size_t i = 0; i < 3; ++i)
                values[3 * a + i] = cd[i];
        }
        appendOnNodes(block, row, data.nodes, values);
    }
}

} // namespace oos::elements
