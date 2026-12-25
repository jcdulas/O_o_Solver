#include "oos/elements/shells/HigherOrderShell.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/elements/core/ElementReferences.hpp"
#include "oos/elements/core/MatrixKernels.hpp"
#include "oos/elements/shells/ShellPressure.hpp"
#include "oos/elements/shells/ShellRecoverySlopes.hpp"
#include "oos/elements/shells/ShellTemperature.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>

namespace oos::elements
{

namespace
{

// O_o_Model gives MCID −1 when the field holds THETA.
constexpr std::int32_t NO_MAT_FRAME_ID = -1;
// An MCID whose x axis projects on the element plane to less than this has no direction there.
constexpr double MATERIAL_FRAME_MIN_PROJECTION = 1.0e-8;
// The director of a flat element's nodes: its normal n.
constexpr base::Vec3 ELEMENT_NORMAL{0.0, 0.0, 1.0};

// The directors of the element of batch row `row` with geometry `geometry`, in its element frame: at each node the
// normal its grid point shares or is given (ShellDirectors), or the element's own normal there.
template <std::size_t N>
[[nodiscard]] std::array<base::Vec3, N> directorsOf(const ElementBatchView& view,
                                                    const HigherOrderShellColumns& columns, std::int64_t row,
                                                    const HigherOrderShellGeometry<N>& geometry)
{
    std::array<base::Vec3, N> directors = geometry.ownDirector;
    for (std::size_t i = 0; i < N; ++i)
    {
        const std::optional<base::Vec3> shared = columns.directors->sharedNormal(view.card(), row, i);
        if (!shared)
            continue;
        const base::Mat3& e = geometry.axes;
        const base::Vec3& v = *shared;
        const base::Vec3 local{v[0] * e(0, 0) + v[1] * e(1, 0) + v[2] * e(2, 0),
                               v[0] * e(0, 1) + v[1] * e(1, 1) + v[2] * e(2, 1),
                               v[0] * e(0, 2) + v[1] * e(1, 2) + v[2] * e(2, 2)};
        directors[i] = local;
    }
    return directors;
}

// --- the edge nodes a card leaves blank -----------------------------------------------------------------------------
//
// An absent edge node moves with the mean of the two corners of its edge (HigherOrderShell.hpp): its local DOFs are
// q_m = ½(q_a + q_b). The matrices and the loads of the element of every node are reduced to the grid points of the
// nodes present, K' = Pᵀ·K·P and f' = Pᵀ·f, then carried to their displacement systems as ShellNodeFrames carries them,
// node by node. An element with all its nodes goes through ShellNodeFrames itself, with the same bits as before.

// The local DOFs of a node as a mean of those of the nodes present: itself with the weight 1, or the two corners of
// its edge with ½ each.
struct NodeTie
{
    std::size_t count = 1;
    std::array<std::size_t, 2> nodes{};
    std::array<double, 2> weights{1.0, 0.0};
};

template <typename Shape>
[[nodiscard]] NodeTie tieOf(const HigherOrderShellData<Shape>& data, std::size_t node)
{
    NodeTie tie;
    if (data.isPresent[node])
    {
        tie.nodes[0] = node;
        return tie;
    }
    tie.count = 2;
    tie.nodes = edgeCornersOf<Shape>(node);
    tie.weights = {0.5, 0.5};
    return tie;
}

template <typename Shape>
[[nodiscard]] bool hasAbsentNode(const HigherOrderShellData<Shape>& data)
{
    return std::find(data.isPresent.begin(), data.isPresent.end(), false) != data.isPresent.end();
}

// The nodes present, in their order, and the place of each node among them (its own for a node present).
template <typename Shape>
struct PresentNodes
{
    std::vector<std::size_t> nodes; // bounded by the nodes of one element
    std::array<std::size_t, Shape::NODES> placeOf{};

    explicit PresentNodes(const HigherOrderShellData<Shape>& data)
    {
        for (std::size_t i = 0; i < Shape::NODES; ++i)
        {
            if (!data.isPresent[i])
                continue;
            placeOf[i] = nodes.size();
            nodes.push_back(i);
        }
    }
    [[nodiscard]] std::size_t dofCount() const noexcept { return 6 * nodes.size(); }
};

// The six DOFs of the grid point of each node present.
template <typename Shape>
[[nodiscard]] std::vector<ElementDof> presentDofs(const HigherOrderShellData<Shape>& data,
                                                  const PresentNodes<Shape>& present)
{
    std::vector<ElementDof> dofs; // bounded by the DOFs of one element
    dofs.reserve(present.dofCount());
    for (const std::size_t node : present.nodes)
        for (std::size_t k = 0; k < 6; ++k)
            dofs.push_back(ElementDof::grid(data.frames.gridRows[node], static_cast<int>(k + 1)));
    return dofs;
}

// Pᵀ·local·P: a matrix on the local DOFs of every node reduced to those of the nodes present (row-major).
template <typename Shape>
[[nodiscard]] std::vector<double> foldedMatrix(const HigherOrderShellData<Shape>& data,
                                               const PresentNodes<Shape>& present,
                                               const base::MatN<6 * Shape::NODES>& local)
{
    constexpr std::size_t N = Shape::NODES;
    const std::size_t size = present.dofCount();
    std::vector<double> folded(size * size, 0.0); // bounded by the DOFs of one element, squared
    for (std::size_t i = 0; i < N; ++i)
    {
        const NodeTie rowTie = tieOf(data, i);
        for (std::size_t j = 0; j < N; ++j)
        {
            const NodeTie columnTie = tieOf(data, j);
            for (std::size_t a = 0; a < rowTie.count; ++a)
                for (std::size_t b = 0; b < columnTie.count; ++b)
                {
                    const double weight = rowTie.weights[a] * columnTie.weights[b];
                    const std::size_t p = present.placeOf[rowTie.nodes[a]];
                    const std::size_t q = present.placeOf[columnTie.nodes[b]];
                    for (std::size_t r = 0; r < 6; ++r)
                        for (std::size_t c = 0; c < 6; ++c)
                            folded[(6 * p + r) * size + 6 * q + c] += weight * local(6 * i + r, 6 * j + c);
                }
        }
    }
    return folded;
}

// A matrix on the local DOFs of the nodes present carried to their grid points, block by block T_pᵀ·M(p, q)·T_q, T the
// transformations of ShellNodeFrames (`transforms`: toLocal, or rotationToLocal for a mass off its offset).
template <typename Shape>
[[nodiscard]] std::vector<double> carriedToGridPoints(const PresentNodes<Shape>& present,
                                                      const std::vector<double>& folded,
                                                      const std::array<base::MatN<6>, Shape::NODES>& transforms)
{
    const std::size_t size = present.dofCount();
    std::vector<double> carried(size * size, 0.0); // bounded by the DOFs of one element, squared
    for (std::size_t p = 0; p < present.nodes.size(); ++p)
        for (std::size_t q = 0; q < present.nodes.size(); ++q)
        {
            base::MatN<6> block;
            for (std::size_t r = 0; r < 6; ++r)
                for (std::size_t c = 0; c < 6; ++c)
                    block(r, c) = folded[(6 * p + r) * size + 6 * q + c];
            const base::MatN<6> pair = transforms[present.nodes[p]].transposed() * block * transforms[present.nodes[q]];
            for (std::size_t r = 0; r < 6; ++r)
                for (std::size_t c = 0; c < 6; ++c)
                    carried[(6 * p + r) * size + 6 * q + c] = pair(r, c);
        }
    return carried;
}

// A matrix on the local DOFs of every node (the stiffness, the differential stiffness, their rates), appended on the
// grid points of the element.
template <typename Shape>
void appendLocalMatrix(ElementMatrixBlock& block, std::int64_t row, const HigherOrderShellData<Shape>& data,
                       const base::MatN<6 * Shape::NODES>& local)
{
    if (!hasAbsentNode(data))
    {
        appendMatrix(block, row, data.frames.dofs(), data.frames.toDisplacementSystems(local));
        return;
    }
    const PresentNodes<Shape> present(data);
    block.append(row, presentDofs(data, present),
                 carriedToGridPoints(present, foldedMatrix(data, present, local), data.frames.toLocal));
}

// The loads of the element on the local DOFs of every node, appended on its grid points (through the offset when
// `areLoadsOnOffsets`, ShellNodeFrames::loadsToDisplacementSystems).
template <typename Shape>
void appendLocalLoads(ElementVectorBlock& block, std::int64_t row, const HigherOrderShellData<Shape>& data,
                      const std::array<double, 6 * Shape::NODES>& local, bool areLoadsOnOffsets)
{
    if (!hasAbsentNode(data))
    {
        block.append(row, data.frames.dofs(), data.frames.loadsToDisplacementSystems(local, areLoadsOnOffsets));
        return;
    }
    const PresentNodes<Shape> present(data);
    std::vector<double> folded(present.dofCount(), 0.0); // Pᵀ·f, bounded by the DOFs of one element
    for (std::size_t i = 0; i < Shape::NODES; ++i)
    {
        const NodeTie tie = tieOf(data, i);
        for (std::size_t a = 0; a < tie.count; ++a)
            for (std::size_t r = 0; r < 6; ++r)
                folded[6 * present.placeOf[tie.nodes[a]] + r] += tie.weights[a] * local[6 * i + r];
    }
    const std::array<base::MatN<6>, Shape::NODES>& transforms =
        areLoadsOnOffsets ? data.frames.toLocal : data.frames.rotationToLocal;
    std::vector<double> loads(present.dofCount(), 0.0); // bounded by the DOFs of one element
    for (std::size_t p = 0; p < present.nodes.size(); ++p)
        for (std::size_t c = 0; c < 6; ++c)
        {
            double sum = 0.0;
            for (std::size_t r = 0; r < 6; ++r)
                sum += transforms[present.nodes[p]](r, c) * folded[6 * p + r];
            loads[6 * p + c] = sum;
        }
    block.append(row, presentDofs(data, present), loads);
}

// The mass of the element appended on its grid points. With an absent node: the consistent mass reduced (Pᵀ·M·P) and,
// for a lumped mass, the HRZ lumping of the reduced translational mass (as MindlinShell::mass lumps the mass of every
// node: its diagonal scaled so that each direction carries the element's whole mass, no rotary inertia).
template <typename Shape>
void appendElementMass(ElementMatrixBlock& block, std::int64_t row, const HigherOrderShellData<Shape>& data,
                       MassFormulation formulation, double added, bool isMassOnOffsets)
{
    if (!hasAbsentNode(data))
    {
        appendMatrix(block, row, data.frames.dofs(),
                     data.frames.massMatrixToDisplacementSystems(
                         data.shellOfLoads(isMassOnOffsets).mass(formulation, added), isMassOnOffsets));
        return;
    }
    const PresentNodes<Shape> present(data);
    const std::size_t size = present.dofCount();
    std::vector<double> folded =
        foldedMatrix(data, present, data.shellOfLoads(isMassOnOffsets).mass(MassFormulation::Coupled, added));
    if (formulation == MassFormulation::Lumped)
    {
        // the translational mass of one direction: its terms sum to the element's mass, the partition of unity kept
        double total = 0.0;
        double diagonalSum = 0.0;
        for (std::size_t p = 0; p < present.nodes.size(); ++p)
        {
            diagonalSum += folded[(6 * p) * size + 6 * p];
            for (std::size_t q = 0; q < present.nodes.size(); ++q)
                total += folded[(6 * p) * size + 6 * q];
        }
        const double scale = diagonalSum > 0.0 ? total / diagonalSum : 0.0; // a massless element: zero, not 0/0
        std::vector<double> lumped(size * size, 0.0); // bounded by the DOFs of one element, squared
        for (std::size_t p = 0; p < present.nodes.size(); ++p)
            for (std::size_t d = 0; d < 3; ++d)
                lumped[(6 * p + d) * size + 6 * p + d] = folded[(6 * p) * size + 6 * p] * scale;
        folded = std::move(lumped);
    }
    std::vector<double> mass =
        carriedToGridPoints(present, folded, isMassOnOffsets ? data.frames.toLocal : data.frames.rotationToLocal);
    // the diagonal round-off of ShellNodeFrames::massMatrixToDisplacementSystems
    double largest = 0.0;
    for (std::size_t i = 0; i < size; ++i)
        largest = std::max(largest, mass[i * size + i]);
    for (std::size_t i = 0; i < size; ++i)
        if (mass[i * size + i] < 0.0 &&
            mass[i * size + i] >= -ShellNodeFrames<Shape::NODES>::MASS_DIAGONAL_ROUND_OFF * largest)
            mass[i * size + i] = 0.0;
    block.append(row, presentDofs(data, present), mass);
}

// The local DOFs of every node from the displacements of the model: those of an absent node the mean of its corners'.
template <typename Shape>
[[nodiscard]] std::array<double, 6 * Shape::NODES> localDisplacementsOf(const HigherOrderShellData<Shape>& data,
                                                                        const NodalDisplacements& displacements)
{
    if (!hasAbsentNode(data))
        return data.frames.localDisplacements(displacements);
    std::array<double, 6 * Shape::NODES> q{};
    for (std::size_t i = 0; i < Shape::NODES; ++i)
    {
        if (!data.isPresent[i])
            continue;
        std::array<double, 6> u{};
        for (std::size_t k = 0; k < 6; ++k)
            u[k] = displacements.valueAt(ElementDof::grid(data.frames.gridRows[i], static_cast<int>(k + 1)));
        const std::array<double, 6> local = data.frames.toLocal[i] * u;
        for (std::size_t k = 0; k < 6; ++k)
            q[6 * i + k] = local[k];
    }
    for (std::size_t i = 0; i < Shape::NODES; ++i)
    {
        if (data.isPresent[i])
            continue;
        const std::array<std::size_t, 2> edge = edgeCornersOf<Shape>(i);
        for (std::size_t k = 0; k < 6; ++k)
            q[6 * i + k] = 0.5 * (q[6 * edge[0] + k] + q[6 * edge[1] + k]);
    }
    return q;
}

// The temperature change of the element (resolveShellTemperature at its grid points). An absent node takes the mean
// of the changes of the two corners of its edge, and the mean change is that of every node.
template <typename Shape>
[[nodiscard]] Resolution<ShellTemperatureChange> temperatureChangeOf(const ElementBatchView& view, std::int64_t row,
                                                                     const ElementTemperatures& temperatures,
                                                                     const HigherOrderShellData<Shape>& data)
{
    if (!hasAbsentNode(data))
        return resolveShellTemperature(view, row, temperatures, data.frames.gridRows, data.section);
    std::array<std::int32_t, Shape::NODES> rows = data.frames.gridRows;
    for (std::size_t i = 0; i < Shape::NODES; ++i)
        if (!data.isPresent[i])
            rows[i] = rows[edgeCornersOf<Shape>(i)[0]]; // read at a corner of the edge, replaced below
    Resolution<ShellTemperatureChange> change = resolveShellTemperature(view, row, temperatures, rows, data.section);
    if (!change || !change.value->hasCornerValues)
        return change;
    std::array<double, 8>& atNodes = change.value->atCorners;
    double sum = 0.0;
    for (std::size_t i = 0; i < Shape::NODES; ++i)
    {
        if (!data.isPresent[i])
        {
            const std::array<std::size_t, 2> edge = edgeCornersOf<Shape>(i);
            atNodes[i] = 0.5 * (atNodes[edge[0]] + atNodes[edge[1]]);
        }
        sum += atNodes[i];
    }
    change.value->deltaT = sum / static_cast<double>(Shape::NODES);
    return change;
}

} // namespace

HigherOrderShellColumns::HigherOrderShellColumns(const ElementBatchView& view)
    : connectivity(view),
      sections(view),
      theta(view.columns().values<double>("materialAngle")),
      matFrameId(view.columns().values<std::int32_t>("matFrameId")),
      offset(view.columns().values<double>("offset")),
      thicknessFlag(view.columns().values<std::int32_t>("thicknessFlag")),
      cornerThickness(view.columns().fixedLists<double>("cornerThickness")),
      directors(&shellDirectors(view.index()))
{
}

template <typename Shape>
Resolution<HigherOrderShellData<Shape>> resolveHigherOrderShell(const ElementBatchView& view,
                                                                const HigherOrderShellColumns& columns,
                                                                std::int64_t row)
{
    using Data = HigherOrderShellData<Shape>;
    using Result = Resolution<Data>;
    constexpr std::size_t N = Shape::NODES;
    constexpr std::size_t C = Shape::CORNERS;
    const auto r = static_cast<std::size_t>(row);
    Resolution<HigherOrderShellGeometry<N>> geometry =
        resolveHigherOrderShellGeometry<Shape>(view, columns.connectivity, row);
    if (!geometry)
        return Result::failure(std::move(geometry.problem));
    Resolution<ShellSection> section = resolveShellSection(view, columns.sections, row);
    if (!section)
        return Result::failure(std::move(section.problem));
    const ShellCorners<N>& nodes = geometry.value->nodes;
    Data data;
    data.axes = geometry.value->axes;
    data.gridIds = nodes.ids;
    data.isPresent = geometry.value->isPresent;
    data.isCurved = geometry.value->isCurved;
    data.position = geometry.value->position;
    data.gridPosition = data.position;
    data.director = directorsOf<N>(view, columns, row, *geometry.value);
    data.drillingFactor = columns.directors->drillingFactor();
    Resolution<std::array<double, C>> thickness =
        resolveCornerThicknesses<C>(view, row, *section.value, columns.thicknessFlag[r], columns.cornerThickness[row]);
    if (!thickness)
        return Result::failure(std::move(thickness.problem));
    data.thickness = *thickness.value;

    if (columns.matFrameId[r] == NO_MAT_FRAME_ID)
    {
        data.materialAngle = geometry.value->edgeAngle + columns.theta[r] * std::numbers::pi / 180.0;
    }
    else
    {
        Resolution<input::CoordinateFrame> system =
            resolveRectangularFrame(view, row, columns.matFrameId[r], "matFrameId");
        if (!system)
            return Result::failure(std::move(system.problem));
        const base::Mat3& e = data.axes;
        const base::Mat3& axes = system.value->axes;
        const double alongX = axes(0, 0) * e(0, 0) + axes(1, 0) * e(1, 0) + axes(2, 0) * e(2, 0);
        const double alongY = axes(0, 0) * e(0, 1) + axes(1, 0) * e(1, 1) + axes(2, 0) * e(2, 1);
        if (std::hypot(alongX, alongY) <= MATERIAL_FRAME_MIN_PROJECTION)
            return Result::failure(elementProblem(
                view, row, problem_code::DEGENERATE_GEOMETRY, "matFrameId",
                base::concatenate({"expected the x axis of coordinate system ", std::to_string(columns.matFrameId[r]),
                                   " to cross the element plane at an angle, found it normal to the element; give "
                                   "another ShellQuad4.matFrameId or a ShellQuad4.materialAngle"})));
        data.materialAngle = std::atan2(alongY, alongX);
    }
    data.section = section.value->rotatedToElementFrame(data.materialAngle);
    if (std::optional<std::string> problem = offsetSectionProblem(data.section, columns.offset[r]))
        return Result::failure(elementProblem(view, row, problem_code::INVALID_FIELD, "offset", std::move(*problem)));
    // ZOFFS along each node's director: n for all (ShellNodeFrames::build, the bits of a flat element), or ν_i, the
    // reference surface moving with it.
    const double offset = columns.offset[r];
    const double middle = data.section.middleOffset();
    const bool isEveryDirectorNormal = std::all_of(data.director.begin(), data.director.end(),
                                                   [](const base::Vec3& d) { return d == ELEMENT_NORMAL; });
    if (isEveryDirectorNormal)
    {
        data.frames = ShellNodeFrames<N>::build(nodes.rows, nodes.cdFrames, data.axes, offset);
        if (middle != 0.0)
            data.atMiddle = typename HigherOrderShellData<Shape>::Placement{
                data.position, ShellNodeFrames<N>::build(nodes.rows, nodes.cdFrames, data.axes, offset + middle)};
        return Result::success(std::move(data));
    }
    std::array<base::Vec3, N> offsets{};
    std::array<base::Vec3, N> middleOffsets{};
    std::array<base::Vec3, N> middlePosition{};
    for (std::size_t i = 0; i < N; ++i)
    {
        offsets[i] = offset * data.director[i];
        middleOffsets[i] = (offset + middle) * data.director[i];
        middlePosition[i] = data.position[i] + middleOffsets[i];
        data.position[i] = data.position[i] + offsets[i];
    }
    data.frames = ShellNodeFrames<N>::buildWithNodeOffsets(nodes.rows, nodes.cdFrames, data.axes, offsets);
    if (middle != 0.0)
        data.atMiddle = typename HigherOrderShellData<Shape>::Placement{
            middlePosition, ShellNodeFrames<N>::buildWithNodeOffsets(nodes.rows, nodes.cdFrames, data.axes,
                                                                      middleOffsets)};
    return Result::success(std::move(data));
}

template <typename Shape>
void checkHigherOrderShells(const ElementBatchView& view, base::DiagnosticSink& sink)
{
    const HigherOrderShellColumns columns(view);
    std::int32_t warnedProperty = 0;
    for (std::int64_t row = 0; row < view.rowCount(); ++row)
    {
        Resolution<HigherOrderShellData<Shape>> data = resolveHigherOrderShell<Shape>(view, columns, row);
        if (!data)
            sink.report(std::move(data.problem));
        else
            reportSectionWarnings(data.value->section, warnedProperty, sink);
    }
}

template <typename Shape>
void appendHigherOrderShellStiffness(const ElementBatchView& view, ElementRange range, ElementMatrixBlock& block)
{
    const HigherOrderShellColumns columns(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const HigherOrderShellData<Shape> data = resolveHigherOrderShell<Shape>(view, columns, row).required();
        appendLocalMatrix(block, row, data, data.shell().stiffness());
    }
}

template <typename Shape>
void appendHigherOrderShellMass(const ElementBatchView& view, ElementRange range, const MassOptions& options,
                                ElementMatrixBlock& block)
{
    const HigherOrderShellColumns columns(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const HigherOrderShellData<Shape> data = resolveHigherOrderShell<Shape>(view, columns, row).required();
        const double added = options.addedNonStructuralMass.empty()
                                 ? 0.0
                                 : options.addedNonStructuralMass[static_cast<std::size_t>(row)];
        appendElementMass(block, row, data.atMiddleSurface(), options.formulation, added, view.isMassOnOffsets());
    }
}

template <typename Shape>
void higherOrderShellStabilisationEnergies(const ElementBatchView& view, ElementRange range,
                                           const NodalDisplacements& displacements, std::span<double> energies)
{
    const HigherOrderShellColumns columns(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const HigherOrderShellData<Shape> data = resolveHigherOrderShell<Shape>(view, columns, row).required();
        energies[static_cast<std::size_t>(row - range.first)] =
            data.shell().drillingEnergy(localDisplacementsOf(data, displacements));
    }
}

template <typename Shape>
void appendHigherOrderShellPressures(const ElementBatchView& view, std::span<const ElementPressure> pressures,
                                     ElementVectorBlock& block)
{
    const HigherOrderShellColumns columns(view);
    for (const ElementPressure& pressure : pressures)
    {
        const HigherOrderShellData<Shape> data =
            resolveHigherOrderShell<Shape>(view, columns, pressure.elementRow).required();
        const PressureDirection direction = pressureDirectionOf(view, pressure, data.axes);
        if (!direction.problem.empty())
            throw std::invalid_argument(base::concatenate(
                {view.card(), " ", std::to_string(view.elementId(pressure.elementRow)), ": ", direction.problem,
                 " (the loads facet was called on a pressure checkPressureLoads() refuses: a bug of O_o_Solver, report "
                 "it)"}));
        std::array<double, Shape::CORNERS> corners{};
        for (std::size_t i = 0; i < Shape::CORNERS; ++i)
            corners[i] = pressure.cornerPressures[i];
        appendLocalLoads(block, pressure.elementRow, data,
                         data.shellOfLoads(view.areLoadsOnOffsets()).pressureLoads(corners, direction.inElementFrame),
                         view.areLoadsOnOffsets());
    }
}

template <typename Shape>
void checkHigherOrderShellThermalLoads(const ElementBatchView& view, const ElementTemperatures& temperatures,
                                       base::DiagnosticSink& sink)
{
    const HigherOrderShellColumns columns(view);
    for (std::int64_t row = 0; row < view.rowCount(); ++row)
    {
        Resolution<HigherOrderShellData<Shape>> data = resolveHigherOrderShell<Shape>(view, columns, row);
        if (!data)
            continue; // check() reports it
        Resolution<ShellTemperatureChange> change = temperatureChangeOf(view, row, temperatures, *data.value);
        if (!change)
            sink.report(std::move(change.problem));
    }
}

template <typename Shape>
void appendHigherOrderShellThermalLoads(const ElementBatchView& view, ElementRange range,
                                        const ElementTemperatures& temperatures, ElementVectorBlock& block)
{
    const HigherOrderShellColumns columns(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const HigherOrderShellData<Shape> data = resolveHigherOrderShell<Shape>(view, columns, row).required();
        const ShellTemperatureChange change = temperatureChangeOf(view, row, temperatures, data).required();
        if (change.isZero())
            continue;
        appendLocalLoads(block, row, data, data.shell().thermalLoads(change), input::THERMAL_LOADS_ON_OFFSETS);
    }
}

namespace
{

template <typename Shape>
[[nodiscard]] ShellTemperatureChange temperatureOf(const ElementBatchView& view, std::int64_t row,
                                                   const HigherOrderShellData<Shape>& data,
                                                   const NodalDisplacements& displacements)
{
    if (displacements.temperatures == nullptr)
        return {};
    return temperatureChangeOf(view, row, *displacements.temperatures, data).required();
}

} // namespace

// The membrane resultants of the preload at the points of the rule of the stiffness
// (MindlinShell::ruleMembraneForces, the thermal resultant subtracted), then MindlinShell::differentialStiffness,
// carried to the displacement systems through ZOFFS.
template <typename Shape>
void appendHigherOrderShellDifferential(const ElementBatchView& view, ElementRange range,
                                        const NodalDisplacements& preload, ElementMatrixBlock& block)
{
    const HigherOrderShellColumns columns(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const HigherOrderShellData<Shape> data = resolveHigherOrderShell<Shape>(view, columns, row).required();
        const MindlinShell<Shape> shell = data.shell();
        const auto q = localDisplacementsOf(data, preload);
        const auto forces = shell.ruleMembraneForces(q, temperatureOf(view, row, data, preload));
        // The forces of the reference surface turn the translations of the middle surface, where the material is.
        const HigherOrderShellData<Shape> placed = data.atMiddleSurface();
        appendLocalMatrix(block, row, placed, placed.shell().differentialStiffness(forces));
    }
}

template <typename Shape>
void recoverHigherOrderShells(const ElementBatchView& view, ElementRange range, ElementOutput output,
                              const NodalDisplacements& displacements, ElementResultBlock& block)
{
    const std::array<RecoveryOutput, 1> outputs{RecoveryOutput::of(output)};
    recoverHigherOrderShellOutputs<Shape>(view, range, outputs, displacements,
                                          std::span<ElementResultBlock>(&block, 1));
}

template <typename Shape>
void recoverHigherOrderShellLayers(const ElementBatchView& view, ElementRange range, LayerOutput output,
                                   const NodalDisplacements& displacements, ElementResultBlock& block)
{
    const std::array<RecoveryOutput, 1> outputs{RecoveryOutput::ofLayers(output)};
    recoverHigherOrderShellOutputs<Shape>(view, range, outputs, displacements,
                                          std::span<ElementResultBlock>(&block, 1));
}

// Every output from one resolution, one shell and one set of place states per element, as the ShellQuad4's.
template <typename Shape>
void recoverHigherOrderShellOutputs(const ElementBatchView& view, ElementRange range,
                                    std::span<const RecoveryOutput> outputs, const NodalDisplacements& displacements,
                                    std::span<ElementResultBlock> blocks)
{
    const bool hasElementOutput = resetShellRecoveryBlocks(outputs, blocks);
    const HigherOrderShellColumns columns(view);
    const CompositeOutput composite = compositeOutputOf(view.snapshot());
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const HigherOrderShellData<Shape> data = resolveHigherOrderShell<Shape>(view, columns, row).required();
        if (!hasElementOutput && !data.section.isLaminate())
            continue;
        const auto q = localDisplacementsOf(data, displacements);
        const auto states = data.shell().placeStates(q, data.gridIds, temperatureOf(view, row, data, displacements));
        for (std::size_t k = 0; k < outputs.size(); ++k)
            appendShellOutputRows(blocks[k], row, view.elementId(row), states, data.section, outputs[k], composite,
                                  ShellRowValues::All);
    }
}

template <typename Shape>
void higherOrderShellRowAxes(const ElementBatchView& view, ElementRange range, std::vector<ElementRowAxes>& axes)
{
    const HigherOrderShellColumns columns(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const HigherOrderShellData<Shape> data = resolveHigherOrderShell<Shape>(view, columns, row).required();
        const auto frames = data.shell().placeFrames(); // e1, e2, e3 of each place in the element frame
        for (std::size_t place = 0; place < frames.size(); ++place)
            axes.push_back({row, place == 0 ? 0 : data.gridIds[place - 1], data.axes * frames[place][0],
                            data.axes * frames[place][2]});
    }
}

// PERFORMANCE: the slopes of the higher-order shells' rows from one shell and its place states per unit displacement
// (1 + 6N place states for every output asked), where recoveries at unit displacements resolved the element and built
// its shell again for each DOF and output (49 recoveries per output of a ShellQuad8).
// Measured: the recovery of ShellQuad8 and ShellTria6 plates.
template <typename Shape>
void higherOrderShellSlopes(const ElementBatchView& view, std::int64_t row, std::span<const RecoveryOutput> outputs,
                            std::span<RecoverySlopes> slopes)
{
    std::vector<std::vector<ColumnForm>> forms; // bounded by the outputs
    std::vector<std::vector<std::string>> columns;
    for (const RecoveryOutput& output : outputs)
    {
        forms.push_back(shellRecoveryOutputForms(output));
        columns.push_back(shellRecoveryOutputColumns(output));
    }
    const HigherOrderShellColumns snapshotColumns(view);
    const HigherOrderShellData<Shape> data = resolveHigherOrderShell<Shape>(view, snapshotColumns, row).required();
    const MindlinShell<Shape> shell = data.shell();
    const CompositeOutput composite = compositeOutputOf(view.snapshot());
    const std::int32_t elementId = view.elementId(row);
    // The place states' parts that do not depend on the displacements, once for every unit displacement.
    const typename MindlinShell<Shape>::PlaceOperators operators = shell.placeOperators();
    const typename MindlinShell<Shape>::PlaceThermal atRest = shell.placeThermal(operators, {});
    const auto appendRows = [&](const std::array<double, 6 * Shape::NODES>& q, std::span<ElementResultBlock> blocks)
    {
        const auto states = shell.placeStates(operators, atRest, q, data.gridIds);
        for (std::size_t k = 0; k < outputs.size(); ++k)
            appendShellOutputRows(blocks[k], row, elementId, states, data.section, outputs[k], composite);
    };
    if (!hasAbsentNode(data))
    {
        shellRecoverySlopesOfOutputs<Shape::NODES>(data.frames, forms, columns, appendRows, slopes);
        return;
    }
    // With an absent node: the slopes on the local DOFs of every node folded on those of the nodes present (Pᵀ), then
    // carried to their grid points (S_u(·, 6p + j) = Σ_k S_q'(·, 6p + k)·T_p(k, j)).
    const PresentNodes<Shape> present(data);
    const std::vector<ElementDof> dofs = presentDofs(data, present);
    shellRecoverySlopesOfOutputs<Shape::NODES>(
        std::span<const ElementDof>(dofs),
        [&](const std::array<double, 6 * Shape::NODES>& local, std::span<double> slope)
        {
            std::vector<double> folded(present.dofCount(), 0.0); // bounded by the DOFs of one element
            for (std::size_t i = 0; i < Shape::NODES; ++i)
            {
                const NodeTie tie = tieOf(data, i);
                for (std::size_t a = 0; a < tie.count; ++a)
                    for (std::size_t k = 0; k < 6; ++k)
                        folded[6 * present.placeOf[tie.nodes[a]] + k] += tie.weights[a] * local[6 * i + k];
            }
            for (std::size_t p = 0; p < present.nodes.size(); ++p)
                for (std::size_t j = 0; j < 6; ++j)
                {
                    double sum = 0.0;
                    for (std::size_t k = 0; k < 6; ++k)
                        sum += folded[6 * p + k] * data.frames.toLocal[present.nodes[p]](k, j);
                    slope[6 * p + j] = sum;
                }
        },
        forms, columns, appendRows, slopes);
}

template <typename Shape>
void completeHigherOrderShellFailureRows(const ElementBatchView& view, LayerOutput output,
                                         std::span<const ElementResultBlock> sources,
                                         std::span<ElementResultBlock> blocks)
{
    const HigherOrderShellColumns columns(view);
    completeLaminateFailureRows(output, sources, blocks, [&](std::int64_t row, const auto& visit)
                                { visit(resolveHigherOrderShell<Shape>(view, columns, row).required().section); });
}

namespace
{

// The section rate the Mindlin shell takes for `field`: an AnisoMat2D term's (shellSectionRate), or a ply thickness's
// rates of the products (LaminateSectionRate::ofProducts: MindlinShell is linear in t·G1, t³/12·G2, t²·B/t², t·κG and
// t·G at the corner thickness T of a laminate) when no direction is rigid in transverse shear (the shell then takes
// TS/T·G2_33·t, not a product); `laminate` gets the laminate's rate of a ply thickness.
template <typename Shape>
[[nodiscard]] std::optional<ShellSectionRate> mindlinSectionRate(const HigherOrderShellData<Shape>& data,
                                                                 const DesignedField& field,
                                                                 LaminateRate* laminate = nullptr)
{
    if (isAnisoMat2DStiffnessTerm(field))
        return shellSectionRate(data.section, field, data.materialAngle);
    if (!isPlyThickness(field) || !(data.section.transverseShearStiffness[0] > 0.0) ||
        !(data.section.transverseShearStiffness[1] > 0.0))
        return std::nullopt;
    std::optional<LaminateSectionRate> rate = laminateSectionRate(data.section, field, data.materialAngle);
    if (!rate)
        return std::nullopt;
    if (laminate != nullptr)
        *laminate = std::move(rate->laminate);
    return rate->ofProducts;
}

} // namespace

template <typename Shape>
bool higherOrderShellStiffnessRate(const ElementBatchView& view, std::int64_t row, const DesignedField& field,
                                   ElementMatrixBlock& block)
{
    if (!isAnisoMat2DStiffnessTerm(field) && !isPlyThickness(field))
        return false;
    const HigherOrderShellColumns columns(view);
    const HigherOrderShellData<Shape> data = resolveHigherOrderShell<Shape>(view, columns, row).required();
    const std::optional<ShellSectionRate> rate = mindlinSectionRate(data, field);
    if (!rate)
        return false;
    appendLocalMatrix(block, row, data, data.shell().stiffnessSectionRate(*rate));
    return true;
}

template <typename Shape>
bool higherOrderShellDifferentialRate(const ElementBatchView& view, std::int64_t row, const DesignedField& field,
                                      const NodalDisplacements& preload, ElementMatrixBlock& block)
{
    if ((!isAnisoMat2DStiffnessTerm(field) && !isPlyThickness(field)) || preload.temperatures != nullptr)
        return false;
    const HigherOrderShellColumns columns(view);
    const HigherOrderShellData<Shape> data = resolveHigherOrderShell<Shape>(view, columns, row).required();
    // A laminate off its reference surface: the middle surface its forces turn moves with its plies (differenced).
    if (data.atMiddle || movesMiddleOf(data.section, field))
        return false;
    const std::optional<ShellSectionRate> rate = mindlinSectionRate(data, field);
    if (!rate)
        return false;
    const MindlinShell<Shape> shell = data.shell();
    const auto q = localDisplacementsOf(data, preload);
    appendLocalMatrix(block, row, data, shell.differentialStiffness(shell.ruleMembraneForceSectionRates(q, *rate)));
    return true;
}

template <typename Shape>
bool higherOrderShellRecoveryRates(const ElementBatchView& view, std::int64_t row, const DesignedField& field,
                                   ElementOutput output, const NodalDisplacements& displacements,
                                   ElementResultBlock& rates)
{
    // A ply thickness: the forces only (a laminate's stresses and strains are its plies', higherOrderShellLayerRates).
    if (isPlyThickness(field) ? output != ElementOutput::Forces : !isAnisoMat2DStiffnessTerm(field))
        return false;
    if (displacements.temperatures != nullptr)
        return false;
    const HigherOrderShellColumns columns(view);
    const HigherOrderShellData<Shape> data = resolveHigherOrderShell<Shape>(view, columns, row).required();
    const std::optional<ShellSectionRate> rate = mindlinSectionRate(data, field);
    if (!rate)
        return false;
    const MindlinShell<Shape> shell = data.shell();
    const auto q = localDisplacementsOf(data, displacements);
    const auto states = shell.placeStates(q, data.gridIds);
    const auto stateRates = shell.placeStateSectionRates(states, q, *rate);
    const CompositeOutput composite = compositeOutputOf(view.snapshot());
    rates.reset(shellOutputColumns(output));
    for (std::size_t place = 0; place < states.size(); ++place)
        appendShellRowRates(rates, row, view.elementId(row), states[place], stateRates[place], data.section, output,
                            composite);
    return true;
}

template <typename Shape>
bool higherOrderShellLayerRates(const ElementBatchView& view, std::int64_t row, const DesignedField& field,
                                LayerOutput output, const NodalDisplacements& displacements, ElementResultBlock& rates)
{
    if (!isPlyThickness(field) || displacements.temperatures != nullptr)
        return false;
    const HigherOrderShellColumns columns(view);
    const HigherOrderShellData<Shape> data = resolveHigherOrderShell<Shape>(view, columns, row).required();
    LaminateRate laminate;
    const std::optional<ShellSectionRate> rate = mindlinSectionRate(data, field, &laminate);
    if (!rate)
        return false;
    const MindlinShell<Shape> shell = data.shell();
    const auto q = localDisplacementsOf(data, displacements);
    const auto states = shell.placeStates(q, data.gridIds);
    const auto stateRates = shell.placeStateSectionRates(states, q, *rate);
    rates.reset(laminateOutputColumns(output));
    appendLaminateRowRates(rates, row, view.elementId(row), states[0], stateRates[0], data.section, laminate, output,
                           compositeOutputOf(view.snapshot()));
    return true;
}

#define OOS_HIGHER_ORDER_SHELL(Shape)                                                                                  \
    template Resolution<HigherOrderShellData<Shape>> resolveHigherOrderShell<Shape>(                                   \
        const ElementBatchView&, const HigherOrderShellColumns&, std::int64_t);                                        \
    template void checkHigherOrderShells<Shape>(const ElementBatchView&, base::DiagnosticSink&);                       \
    template void appendHigherOrderShellStiffness<Shape>(const ElementBatchView&, ElementRange, ElementMatrixBlock&);  \
    template void appendHigherOrderShellMass<Shape>(const ElementBatchView&, ElementRange, const MassOptions&,         \
                                                    ElementMatrixBlock&);                                              \
    template void appendHigherOrderShellPressures<Shape>(const ElementBatchView&, std::span<const ElementPressure>,    \
                                                         ElementVectorBlock&);                                         \
    template void checkHigherOrderShellThermalLoads<Shape>(const ElementBatchView&, const ElementTemperatures&,        \
                                                           base::DiagnosticSink&);                                     \
    template void appendHigherOrderShellThermalLoads<Shape>(const ElementBatchView&, ElementRange,                     \
                                                            const ElementTemperatures&, ElementVectorBlock&);          \
    template void appendHigherOrderShellDifferential<Shape>(const ElementBatchView&, ElementRange,                     \
                                                            const NodalDisplacements&, ElementMatrixBlock&);           \
    template void recoverHigherOrderShells<Shape>(const ElementBatchView&, ElementRange, ElementOutput,                \
                                                  const NodalDisplacements&, ElementResultBlock&);                     \
    template void recoverHigherOrderShellLayers<Shape>(const ElementBatchView&, ElementRange, LayerOutput,             \
                                                       const NodalDisplacements&, ElementResultBlock&);                \
    template void recoverHigherOrderShellOutputs<Shape>(const ElementBatchView&, ElementRange,                         \
                                                        std::span<const RecoveryOutput>, const NodalDisplacements&,    \
                                                        std::span<ElementResultBlock>);                                \
    template void higherOrderShellRowAxes<Shape>(const ElementBatchView&, ElementRange,                                \
                                                 std::vector<ElementRowAxes>&);                                        \
    template void higherOrderShellStabilisationEnergies<Shape>(const ElementBatchView&, ElementRange,                  \
                                                               const NodalDisplacements&, std::span<double>);          \
    template void higherOrderShellSlopes<Shape>(const ElementBatchView&, std::int64_t,                                 \
                                                std::span<const RecoveryOutput>, std::span<RecoverySlopes>);           \
    template void completeHigherOrderShellFailureRows<Shape>(                                                          \
        const ElementBatchView&, LayerOutput, std::span<const ElementResultBlock>, std::span<ElementResultBlock>);     \
    template bool higherOrderShellStiffnessRate<Shape>(const ElementBatchView&, std::int64_t, const DesignedField&,    \
                                                       ElementMatrixBlock&);                                           \
    template bool higherOrderShellDifferentialRate<Shape>(const ElementBatchView&, std::int64_t, const DesignedField&, \
                                                          const NodalDisplacements&, ElementMatrixBlock&);             \
    template bool higherOrderShellRecoveryRates<Shape>(const ElementBatchView&, std::int64_t, const DesignedField&,    \
                                                       ElementOutput, const NodalDisplacements&, ElementResultBlock&); \
    template bool higherOrderShellLayerRates<Shape>(const ElementBatchView&, std::int64_t, const DesignedField&,       \
                                                    LayerOutput, const NodalDisplacements&, ElementResultBlock&);

OOS_HIGHER_ORDER_SHELL(SerendipityQuadShape)
OOS_HIGHER_ORDER_SHELL(QuadraticTriangleShape)

#undef OOS_HIGHER_ORDER_SHELL

} // namespace oos::elements
