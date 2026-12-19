#include "oos/elements/shells/shellTria3/ShellTria3.hpp"

#include "../DirectorShellKinematics.hpp"
#include "../EdgeShearShellSection.hpp"
#include "oos/elements/shells/SecondOrderScalar.hpp"
#include "oos/elements/shells/ShellDifferential.hpp"

#include <cmath>
#include <string>

namespace oos::elements
{

namespace
{

using namespace edge_shear_detail;
using director_shell::Frame;

constexpr std::size_t NODES = ShellTria3::NODES;
constexpr std::size_t DOFS = ShellTria3::DOFS;
template <typename T>
using Affine = AffineRow<T, DOFS>;
template <typename T>
using Row = director_shell::Row<T, NODES>;
using Shape = director_shell::Shape<NODES>;

// Collinear or coincident grid points: ‖(x2 − x1) × (x3 − x1)‖ ≤ this factor · ‖x2 − x1‖·‖x3 − x1‖.
constexpr double DEGENERATE_FACTOR = 1.0e-12;
// The longest side is chosen with ties to the earlier side; sides whose lengths differ by less than this share are a
// tie (the round-off of lengths computed in another order), so that the frame does not flip on it.
constexpr double EDGE_TIE_TOLERANCE = 1.0e-10;
// The mid-sides (½, 0), (½, ½), (0, ½) in (ξ, η): the integration points of the stiffness, of the mass and of the
// thermal loads (weight 1/6 of the area Jacobian each, exact for a polynomial of degree 2), and the interior points
// (⅙, ⅙), (⅙, ⅔), (⅔, ⅙) of the pressure.
constexpr std::array<std::array<double, 2>, 3> EDGE_MIDPOINTS{{{0.5, 0.0}, {0.5, 0.5}, {0.0, 0.5}}};
constexpr std::array<std::array<double, 2>, 3> INTERIOR_POINTS{
    {{1.0 / 6.0, 1.0 / 6.0}, {1.0 / 6.0, 2.0 / 3.0}, {2.0 / 3.0, 1.0 / 6.0}}};
constexpr double POINT_WEIGHT = 1.0 / 6.0;
constexpr double CENTROID = 1.0 / 3.0;

// The linear shapes N1 = 1 − ξ − η, N2 = ξ, N3 = η and their derivatives.
[[nodiscard]] Shape shapeAt(double xi, double eta)
{
    Shape shape;
    shape.value = {1.0 - xi - eta, xi, eta};
    shape.dXi = {-1.0, 1.0, 0.0};
    shape.dEta = {-1.0, 0.0, 1.0};
    return shape;
}

template <typename T>
[[nodiscard]] T interpolated(const Shape& shape, const std::array<T, NODES>& nodal)
{
    return shape.value[0] * nodal[0] + shape.value[1] * nodal[1] + shape.value[2] * nodal[2];
}

[[nodiscard]] Vector3<double> vectorOf(const base::Vec3& v)
{
    return {v[0], v[1], v[2]};
}

[[nodiscard]] Vector3<double> difference(const Vector3<double>& a, const Vector3<double>& b)
{
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

[[nodiscard]] double lengthOf(const Vector3<double>& v)
{
    return std::sqrt(dotOf(v, v));
}

[[nodiscard]] ShellTria3GeometryResult refused(std::string field, std::string problem)
{
    ShellTria3GeometryResult result;
    result.problemField = std::move(field);
    result.problem = std::move(problem);
    return result;
}

[[nodiscard]] Frame frameAt(const ShellTria3Geometry& geometry, const Shape& shape)
{
    return director_shell::frameAt(geometry.position, shape);
}

// The rows of (e0, κ) at a point (DirectorShellKinematics.hpp): constant over a triangle whose directors are its
// normal, linear where they turn across it.
template <typename T>
[[nodiscard]] ScalarMatrix<T, 6, DOFS> planeRowsAt(const ShellTria3Geometry& geometry,
                                                   const std::array<T, NODES>& thickness, const Shape& shape,
                                                   const Frame& frame)
{
    return director_shell::planeRowsAt(geometry.position, geometry.normal, thickness, shape, frame);
}

// The covariant transverse shears tied at the mid-sides: γ̃_ξ = a + c η and γ̃_η = b − c ξ, the field of lowest order
// whose component along each side is constant on it (Lee and Bathe, 2004). a is γ̃_ξ at the middle of side 1-2, b is
// γ̃_η at the middle of side 3-1, and c follows from the shear along side 2-3 at its middle, γ̃_η − γ̃_ξ = b − a − c.
template <typename T>
struct TiedShears
{
    Row<T> a{};
    Row<T> b{};
    Row<T> c{};
};

template <typename T>
[[nodiscard]] TiedShears<T> tiedShearsOf(const ShellTria3Geometry& geometry, const std::array<T, NODES>& thickness)
{
    const auto covariantAtPoint = [&](double xi, double eta)
    { return director_shell::covariantShearAt(geometry.position, geometry.normal, thickness, shapeAt(xi, eta)); };
    TiedShears<T> tied;
    tied.a = covariantAtPoint(0.5, 0.0)[0];
    tied.b = covariantAtPoint(0.0, 0.5)[1];
    const std::array<Row<T>, 2> oblique = covariantAtPoint(0.5, 0.5);
    for (std::size_t dof = 0; dof < DOFS; ++dof)
        tied.c[dof] = tied.b[dof] - tied.a[dof] - (oblique[1][dof] - oblique[0][dof]);
    return tied;
}

// The local transverse shears γx, γy of a point from the tied strains (document section 7 of the ShellQuad4).
template <typename T>
[[nodiscard]] std::array<Row<T>, 2> shearRowsAt(const ShellTria3Geometry& geometry,
                                                const std::array<T, NODES>& thickness, const TiedShears<T>& tied,
                                                double xi, double eta)
{
    std::array<Row<T>, 2> covariant{};
    for (std::size_t dof = 0; dof < DOFS; ++dof)
    {
        covariant[0][dof] = tied.a[dof] + eta * tied.c[dof];
        covariant[1][dof] = tied.b[dof] - xi * tied.c[dof];
    }
    const Shape shape = shapeAt(xi, eta);
    return director_shell::localShearsOf(geometry.position, geometry.normal, thickness, shape, frameAt(geometry, shape),
                                         covariant);
}

// The bending stiffness of a section whose membrane forces are zero, D − B A⁻¹ B (D when B is zero, or when A is
// singular or the reduced matrix has a diagonal term that is not positive).
template <typename T>
[[nodiscard]] Matrix3<T> freeBendingOf(const PointSection<T>& section)
{
    bool hasCoupling = false;
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            hasCoupling = hasCoupling || realPart(section.b(i, j)) != 0.0;
    if (!hasCoupling || realPart(determinantOf(section.a)) <= 0.0)
        return section.d;
    const Matrix3<T> coupled = productOf(productOf(section.b, inverseOf(section.a)), section.b);
    Matrix3<T> reduced;
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            reduced(i, j) = section.d(i, j) - coupled(i, j);
    for (std::size_t k = 0; k < 3; ++k)
        if (realPart(reduced(k, k)) <= 0.0)
            return section.d;
    return reduced;
}

// The residual bending stiffness of the rotational part q of the tied transverse shear, per unit of q² ∫(x² + y²)
// (docs/shell-tria3-formulation.md, section 4). The element's linear rotations and constant curvature represent the
// quadratic deflections exactly, with no transverse shear; a cubic deflection w = Σ c_k m_k (m = x³, x²y, xy², y³,
// from the centroid) gives each side the shear γ_e = −L_e² w_sss / 12 (its third derivative along the side), and a
// curvature varying linearly about its value at the centroid, whose energy the constant curvature leaves out:
// R_kl = ∫ κ_kᵀ D κ_l dA. The tied field takes from the three sides its two mean shears and its rotational part,
// g = T c. In a thin plate the shear energy of the element stands for that left out bending energy: the cubic of
// least energy R with the shears g gives ½ gᵀ K g, K = (T R⁻¹ Tᵀ)⁻¹, and the rotational part, with no mean shear,
// takes K_qq. The value divided by ∫(x² + y²) is the stiffness of the shear of that part: it depends on the
// section and on the shape of the triangle alone.
template <typename T>
[[nodiscard]] T rotationalStiffnessOf(const ShellTria3Geometry& geometry, const Matrix3<T>& bending)
{
    // the curvature (w_xx, w_yy, 2 w_xy) of each cubic monomial, a linear function of (x, y): its matrix (3 x 2)
    constexpr std::array<std::array<std::array<double, 2>, 3>, 4> CURVATURE{{
        {{{6.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}}},
        {{{0.0, 2.0}, {0.0, 0.0}, {4.0, 0.0}}},
        {{{0.0, 0.0}, {2.0, 0.0}, {0.0, 4.0}}},
        {{{0.0, 0.0}, {0.0, 6.0}, {0.0, 0.0}}},
    }};
    // the second moments of the triangle about its centroid: ∫ p pᵀ = (area / 12) Σ p_i p_iᵀ
    const double area = 0.5 * geometry.determinant;
    std::array<std::array<double, 2>, 2> moments{};
    for (std::size_t a = 0; a < NODES; ++a)
        for (std::size_t i = 0; i < 2; ++i)
            for (std::size_t j = 0; j < 2; ++j)
                moments[i][j] += area / 12.0 * geometry.position[a][i] * geometry.position[a][j];
    // R_kl = Σ_ij (G_kᵀ D G_l)_ij moments_ij
    ScalarMatrix<T, 4> residual;
    for (std::size_t k = 0; k < 4; ++k)
        for (std::size_t l = 0; l < 4; ++l)
        {
            T sum{};
            for (std::size_t i = 0; i < 2; ++i)
                for (std::size_t j = 0; j < 2; ++j)
                    for (std::size_t r = 0; r < 3; ++r)
                        for (std::size_t s = 0; s < 3; ++s)
                            sum += CURVATURE[k][r][i] * bending(r, s) * CURVATURE[l][s][j] * moments[i][j];
            residual(k, l) = sum;
        }
    // the shear of each side for each monomial, and the map from the three sides to (γ̄x, γ̄y, q): the tangential
    // component of γ̄ + q (−y, x) at the middle of each side is its shear
    Matrix3<double> sides;
    ScalarMatrix<double, 3, 4> sideShears;
    for (std::size_t e = 0; e < 3; ++e)
    {
        const Vector3<double>& from = geometry.position[e];
        const Vector3<double>& to = geometry.position[(e + 1) % 3];
        const double dx = to[0] - from[0];
        const double dy = to[1] - from[1];
        const double length = std::sqrt(dx * dx + dy * dy);
        const double tx = dx / length;
        const double ty = dy / length;
        const double mx = 0.5 * (from[0] + to[0]);
        const double my = 0.5 * (from[1] + to[1]);
        sides(e, 0) = tx;
        sides(e, 1) = ty;
        sides(e, 2) = -my * tx + mx * ty;
        const double factor = -0.5 * length * length; // −L² / 12 times the 6 of the third derivatives
        sideShears(e, 0) = factor * tx * tx * tx;
        sideShears(e, 1) = factor * tx * tx * ty;
        sideShears(e, 2) = factor * tx * ty * ty;
        sideShears(e, 3) = factor * ty * ty * ty;
    }
    const ScalarMatrix<double, 3, 4> modes = productOf(inverseOf(sides), sideShears); // g = modes · c
    // X = R⁻¹ modesᵀ by Gaussian elimination (R is symmetric positive definite)
    ScalarMatrix<T, 4, 3> solved;
    for (std::size_t k = 0; k < 4; ++k)
        for (std::size_t m = 0; m < 3; ++m)
            solved(k, m) = T(modes(m, k));
    for (std::size_t pivot = 0; pivot < 4; ++pivot)
    {
        if (realPart(residual(pivot, pivot)) <= 0.0)
            return T{};
        for (std::size_t row = pivot + 1; row < 4; ++row)
        {
            const T ratio = residual(row, pivot) / residual(pivot, pivot);
            for (std::size_t col = pivot; col < 4; ++col)
                residual(row, col) -= ratio * residual(pivot, col);
            for (std::size_t m = 0; m < 3; ++m)
                solved(row, m) -= ratio * solved(pivot, m);
        }
    }
    for (std::size_t pivot = 4; pivot-- > 0;)
    {
        for (std::size_t m = 0; m < 3; ++m)
        {
            T value = solved(pivot, m);
            for (std::size_t col = pivot + 1; col < 4; ++col)
                value -= residual(pivot, col) * solved(col, m);
            solved(pivot, m) = value / residual(pivot, pivot);
        }
    }
    // S = T R⁻¹ Tᵀ, and K_qq = (S⁻¹)_qq
    Matrix3<T> flexibility;
    for (std::size_t m = 0; m < 3; ++m)
        for (std::size_t n = 0; n < 3; ++n)
        {
            T sum{};
            for (std::size_t k = 0; k < 4; ++k)
                sum += modes(m, k) * solved(k, n);
            flexibility(m, n) = sum;
        }
    const T determinant = determinantOf(flexibility);
    if (realPart(determinant) <= 0.0)
        return T{};
    const T stiffness = (flexibility(0, 0) * flexibility(1, 1) - flexibility(0, 1) * flexibility(1, 0)) / determinant;
    return stiffness / (moments[0][0] + moments[1][1]);
}

// The factors of the transverse shear of a point, s(z) = z / (1 + z): the mean shear takes those of the ShellQuad4 on
// the widths a and b of the parallelogram, s_x0 = s(12 D*11 / (H11 a²)) and s_y0 = s(12 D*22 / (H22 b²)), which make
// a strip of right triangles bend as a beam along the sides of their right angle; the rotational part takes
// s_x1 = s(k_q / H11) and s_y1 = s(k_q / H22), k_q its residual bending stiffness (rotationalStiffnessOf).
template <typename T>
[[nodiscard]] ShearFactors<T> shearFactorsOf(const ShellTria3Geometry& geometry, const PointSection<T>& section)
{
    const std::array<T, 3> strip = stripBendingOf(section);
    const T alongX = RESIDUAL_BENDING_FACTOR / (section.h(0, 0) * (geometry.widthX * geometry.widthX));
    const T alongY = RESIDUAL_BENDING_FACTOR / (section.h(1, 1) * (geometry.widthY * geometry.widthY));
    const T rotational = rotationalStiffnessOf(geometry, freeBendingOf(section));
    ShearFactors<T> factors;
    factors.evenX = saturatedOf(alongX * strip[0]);
    factors.oddX = saturatedOf(rotational / section.h(0, 0));
    factors.evenY = saturatedOf(alongY * strip[1]);
    factors.oddY = saturatedOf(rotational / section.h(1, 1));
    return factors;
}

// The mean in-plane strain of a free thermal strain: its dilatation.
// One point of the drilling term: the row b_d of r = ω − θ_n there and its weight c_d·w·A33, the energy of the
// point being ½·scale·r².
template <typename T>
struct DrillingPoint
{
    Row<T> row;
    T scale{};
};

// The points of the drilling term (DrillingRule, PlateConstitutive.hpp): the three mid-sides with their weights j/6,
// or the three corners, each with the area of the parallelogram of its two sides, j (twice the area of the
// element). At a corner the shape functions leave the rotation of that grid point alone against the rotation ω of
// the element, which is one over a triangle.
constexpr std::array<std::array<double, 2>, 3> CORNERS{{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}}};

template <typename T>
[[nodiscard]] std::array<DrillingPoint<T>, 3> drillingPointsOf(const ShellTria3Geometry& geometry,
                                                               const PlateConstitutive<T>& constitutive,
                                                               const std::array<T, NODES>& thickness)
{
    const bool isAtCorners = constitutive.drillingRule == DrillingRule::GridPoints;
    const std::array<std::array<double, 2>, 3>& places = isAtCorners ? CORNERS : EDGE_MIDPOINTS;
    std::array<DrillingPoint<T>, 3> drilling;
    for (std::size_t p = 0; p < 3; ++p)
    {
        const Shape shape = shapeAt(places[p][0], places[p][1]);
        const Frame frame = frameAt(geometry, shape);
        const double weight = (isAtCorners ? 1.0 : POINT_WEIGHT) * frame.area;
        const PointSection<T> section = sectionAt(constitutive, interpolated(shape, thickness), 0.0, frame.area);
        drilling[p].row = director_shell::drillingRowAt(geometry.position, geometry.normal, thickness, shape, frame);
        drilling[p].scale = (constitutive.drillingFactor * weight) * section.a(2, 2);
    }
    return drilling;
}

[[nodiscard]] double dilatationOf(const PlateThermalStrain& thermal)
{
    return 0.5 * (thermal.membrane[0] + thermal.membrane[1]);
}

} // namespace

double shellTria3RotationalStiffness(const ShellTria3Geometry& geometry,
                                     const std::array<std::array<double, 3>, 3>& bending)
{
    Matrix3<double> matrix;
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            matrix(i, j) = bending[i][j];
    return rotationalStiffnessOf(geometry, matrix);
}

ShellTria3GeometryResult buildShellTria3Geometry(const std::array<base::Vec3, 3>& positions)
{
    std::array<Vector3<double>, 3> x{};
    for (std::size_t a = 0; a < 3; ++a)
        x[a] = vectorOf(positions[a]);
    const Vector3<double> e12 = difference(x[1], x[0]);
    const Vector3<double> e23 = difference(x[2], x[1]);
    const Vector3<double> e13 = difference(x[2], x[0]);
    const std::array<double, 3> length{lengthOf(e12), lengthOf(e23), lengthOf(e13)};
    const Vector3<double> normal = crossOf(e12, e13);
    const double twiceArea = lengthOf(normal);
    if (!(twiceArea > DEGENERATE_FACTOR * length[0] * length[2]))
        return refused("node3",
                       "expected a triangle, found ShellTria3.node1, ShellTria3.node2 and "
                       "ShellTria3.node3 on a line (or coincident); correct their "
                       "positions");
    const Vector3<double> z = scaledBy(normal, 1.0 / twiceArea);

    // The parallelogram the triangle is half of: its diagonal is the longest side (ties to the earlier side 1-2, 2-3,
    // 3-1), its corners O (the node opposite that side), A, O + (A − O) + (B − O), B, with A and B the ends of the side
    // in the order of the nodes. The element axes are those of the ShellQuad4 on these corners: x along the bisector
    // of its diagonals, unit(d13) − unit(d24) with d13 = (A − O) + (B − O) and d24 = B − A. On a right triangle x and
    // y are along the sides of the right angle.
    std::size_t longest = 0;
    for (std::size_t p = 1; p < 3; ++p)
        if (length[p] > length[longest] * (1.0 + EDGE_TIE_TOLERANCE))
            longest = p;
    const std::size_t opposite = (longest + 2) % 3;
    const Vector3<double> legA = difference(x[longest], x[opposite]);
    const Vector3<double> legB = difference(x[(longest + 1) % 3], x[opposite]);
    const Vector3<double> elementX = director_shell::unitOf(
        difference(director_shell::unitOf(sumOf(legA, legB)), director_shell::unitOf(difference(legB, legA))));
    const Vector3<double> elementY = crossOf(z, elementX);
    ShellTria3Geometry geometry;
    // The widths of the parallelogram (ShellQuad4: a = ½ |x2 + x3 − x1 − x4|, b = ½ |y3 + y4 − y1 − y2|).
    geometry.widthX = std::abs(dotOf(legA, elementX));
    geometry.widthY = std::abs(dotOf(legB, elementY));
    for (std::size_t r = 0; r < 3; ++r)
    {
        geometry.axes(r, 0) = elementX[r];
        geometry.axes(r, 1) = elementY[r];
        geometry.axes(r, 2) = z[r];
    }
    Vector3<double> centre{};
    for (std::size_t a = 0; a < 3; ++a)
        centre = sumOf(centre, scaledBy(x[a], 1.0 / 3.0));
    geometry.centre = {centre[0], centre[1], centre[2]};
    for (std::size_t a = 0; a < 3; ++a)
    {
        const Vector3<double> fromCentre = difference(x[a], centre);
        geometry.position[a] = {dotOf(fromCentre, elementX), dotOf(fromCentre, elementY), 0.0};
        geometry.dilatation[a] = geometry.position[a];
        geometry.normal[a] = {0.0, 0.0, 1.0};
    }
    // The reference direction: G1→G2.
    geometry.userAngle = std::atan2(dotOf(e12, elementY), dotOf(e12, elementX));

    // The plane Jacobian and the derivatives of the linear shapes.
    const double ax = geometry.position[1][0] - geometry.position[0][0];
    const double ay = geometry.position[1][1] - geometry.position[0][1];
    const double bx = geometry.position[2][0] - geometry.position[0][0];
    const double by = geometry.position[2][1] - geometry.position[0][1];
    geometry.determinant = ax * by - ay * bx;
    const std::array<double, 3> dXi{-1.0, 1.0, 0.0};
    const std::array<double, 3> dEta{-1.0, 0.0, 1.0};
    for (std::size_t a = 0; a < 3; ++a)
    {
        geometry.dX[a] = (by * dXi[a] - ay * dEta[a]) / geometry.determinant;
        geometry.dY[a] = (-bx * dXi[a] + ax * dEta[a]) / geometry.determinant;
    }
    ShellTria3GeometryResult result;
    result.geometry = geometry;
    return result;
}

std::optional<std::string> ShellTria3::integrationProblem(const Geometry& geometry,
                                                          const std::array<double, NODES>& thickness)
{
    for (const std::array<double, 2>& point : EDGE_MIDPOINTS)
        for (const double zeta : {-1.0, 1.0})
        {
            const Matrix3<double> j = director_shell::covariantAt(geometry.position, geometry.normal, thickness,
                                                                  shapeAt(point[0], point[1]), zeta);
            if (!(determinantOf(j) > 0.0))
                return std::string(
                    "expected a positive Jacobian at every integration point, found one not positive "
                    "(a thickness large against the element where the normals of its grid points "
                    "turn); remesh the element or reduce PARAM ShellNormalAngle");
        }
    return std::nullopt;
}

// K = Σ over the three mid-sides of w (Bᵀ C B + B_sᵀ H B_s + c_d A33 b_dᵀ b_d), w = j/6, as the ShellQuad4
// (docs/shell-quad4-formulation.md, section 9) without enhanced strains, which a constant strain has no use for:
// - B the rows of (e0, κ) and C = [[A, B], [B, D]] at the thickness of the point;
// - B_s the modified transverse shears (section 7 of that document): the mean shear of the element weighted by
//   √s_x0 and √s_y0, the rest (its rotational part, which vanishes at the centroid) by √s_x1 and √s_y1,
//     γ'x = √s_x0 γ̄x + √s_x1 (γx − γ̄x),  γ'y = √s_y0 γ̄y + √s_y1 (γy − γ̄y),
//   with the factors of shearFactorsOf above;
// - b_d the drilling row, present when the section has both a membrane and a bending stiffness.
template <typename T>
ScalarMatrix<T, ShellTria3::DOFS> ShellTria3::stiffness(const Geometry& geometry,
                                                        const PlateConstitutive<T>& constitutive,
                                                        const std::array<T, NODES>& thickness)
{
    const PlateConstitutive<T>& c = constitutive;
    std::array<std::array<Row<T>, 2>, 3> shears{};
    std::array<Row<T>, 2> meanShear{};
    if (c.hasBending)
    {
        const TiedShears<T> tied = tiedShearsOf(geometry, thickness);
        for (std::size_t p = 0; p < 3; ++p)
        {
            shears[p] = shearRowsAt(geometry, thickness, tied, EDGE_MIDPOINTS[p][0], EDGE_MIDPOINTS[p][1]);
            for (std::size_t a = 0; a < 2; ++a)
                for (std::size_t dof = 0; dof < DOFS; ++dof)
                    meanShear[a][dof] += shears[p][a][dof] / 3.0;
        }
    }
    ScalarMatrix<T, DOFS> k;
    for (std::size_t p = 0; p < 3; ++p)
    {
        const Shape shape = shapeAt(EDGE_MIDPOINTS[p][0], EDGE_MIDPOINTS[p][1]);
        const Frame frame = frameAt(geometry, shape);
        const double weight = POINT_WEIGHT * frame.area;
        const PointSection<T> section = sectionAt(c, interpolated(shape, thickness), 0.0, frame.area);
        addCongruence(k, planeRowsAt(geometry, thickness, shape, frame), planeMatrixOf(section), T(weight));
        if (c.hasBending)
        {
            const ShearFactors<T> factors = shearFactorsOf(geometry, section);
            const std::array<T, 2> onMean{squareRoot(factors.evenX), squareRoot(factors.evenY)};
            const std::array<T, 2> onRest{squareRoot(factors.oddX), squareRoot(factors.oddY)};
            ScalarMatrix<T, 2, DOFS> shear;
            for (std::size_t a = 0; a < 2; ++a)
                for (std::size_t dof = 0; dof < DOFS; ++dof)
                    shear(a, dof) = onMean[a] * meanShear[a][dof] + onRest[a] * (shears[p][a][dof] - meanShear[a][dof]);
            addCongruence(k, shear, section.h, T(weight));
        }
    }
    if (c.hasMembrane && c.hasBending && c.drillingFactor > 0.0)
    {
        for (const DrillingPoint<T>& point : drillingPointsOf(geometry, c, thickness))
        {
            for (std::size_t i = 0; i < DOFS; ++i)
            {
                if (point.row[i] == T(0.0))
                    continue;
                const T left = point.scale * point.row[i];
                for (std::size_t j = 0; j < DOFS; ++j)
                    k(i, j) += left * point.row[j];
            }
        }
    }
    return k;
}

double ShellTria3::drillingEnergy(const Geometry& geometry, const PlateConstitutive<double>& constitutive,
                                  const std::array<double, NODES>& thickness, const std::array<double, DOFS>& q)
{
    if (!constitutive.hasMembrane || !constitutive.hasBending || !(constitutive.drillingFactor > 0.0))
        return 0.0;
    double energy = 0.0;
    for (const DrillingPoint<double>& point : drillingPointsOf(geometry, constitutive, thickness))
    {
        double rotation = 0.0; // r = ω − θ_n at the point
        for (std::size_t i = 0; i < DOFS; ++i)
            rotation += point.row[i] * q[i];
        energy += 0.5 * point.scale * rotation * rotation;
    }
    return energy;
}

template ScalarMatrix<double, ShellTria3::DOFS> ShellTria3::stiffness(const Geometry&, const PlateConstitutive<double>&,
                                                                      const std::array<double, NODES>&);
template ScalarMatrix<Complex, ShellTria3::DOFS> ShellTria3::stiffness(const Geometry&,
                                                                       const PlateConstitutive<Complex>&,
                                                                       const std::array<Complex, NODES>&);
template ScalarMatrix<SecondOrderScalar, ShellTria3::DOFS> ShellTria3::stiffness(
    const Geometry&, const PlateConstitutive<SecondOrderScalar>&, const std::array<SecondOrderScalar, NODES>&);

// As the ShellQuad4 (docs/shell-quad4-formulation.md, section 10), at the mid-sides with w = j/6: the mass moments
// per unit area I0 = ρ t + NSM and I2 = ρ t³/12 of a homogeneous section,
//   M = Σ w (I0 N_uᵀ N_u + I2 N_βᵀ N_β),  β = Σ N_i θ_i × n_i the director increment.
// Lumped: m_i = Σ w I0 N_i on the three translations of node i, nothing on the rotations.
template <typename T>
ScalarMatrix<T, ShellTria3::DOFS> ShellTria3::mass(const Geometry& geometry, const T& density,
                                                   const T& nonStructuralMass, const std::array<T, NODES>& thickness,
                                                   MassFormulation formulation)
{
    ScalarMatrix<T, DOFS> result;
    if (realPart(density) == 0.0 && realPart(nonStructuralMass) == 0.0)
        return result;
    // θ × n = S θ
    std::array<std::array<std::array<double, 3>, 3>, NODES> skew{};
    for (std::size_t a = 0; a < NODES; ++a)
    {
        const Vector3<double>& n = geometry.normal[a];
        skew[a] = {{{0.0, n[2], -n[1]}, {-n[2], 0.0, n[0]}, {n[1], -n[0], 0.0}}};
    }
    for (const std::array<double, 2>& point : EDGE_MIDPOINTS)
    {
        const Shape shape = shapeAt(point[0], point[1]);
        const T t = interpolated(shape, thickness);
        const double weight = POINT_WEIGHT * geometry.determinant;
        const T translational = weight * (density * t + nonStructuralMass);
        const T rotary = weight * (density * t * t * t / 12.0);
        for (std::size_t a = 0; a < NODES; ++a)
        {
            if (formulation == MassFormulation::Lumped)
            {
                for (std::size_t k = 0; k < 3; ++k)
                    result(6 * a + k, 6 * a + k) += translational * shape.value[a];
                continue;
            }
            for (std::size_t b = 0; b < NODES; ++b)
            {
                const double shapes = shape.value[a] * shape.value[b];
                for (std::size_t k = 0; k < 3; ++k)
                    result(6 * a + k, 6 * b + k) += translational * shapes;
                for (std::size_t r = 0; r < 3; ++r)
                    for (std::size_t s = 0; s < 3; ++s)
                    {
                        double product = 0.0;
                        for (std::size_t m = 0; m < 3; ++m)
                            product += skew[a][m][r] * skew[b][m][s];
                        if (product != 0.0)
                            result(6 * a + 3 + r, 6 * b + 3 + s) += rotary * (shapes * product);
                    }
            }
        }
    }
    return result;
}

template ScalarMatrix<double, ShellTria3::DOFS> ShellTria3::mass(const Geometry&, const double&, const double&,
                                                                 const std::array<double, NODES>&, MassFormulation);
template ScalarMatrix<Complex, ShellTria3::DOFS> ShellTria3::mass(const Geometry&, const Complex&, const Complex&,
                                                                  const std::array<Complex, NODES>&, MassFormulation);
template ScalarMatrix<SecondOrderScalar, ShellTria3::DOFS> ShellTria3::mass(const Geometry&, const SecondOrderScalar&,
                                                                            const SecondOrderScalar&,
                                                                            const std::array<SecondOrderScalar, NODES>&,
                                                                            MassFormulation);

// The values at the centroid (ShellCentreRecovery.hpp), with the conventions of the ShellQuad4 (ShellQuad4Recovery):
// - strains: e0 = B_m q and the curvature of the tables, κ = −B_b q (the tables write ε(z) = ε_m − z κ);
// - forces: N = A (e0 − ε_th) + B (κ_d − κ_th) and M_d = B (e0 − ε_th) + D (κ_d − κ_th), κ_d the curvature of
//   ε(z) = e0 + z κ_d and ε_th + z κ_th the free thermal strain, its dilatation taken as the strains of the homothety
//   of the element (DirectorShellKinematics.hpp); the moments of the tables are −M_d (M = −∫σ z dz);
// - transverse shear forces: Q = S H S γ with S = diag(√s_x0, √s_y0) and γ the mean shear, the forces conjugate to γ
//   in the energy of the modified shears;
// - stresses at the fibre Z (ζ = 2 Z / t): σ = N/t + 12 Z M_d/t³, linear through the thickness with the resultants
//   N and M_d above: (G1 − 6 ζ G4)(e0 − ε_th) + (Z G2 − t G4)(κ_d − κ_th), as in ShellQuad4Recovery.cpp.
// The section is taken at the mean thickness of the three nodes.
template <typename T>
CentreRecoveryOperator<T, ShellTria3::DOFS> ShellTria3::recovery(const Geometry& geometry,
                                                                 const PlateConstitutive<T>& constitutive,
                                                                 const std::array<T, NODES>& thickness,
                                                                 const std::array<T, 2>& fibres,
                                                                 const PlateThermalStrain& thermal)
{
    const PlateConstitutive<T>& c = constitutive;
    const Shape shape = shapeAt(CENTROID, CENTROID);
    const Frame frame = frameAt(geometry, shape);
    const ScalarMatrix<T, 6, DOFS> rows = planeRowsAt(geometry, thickness, shape, frame);
    const T t = interpolated(shape, thickness);
    const PointSection<T> section = sectionAt(c, t, 0.0, frame.area);

    // The mechanical strains as affine rows: the thermal strain in the last column, subtracted.
    const std::array<T, 6> homothety = director_shell::dilatationStrainsOf(geometry.dilatation, rows);
    const double dilatation = thermal.isZero ? 0.0 : dilatationOf(thermal);
    const std::array<double, DOFS> homothetyDofs = director_shell::homothetyOf(geometry.dilatation);
    std::array<Affine<T>, 3> membrane{};
    std::array<Affine<T>, 3> curvature{};
    for (std::size_t r = 0; r < 3; ++r)
    {
        for (std::size_t k = 0; k < DOFS; ++k)
        {
            membrane[r][k] = rows(r, k);
            curvature[r][k] = rows(3 + r, k);
        }
        membrane[r][DOFS] = T(-thermal.membrane[r]) - dilatation * (homothety[r] - (r < 2 ? 1.0 : 0.0));
        curvature[r][DOFS] = T(-thermal.gradient[r]) - dilatation * homothety[3 + r];
    }

    CentreRecoveryOperator<T, DOFS> recovery;
    for (std::size_t i = 0; i < 3; ++i)
    {
        Affine<T> force{};
        Affine<T> moment{};
        std::array<Affine<T>, 2> stress{};
        for (std::size_t j = 0; j < 3; ++j)
        {
            addScaled(force, membrane[j], section.a(i, j));
            addScaled(force, curvature[j], section.b(i, j));
            addScaled(moment, membrane[j], -section.b(i, j));
            addScaled(moment, curvature[j], -section.d(i, j));
            for (std::size_t f = 0; f < 2; ++f)
            {
                const T zeta = 2.0 * fibres[f] / t;
                T onMembrane{};
                T onCurvature{};
                if (c.hasMembrane)
                    onMembrane += c.membrane(i, j);
                if (c.hasBending)
                    onCurvature += fibres[f] * c.bending(i, j);
                if (c.hasCoupling && c.hasMembrane && c.hasBending)
                {
                    onMembrane -= 6.0 * zeta * c.coupling(i, j);
                    onCurvature -= t * c.coupling(i, j);
                }
                addScaled(stress[f], membrane[j], onMembrane);
                addScaled(stress[f], curvature[j], onCurvature);
            }
        }
        setRow(recovery, centre_row::MEMBRANE_FORCE + i, force);
        setRow(recovery, centre_row::MOMENT + i, moment);
        setRow(recovery, centre_row::STRESS_FIBER1 + i, stress[0]);
        setRow(recovery, centre_row::STRESS_FIBER2 + i, stress[1]);
        // the total strains: no thermal column
        Affine<T> totalMembrane{};
        Affine<T> totalCurvature{};
        for (std::size_t k = 0; k < DOFS; ++k)
        {
            totalMembrane[k] = rows(i, k);
            totalCurvature[k] = -rows(3 + i, k);
        }
        setRow(recovery, centre_row::MEMBRANE_STRAIN + i, totalMembrane);
        setRow(recovery, centre_row::CURVATURE + i, totalCurvature);
    }
    if (c.hasBending)
    {
        // the tied field is linear: its value at the centroid is its mean
        const TiedShears<T> tied = tiedShearsOf(geometry, thickness);
        const std::array<Row<T>, 2> shear = shearRowsAt(geometry, thickness, tied, CENTROID, CENTROID);
        const ShearFactors<T> factors = shearFactorsOf(geometry, section);
        const std::array<T, 2> scale{squareRoot(factors.evenX), squareRoot(factors.evenY)};
        for (std::size_t i = 0; i < 2; ++i)
        {
            Affine<T> force{};
            for (std::size_t j = 0; j < 2; ++j)
            {
                const T onShear = scale[i] * section.h(i, j) * scale[j];
                for (std::size_t k = 0; k < DOFS; ++k)
                    force[k] += onShear * shear[j][k];
            }
            // the shear of the free dilatation (directors that are not normal to the element), subtracted
            for (std::size_t k = 0; k < DOFS; ++k)
                force[DOFS] -= dilatation * force[k] * homothetyDofs[k];
            setRow(recovery, centre_row::SHEAR_FORCE + i, force);
        }
    }
    return recovery;
}

template CentreRecoveryOperator<double, ShellTria3::DOFS> ShellTria3::recovery(const Geometry&,
                                                                               const PlateConstitutive<double>&,
                                                                               const std::array<double, NODES>&,
                                                                               const std::array<double, 2>&,
                                                                               const PlateThermalStrain&);
template CentreRecoveryOperator<Complex, ShellTria3::DOFS> ShellTria3::recovery(const Geometry&,
                                                                                const PlateConstitutive<Complex>&,
                                                                                const std::array<Complex, NODES>&,
                                                                                const std::array<Complex, 2>&,
                                                                                const PlateThermalStrain&);
template CentreRecoveryOperator<SecondOrderScalar, ShellTria3::DOFS> ShellTria3::recovery(
    const Geometry&, const PlateConstitutive<SecondOrderScalar>&, const std::array<SecondOrderScalar, NODES>&,
    const std::array<SecondOrderScalar, 2>&, const PlateThermalStrain&);

// F_a = Σ (1/6) p N_a d at the three interior points, d = det along the normal (or det times the unit direction of a
// FacePressureLoad with CID or N), p = Σ N_k P_k in the order of the connectivity. P4 is not used.
std::array<double, ShellTria3::DOFS> ShellTria3::pressureLoads(const Geometry& geometry,
                                                               const std::array<double, 4>& cornerPressures,
                                                               const std::optional<base::Vec3>& direction)
{
    std::array<double, DOFS> loads{};
    const Vector3<double> along =
        direction ? Vector3<double>{(*direction)[0], (*direction)[1], (*direction)[2]} : Vector3<double>{0.0, 0.0, 1.0};
    for (const std::array<double, 2>& point : INTERIOR_POINTS)
    {
        const Shape shape = shapeAt(point[0], point[1]);
        const double p = shape.value[0] * cornerPressures[0] + shape.value[1] * cornerPressures[1] +
                         shape.value[2] * cornerPressures[2];
        for (std::size_t a = 0; a < NODES; ++a)
            for (std::size_t k = 0; k < 3; ++k)
                loads[6 * a + k] += POINT_WEIGHT * p * shape.value[a] * geometry.determinant * along[k];
    }
    return loads;
}

// f = Σ over the three mid-sides of w Bᵀ S0, w = j/6, S0 = C ε_th the initial resultants of the free thermal strain
// ε_th = (ε_m, gradient), ε(z) = ε_m + z · gradient (docs/shell-quad4-formulation.md, section 12), less its dilatation
// (its mean in-plane strain), whose loads are K q for the homothety q of the element (addDilatationLoads): a free
// thermal expansion leaves the element without stress, whatever its directors.
std::array<double, ShellTria3::DOFS> ShellTria3::thermalLoads(const Geometry& geometry,
                                                              const PlateConstitutive<double>& constitutive,
                                                              const std::array<double, NODES>& thickness,
                                                              const PlateThermalStrain& thermal)
{
    std::array<double, DOFS> loads{};
    if (thermal.isZero)
        return loads;
    const double dilatation = dilatationOf(thermal);
    for (const std::array<double, 2>& point : EDGE_MIDPOINTS)
    {
        const Shape shape = shapeAt(point[0], point[1]);
        const Frame frame = frameAt(geometry, shape);
        const ScalarMatrix<double, 6, DOFS> rows = planeRowsAt(geometry, thickness, shape, frame);
        std::array<double, 6> strain{};
        for (std::size_t r = 0; r < 3; ++r)
        {
            strain[r] = thermal.membrane[r] - (r < 2 ? dilatation : 0.0);
            strain[3 + r] = thermal.gradient[r];
        }
        if (thermal.hasDeparture)
        {
            // The temperature of each grid point: the strain of its departure from the mean, interpolated here.
            const double departure = interpolated(
                shape, std::array<double, NODES>{thermal.departure[0], thermal.departure[1], thermal.departure[2]});
            for (std::size_t r = 0; r < 3; ++r)
            {
                strain[r] += departure * thermal.membranePerDegree[r];
                strain[3 + r] += departure * thermal.gradientPerDegree[r];
            }
        }
        const PointSection<double> section = sectionAt(constitutive, interpolated(shape, thickness), 0.0, frame.area);
        const std::array<double, 6> resultants = productOf(planeMatrixOf(section), strain);
        const double weight = POINT_WEIGHT * frame.area;
        for (std::size_t k = 0; k < DOFS; ++k)
        {
            double sum = 0.0;
            for (std::size_t r = 0; r < 6; ++r)
                sum += rows(r, k) * resultants[r];
            loads[k] += weight * sum;
        }
    }
    director_shell::addDilatationLoads(loads, stiffness(geometry, constitutive, thickness), geometry.dilatation,
                                       dilatation);
    return loads;
}

template <typename T>
ShellTria3::PreloadForces<T> ShellTria3::preloadForces(const Geometry& geometry,
                                                       const PlateConstitutive<T>& constitutive,
                                                       const std::array<T, NODES>& thickness,
                                                       const PlateThermalStrain& thermal,
                                                       const std::array<double, DOFS>& d)
{
    // The fibres enter the stresses only.
    const CentreRecoveryOperator<T, DOFS> centre =
        recovery(geometry, constitutive, thickness, std::array<T, 2>{}, thermal);
    // The resultants of the centre, each conjugate to its strain: the recovery gives the moments with the opposite
    // sign.
    std::array<T, 6> resultants{};
    for (std::size_t i = 0; i < 3; ++i)
    {
        T force = centre(centre_row::MEMBRANE_FORCE + i, DOFS);
        T moment = centre(centre_row::MOMENT + i, DOFS);
        for (std::size_t k = 0; k < DOFS; ++k)
        {
            force += centre(centre_row::MEMBRANE_FORCE + i, k) * d[k];
            moment += centre(centre_row::MOMENT + i, k) * d[k];
        }
        resultants[i] = force;
        resultants[3 + i] = -moment;
    }
    // The force that the translations of the reference surface carry (section 12 of the quadrilateral document): N
    // itself on a flat element, N − M / R along a surface of radius R whose directors are shared.
    const Shape shape = shapeAt(CENTROID, CENTROID);
    PreloadForces<T> forces{};
    forces[0] = director_shell::carriedMembraneForceAt(geometry.position, geometry.normal, thickness, shape,
                                                       frameAt(geometry, shape), resultants);
    return forces;
}

template ShellTria3::PreloadForces<double> ShellTria3::preloadForces(const Geometry&, const PlateConstitutive<double>&,
                                                                     const std::array<double, NODES>&,
                                                                     const PlateThermalStrain&,
                                                                     const std::array<double, DOFS>&);
template ShellTria3::PreloadForces<Complex> ShellTria3::preloadForces(const Geometry&,
                                                                      const PlateConstitutive<Complex>&,
                                                                      const std::array<Complex, NODES>&,
                                                                      const PlateThermalStrain&,
                                                                      const std::array<double, DOFS>&);
template ShellTria3::PreloadForces<SecondOrderScalar> ShellTria3::preloadForces(
    const Geometry&, const PlateConstitutive<SecondOrderScalar>&, const std::array<SecondOrderScalar, NODES>&,
    const PlateThermalStrain&, const std::array<double, DOFS>&);

base::MatN<ShellTria3::DOFS> ShellTria3::differentialStiffness(const Geometry& geometry,
                                                               const PreloadForces<double>& forces)
{
    base::MatN<DOFS> k;
    addMembraneDifferentialStiffness<NODES, 6>(k, geometry.dX, geometry.dY, 0.5 * geometry.determinant, forces[0]);
    return k;
}

} // namespace oos::elements
