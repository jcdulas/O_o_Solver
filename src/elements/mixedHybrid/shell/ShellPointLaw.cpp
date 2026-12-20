#include "oos/elements/mixedHybrid/shell/ShellPointLaw.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/InternalError.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/elements/mixedHybrid/core/DenseDecompositions.hpp"
#include "oos/elements/mixedHybrid/core/DualScalar.hpp"
#include "oos/elements/mixedHybrid/core/JacobiEigen.hpp"
#include "oos/elements/mixedHybrid/core/Matrix.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace oos::elements::mixedHybrid
{

namespace
{

// A 6 × 6 map of the membrane and bending strains (e11, e22, γ12, κ11, κ22, 2 κ12), by rows.
using Matrix66 = std::array<std::array<double, 6>, 6>;

// The plane symmetric tensor of a strain-like Voigt vector (engineering shear), and back.
Matrix22 tensorOf(const Voigt3& v)
{
    return {{{v[0], 0.5 * v[2]}, {0.5 * v[2], v[1]}}};
}

Voigt3 strainOf(const Matrix22& t)
{
    return {t[0][0], t[1][1], t[0][1] + t[1][0]};
}

Matrix22 product22(const Matrix22& a, const Matrix22& b)
{
    Matrix22 out{};
    for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 2; ++j)
            out[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j];
    return out;
}

// a + s b
Matrix22 plusScaled22(const Matrix22& a, double s, const Matrix22& b)
{
    Matrix22 out{};
    for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 2; ++j)
            out[i][j] = a[i][j] + s * b[i][j];
    return out;
}

// K X + X K
Matrix22 symmetricProduct(const Matrix22& k, const Matrix22& x)
{
    return plusScaled22(product22(k, x), 1.0, product22(x, k));
}

// The curvature tensor K of the surface of the grid points in the local frame (PointGeometry::curvature), made
// exactly symmetric: the Weingarten map is self-adjoint, its round-off is not.
Matrix22 curvatureOf(const PointGeometry& g)
{
    const Matrix22 k = g.curvature();
    const double offDiagonal = 0.5 * (k[0][1] + k[1][0]);
    return {{{k[0][0], offDiagonal}, {offDiagonal, k[1][1]}}};
}

// (I + z0 K)⁻¹: the lengths along the surface at z0 over those along the surface of the grid points, inverted.
// Throws SolverError when the surface at z0 folds (z0 at or past a centre of curvature: a model problem).
Matrix22 inverseShifter(const Matrix22& k, double z0)
{
    const Matrix22 s{{{1.0 + z0 * k[0][0], z0 * k[0][1]}, {z0 * k[1][0], 1.0 + z0 * k[1][1]}}};
    const double det = s[0][0] * s[1][1] - s[0][1] * s[1][0];
    if (!(det > 0.0))
        throw base::SolverError(base::concatenate(
            {"expected the middle of the material of a shell of ", "MixedHybridFormulation",
             " on the side of the centres of curvature of its surface, found it at ", base::formatReal(z0),
             " from the grid points, where the surface of radius ", base::formatReal(1.0 / std::max(std::fabs(k[0][0]),
             std::fabs(k[1][1]))), " folds; give an offset (or a bottomOffset) smaller than the radius"}));
    return {{{s[1][1] / det, -s[0][1] / det}, {-s[1][0] / det, s[0][0] / det}}};
}

// The membrane strain and the change of curvature of a surface, as tensors in the local frame.
struct SurfaceStrains
{
    Matrix22 membrane{};
    Matrix22 bending{};
};

// The strains of the parallel surface at z0 along the normal (the middle of the material) from those (e, κ) of the
// surface of the grid points (κ = −δb, the formulation's measure). Under the Kirchhoff kinematics that surface is
// X + z0 ν and moves with u + z0 δν. Its metric is a − 2 z0 b + z0² c, c = b a⁻¹ b the third fundamental form, and
// its second fundamental form b − z0 c (P. M. Naghdi, The theory of shells and plates, Handbuch der Physik VIa/2,
// Springer, 1972). With K = −b and a = I in the local frame:
//   Ê = e + z0 κ + z0²/2 δc,  κ̂ = κ + z0 δc,  δc = κ K + K κ − 2 K e K,
// components on the unit vectors of the local frame of the grid surface, along which the parallel surface has the
// lengths S0 = I + z0 K; on its own unit vectors (the same directions):
//   ε_m = S0⁻¹ Ê S0⁻¹,  κ_m = S0⁻¹ κ̂ S0⁻¹.
// With `curvatureChange` the bending strain is the change of its curvature tensor K_m = K S0⁻¹,
// κ*_m = κ_m − (K_m ε_m + ε_m K_m), so that the strain at ζ from it is ε_m + ζ κ*_m to first order in ζ K_m
// (middleSectionAt).
SurfaceStrains parallelStrains(const Matrix22& k, double z0, const SurfaceStrains& grid, bool curvatureChange)
{
    const Matrix22& e = grid.membrane;
    const Matrix22& kappa = grid.bending;
    const Matrix22 dc = plusScaled22(symmetricProduct(k, kappa), -2.0, product22(k, product22(e, k)));
    const Matrix22 membrane = plusScaled22(plusScaled22(e, z0, kappa), 0.5 * z0 * z0, dc);
    const Matrix22 bending = plusScaled22(kappa, z0, dc);
    const Matrix22 si = inverseShifter(k, z0);
    SurfaceStrains out{product22(si, product22(membrane, si)), product22(si, product22(bending, si))};
    if (curvatureChange)
        out.bending = plusScaled22(out.bending, -1.0, symmetricProduct(product22(k, si), out.membrane));
    return out;
}

// G: the strains (ε_m, κ_m or κ*_m) of the parallel surface at z0 per unit strain (e, κ) of the surface of the grid
// points, column by column.
Matrix66 strainMap(const Matrix22& k, double z0, bool curvatureChange)
{
    Matrix66 g{};
    for (std::size_t j = 0; j < 6; ++j)
    {
        Voigt3 e{};
        Voigt3 kappa{};
        (j < 3 ? e[j] : kappa[j - 3]) = 1.0;
        const SurfaceStrains m = parallelStrains(k, z0, {tensorOf(e), tensorOf(kappa)}, curvatureChange);
        const Voigt3 em = strainOf(m.membrane);
        const Voigt3 km = strainOf(m.bending);
        for (std::size_t i = 0; i < 3; ++i)
        {
            g[i][j] = em[i];
            g[3 + i][j] = km[i];
        }
    }
    return g;
}

// L: the matrix of X ↦ K X + X K on strain-like Voigt vectors.
Matrix33 symmetricProductMatrix(const Matrix22& k)
{
    Matrix33 l{};
    for (std::size_t j = 0; j < 3; ++j)
    {
        Voigt3 unit{};
        unit[j] = 1.0;
        const Voigt3 column = strainOf(symmetricProduct(k, tensorOf(unit)));
        for (std::size_t i = 0; i < 3; ++i)
            l[i][j] = column[i];
    }
    return l;
}

// The section about the middle of its material on the strains (ε, κ*) of that surface, its curvature K_m: the strain
// at ζ is ε(ζ) = ε + ζ κ* − ζ²/2 L κ* (L of K_m; parallelStrains with ζ for z0, to first order in ζ K_m) and the
// area at ζ over that of the middle surface 1 + ζ tr K_m. The energy ½ ∫ ε(ζ)ᵀ Q ε(ζ) (1 + ζ tr K_m) dζ and the
// work of the free strains ∫ ε(ζ)ᵀ Q α (T0 + ζ T1) (1 + ζ tr K_m) dζ (T0 the temperature of the middle) give, to the
// same order, with the moments A, B, D, E3 of Q about the middle and those of Q α:
//   A* = A + tr K_m B,  B* = B + tr K_m D − ½ D L,  D* = D + tr K_m E3 − ½ (E3 L + Lᵀ E3),
//   N_T* = (A_T + tr K_m B_T) T0 + (B_T + tr K_m D_T) T1,
//   M_T* = (B_T + tr K_m D_T − ½ Lᵀ D_T) T0 + (D_T + tr K_m E_T − ½ Lᵀ E_T) T1.
SectionPoint withCurvatureTerms(const SectionPoint& plate, const Matrix22& km)
{
    const double trace = km[0][0] + km[1][1];
    const Matrix33 l = symmetricProductMatrix(km);
    const Matrix33 dl = product33(plate.d, l);
    const Matrix33 el = product33(plate.e3, l);
    SectionPoint sp = plate;
    for (std::size_t i = 0; i < 3; ++i)
    {
        for (std::size_t j = 0; j < 3; ++j)
        {
            sp.a[i][j] = plate.a[i][j] + trace * 0.5 * (plate.b[i][j] + plate.b[j][i]);
            sp.b[i][j] = plate.b[i][j] + trace * plate.d[i][j] - 0.5 * dl[i][j];
            sp.d[i][j] = plate.d[i][j] + trace * plate.e3[i][j] - 0.5 * (el[i][j] + el[j][i]);
        }
    }
    const Voigt3 ld = transposeTimes33(l, plate.thermalD);
    const Voigt3 le = transposeTimes33(l, plate.thermalE);
    for (std::size_t i = 0; i < 3; ++i)
    {
        sp.thermalA[i] = plate.thermalA[i] + trace * plate.thermalB[i];
        sp.thermalB[i] = plate.thermalB[i] + trace * plate.thermalD[i];
        sp.thermalBm[i] = plate.thermalBm[i] + trace * plate.thermalD[i] - 0.5 * ld[i];
        sp.thermalD[i] = plate.thermalD[i] + trace * plate.thermalE[i] - 0.5 * le[i];
    }
    return sp;
}

// The section moved from its reference surface to the middle of its material, z = point.middle along the normal: the
// moments of Q, Q α and ρ about the middle, B − z A, D − 2 z B + z² A, E3 − 3 z D + 3 z² B − z³ A (the same for Q α),
// I1 − z I0 and I2 − 2 z I1 + z² I0; its thermal resultants are then those of the temperature T0 of the middle.
SectionPoint movedToMiddle(const SectionPoint& reference)
{
    const double z = reference.middle;
    if (z == 0.0)
        return reference;
    SectionPoint sp = reference;
    for (std::size_t i = 0; i < 3; ++i)
    {
        for (std::size_t j = 0; j < 3; ++j)
        {
            const double a = reference.a[i][j];
            const double b = reference.b[i][j];
            const double bs = 0.5 * (reference.b[i][j] + reference.b[j][i]);
            const double d = reference.d[i][j];
            sp.b[i][j] = b - z * a;
            sp.d[i][j] = d - 2.0 * z * bs + z * z * a;
            sp.e3[i][j] = reference.e3[i][j] - 3.0 * z * d + 3.0 * z * z * bs - z * z * z * a;
        }
        const double ta = reference.thermalA[i];
        const double tb = reference.thermalB[i];
        const double td = reference.thermalD[i];
        sp.thermalB[i] = tb - z * ta;
        sp.thermalBm[i] = reference.thermalBm[i] - z * ta;
        sp.thermalD[i] = td - 2.0 * z * tb + z * z * ta;
        sp.thermalE[i] = reference.thermalE[i] - 3.0 * z * td + 3.0 * z * z * tb - z * z * z * ta;
    }
    const std::array<double, 3> m = reference.mass;
    sp.mass = {m[0], m[1] - z * m[0], m[2] - 2.0 * z * m[1] + z * z * m[0]};
    return sp;
}

// The homothety terms of a section about the middle of its material on a curved surface of curvature K_m, per unit
// temperature T0 of the middle and per unit gradient: a free uniform dilatation ε_f (the membrane part of
// [A B; Bᵀ D]⁻¹ (N_T, M_T)) takes the change of curvature −sym(ε_f K_m) of the homothety of the middle surface, its
// fibres lengthening with it (which the kinematics of the shell leaves out), so that it is free of stress.
void setHomothety(SectionPoint& sp, const Matrix22& km)
{
    const Matrix compliance = membraneBendingCompliance(sp);
    const std::array<std::pair<Voigt3, Voigt3>, 2> resultants{std::pair{sp.thermalA, sp.thermalBm},
                                                              std::pair{sp.thermalB, sp.thermalD}};
    for (std::size_t t = 0; t < 2; ++t)
    {
        Vector r(6);
        for (std::size_t i = 0; i < 3; ++i)
        {
            r[i] = resultants[t].first[i];
            r[3 + i] = resultants[t].second[i];
        }
        const Vector f = compliance * r;
        const Matrix22 strain = tensorOf({f[0], f[1], f[2]});
        const Matrix22 product = product22(strain, km);
        const Matrix22 bending{{{-product[0][0], -0.5 * (product[0][1] + product[1][0])},
                                {-0.5 * (product[0][1] + product[1][0]), -product[1][1]}}};
        const Voigt3 change = strainOf(bending);
        std::array<double, 6>& homothety = t == 0 ? sp.homothetyPerRise : sp.homothetyPerGradient;
        homothety = {0.0, 0.0, 0.0, change[0], change[1], change[2]};
    }
}

// The thermal terms of a section about the middle of its material for the temperature T0 of the reference surface of
// the section (the temperature of the middle is T0 + z T1, z = point.middle).
void toReferenceTemperature(SectionPoint& sp)
{
    const double z = sp.middle;
    for (std::size_t i = 0; i < 3; ++i)
    {
        sp.thermalB[i] += z * sp.thermalA[i];
        sp.thermalD[i] += z * sp.thermalBm[i];
    }
    for (std::size_t i = 0; i < 6; ++i)
        sp.homothetyPerGradient[i] += z * sp.homothetyPerRise[i];
}

// μ0 Gᵀ M G of a 6 × 6 matrix M, and μ0 Gᵀ v of a 6-vector.
Matrix66 movedStiffness(const Matrix66& m, const Matrix66& g, double mu0)
{
    Matrix66 mg{};
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 6; ++j)
            for (std::size_t k = 0; k < 6; ++k)
                mg[i][j] += m[i][k] * g[k][j];
    Matrix66 out{};
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 6; ++j)
        {
            for (std::size_t k = 0; k < 6; ++k)
                out[i][j] += g[k][i] * mg[k][j];
            out[i][j] *= mu0;
        }
    return out;
}

std::array<double, 6> movedResultant(const Voigt3& force, const Voigt3& moment, const Matrix66& g, double mu0)
{
    std::array<double, 6> out{};
    for (std::size_t i = 0; i < 6; ++i)
    {
        for (std::size_t k = 0; k < 3; ++k)
            out[i] += g[k][i] * force[k] + g[3 + k][i] * moment[k];
        out[i] *= mu0;
    }
    return out;
}

bool isFlat(const PointGeometry& g)
{
    for (const SpaceVector& d : g.dnu)
        for (double v : d)
            if (v != 0.0)
                return false;
    return true;
}

// The covariant basis of the surface at z0 along the normal: a_α + z0 ∂_α ν.
SurfaceFrame offsetBasis(const PointGeometry& g, double offset)
{
    return {add3(g.a[0], scl3(g.dnu[0], offset)), add3(g.a[1], scl3(g.dnu[1], offset))};
}

// The eigenvalues of the scaled membrane-bending matrix of a membrane-only or bending-only section below this fraction
// of the largest are its null space (they are zero but for the round-off of the offset terms).
constexpr double COMPLIANCE_EIGENVALUE_RATIO = 1e-10;

bool isZero(const Matrix33& m)
{
    for (const auto& row : m)
        for (const double v : row)
            if (v != 0.0)
                return false;
    return true;
}

// [A B; Bᵀ D] as a 6 × 6 matrix.
Matrix membraneBendingMatrix(const SectionPoint& point)
{
    Matrix m(6, 6);
    for (std::size_t i = 0; i < 3; ++i)
    {
        for (std::size_t j = 0; j < 3; ++j)
        {
            m(i, j) = point.a[i][j];
            m(i, 3 + j) = point.b[i][j];
            m(3 + i, j) = point.b[j][i];
            m(3 + i, 3 + j) = point.d[i][j];
        }
    }
    return m;
}

} // namespace

std::optional<Matrix33> inverse33(const Matrix33& m)
{
    // cofactors of the first row
    const double c00 = m[1][1] * m[2][2] - m[2][1] * m[1][2];
    const double c01 = m[1][0] * m[2][2] - m[2][0] * m[1][2];
    const double c02 = m[1][0] * m[2][1] - m[2][0] * m[1][1];
    const double det = m[0][0] * c00 - m[0][1] * c01 + m[0][2] * c02;
    if (det == 0.0)
        return std::nullopt;
    Matrix33 r{};
    r[0][0] = c00 / det;
    r[0][1] = -(m[0][1] * m[2][2] - m[2][1] * m[0][2]) / det;
    r[0][2] = (m[0][1] * m[1][2] - m[1][1] * m[0][2]) / det;
    r[1][0] = -c01 / det;
    r[1][1] = (m[0][0] * m[2][2] - m[2][0] * m[0][2]) / det;
    r[1][2] = -(m[0][0] * m[1][2] - m[1][0] * m[0][2]) / det;
    r[2][0] = c02 / det;
    r[2][1] = -(m[0][0] * m[2][1] - m[2][0] * m[0][1]) / det;
    r[2][2] = (m[0][0] * m[1][1] - m[1][0] * m[0][1]) / det;
    return r;
}

Voigt3 times33(const Matrix33& m, const Voigt3& v)
{
    return {m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2], m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
            m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2]};
}

Voigt3 transposeTimes33(const Matrix33& m, const Voigt3& v)
{
    return {m[0][0] * v[0] + m[1][0] * v[1] + m[2][0] * v[2], m[0][1] * v[0] + m[1][1] * v[1] + m[2][1] * v[2],
            m[0][2] * v[0] + m[1][2] * v[1] + m[2][2] * v[2]};
}

Matrix33 product33(const Matrix33& a, const Matrix33& b)
{
    Matrix33 out{};
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            for (std::size_t k = 0; k < 3; ++k)
                out[i][j] += a[i][k] * b[k][j];
    return out;
}

SectionPoint sectionAt(const ShellSection& section, double offset, double xi, double eta, const SurfaceFrame& frame)
{
    SectionPoint sp = section.at(xi, eta, frame);
    if (offset == 0.0)
        return sp;
    const double z0 = offset;
    const Matrix33 a = sp.a;
    const Matrix33 b = sp.b;
    const Matrix33 d = sp.d;
    for (std::size_t i = 0; i < 3; ++i)
    {
        for (std::size_t jj = 0; jj < 3; ++jj)
        {
            sp.b[i][jj] = b[i][jj] + z0 * a[i][jj];
            sp.d[i][jj] = d[i][jj] + 2.0 * z0 * b[i][jj] + z0 * z0 * a[i][jj];
        }
        // T0 is the temperature of the reference surface of the section: a force N there adds the moment z0 N about
        // the surface of the grid points.
        const double ta = sp.thermalA[i];
        const double tb = sp.thermalB[i];
        sp.thermalBm[i] += z0 * ta;
        sp.thermalD[i] += z0 * tb;
    }
    const std::array<double, 3> m = sp.mass;
    sp.mass = {m[0], m[1] + z0 * m[0], m[2] + 2.0 * z0 * m[1] + z0 * z0 * m[0]};
    return sp;
}

SectionPoint middleSectionAt(const ShellSection& section, double offset, double xi, double eta,
                             const PointGeometry& g)
{
    SectionPoint sp = movedToMiddle(section.at(xi, eta, g.e));
    if (!isFlat(g))
    {
        const Matrix22 k = curvatureOf(g);
        const Matrix22 km = product22(k, inverseShifter(k, offset + sp.middle));
        if (sp.parts == SectionParts::MembraneAndBending)
            sp = withCurvatureTerms(sp, km);
        setHomothety(sp, km);
    }
    toReferenceTemperature(sp);
    return sp;
}

Matrix middleStrainMap(const PointGeometry& g, double distance, SectionParts parts)
{
    const bool curved = !isFlat(g);
    const Matrix66 map =
        strainMap(curved ? curvatureOf(g) : Matrix22{}, distance, curved && parts == SectionParts::MembraneAndBending);
    Matrix out(6, 6);
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 6; ++j)
            out(i, j) = map[i][j];
    return out;
}

SectionPoint sectionAtGeometry(const ShellSection& section, double offset, double xi, double eta,
                               const PointGeometry& g)
{
    if (isFlat(g))
        return sectionAt(section, offset, xi, eta, g.e);
    const SectionPoint middle = middleSectionAt(section, offset, xi, eta, g);
    const double z = offset + middle.middle;
    const Matrix66 map = strainMap(curvatureOf(g), z, middle.parts == SectionParts::MembraneAndBending);
    const double mu = z == 0.0 ? 1.0 : offsetArea(g, z);
    Matrix66 stiffness{};
    for (std::size_t i = 0; i < 3; ++i)
    {
        for (std::size_t j = 0; j < 3; ++j)
        {
            stiffness[i][j] = middle.a[i][j];
            stiffness[i][3 + j] = middle.b[i][j];
            stiffness[3 + i][j] = middle.b[j][i];
            stiffness[3 + i][3 + j] = middle.d[i][j];
        }
    }
    const Matrix66 moved = movedStiffness(stiffness, map, mu);
    // per unit rise T0 of the reference surface of the section, and per unit gradient T1
    const std::array<double, 6> rise = movedResultant(middle.thermalA, middle.thermalBm, map, mu);
    const std::array<double, 6> gradient = movedResultant(middle.thermalB, middle.thermalD, map, mu);
    SectionPoint sp = middle;
    for (std::size_t i = 0; i < 3; ++i)
    {
        for (std::size_t j = 0; j < 3; ++j)
        {
            sp.a[i][j] = moved[i][j];
            sp.b[i][j] = moved[i][3 + j];
            sp.d[i][j] = moved[3 + i][3 + j];
        }
        sp.thermalA[i] = rise[i];
        sp.thermalBm[i] = rise[3 + i];
        sp.thermalB[i] = gradient[i];
        sp.thermalD[i] = gradient[3 + i];
    }
    // the free strains map back with G⁻¹: the homothety terms too
    Matrix mapMatrix(6, 6);
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 6; ++j)
            mapMatrix(i, j) = map[i][j];
    const std::optional<Matrix> inverseMap = inverse(mapMatrix);
    if (!inverseMap)
        throw base::InternalError("singular strain map of an offset shell");
    const Vector riseHomothety = *inverseMap * std::span<const double>(middle.homothetyPerRise);
    const Vector gradientHomothety = *inverseMap * std::span<const double>(middle.homothetyPerGradient);
    for (std::size_t i = 0; i < 6; ++i)
    {
        sp.homothetyPerRise[i] = riseHomothety[i];
        sp.homothetyPerGradient[i] = gradientHomothety[i];
    }
    // the third moments are in the curvature terms of the law of the middle
    sp.e3 = {};
    sp.thermalE = {};
    sp.middle = 0.0;
    const std::array<double, 3> m = middle.mass;
    sp.mass = {mu * m[0], mu * (m[1] + z * m[0]), mu * (m[2] + 2.0 * z * m[1] + z * z * m[0])};
    return sp;
}

double offsetArea(const PointGeometry& g, double offset)
{
    const SurfaceFrame a = offsetBasis(g, offset);
    return norm3(cross3(a[0], a[1])) / g.j;
}

bool isFlatPoint(const PointGeometry& g)
{
    return isFlat(g);
}

SectionLaws sectionLaws(const SectionPoint& point)
{
    SectionLaws laws;
    if (point.parts == SectionParts::MembraneOnly && isZero(point.d))
    {
        // no moments: the membrane alone
        laws.abar = point.a;
        laws.b = point.b;
        laws.h = point.h;
        return laws;
    }
    const std::optional<Matrix33> dinv = inverse33(point.d);
    if (!dinv)
        throw base::InternalError("bending stiffness of the section is singular");
    laws.dinv = *dinv;
    Matrix33 bt{};
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            bt[i][j] = point.b[j][i];
    laws.dinvBt = product33(laws.dinv, bt);
    laws.bDinvBt = product33(point.b, laws.dinvBt);
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            laws.abar[i][j] = point.a[i][j] - laws.bDinvBt[i][j];
    laws.b = point.b;
    laws.h = point.h;
    laws.coupled = !isZero(point.b);
    return laws;
}

bool sectionCarriesMoments(SectionParts parts, double offset)
{
    return parts != SectionParts::MembraneOnly || offset != 0.0;
}

Matrix membraneBendingCompliance(const SectionPoint& point)
{
    const Matrix m = membraneBendingMatrix(point);
    if (point.parts == SectionParts::MembraneAndBending)
    {
        std::optional<Matrix> inverseM = inverse(m);
        if (!inverseM)
            throw base::InternalError("singular membrane-bending section");
        return std::move(*inverseM);
    }
    // a generalised inverse S (S M S)⁺ S: the scaling takes the units of A and D out of the eigenvalues
    std::array<double, 6> scale{};
    for (std::size_t i = 0; i < 6; ++i)
        scale[i] = m(i, i) > 0.0 ? 1.0 / std::sqrt(m(i, i)) : 0.0;
    Matrix scaled(6, 6);
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 6; ++j)
            scaled(i, j) = scale[i] * m(i, j) * scale[j];
    const SymmetricEigen eigen = jacobiEigen(scaled);
    double largest = 0.0;
    for (const double value : eigen.values)
        largest = std::max(largest, value);
    if (!(largest > 0.0))
        throw base::InternalError("section without stiffness");
    Matrix out(6, 6);
    for (std::size_t k = 0; k < 6; ++k)
    {
        if (!(eigen.values[k] > COMPLIANCE_EIGENVALUE_RATIO * largest))
            continue;
        for (std::size_t i = 0; i < 6; ++i)
            for (std::size_t j = 0; j < 6; ++j)
                out(i, j) += scale[i] * eigen.vectors(i, k) * eigen.vectors(j, k) * scale[j] / eigen.values[k];
    }
    return out;
}

std::pair<Voigt3, Voigt3> freeStrains(const SectionPoint& point, const std::array<double, 2>& temperatures)
{
    Vector r(6);
    for (std::size_t i = 0; i < 3; ++i)
    {
        r[i] = point.thermalA[i] * temperatures[0] + point.thermalB[i] * temperatures[1];
        r[3 + i] = point.thermalBm[i] * temperatures[0] + point.thermalD[i] * temperatures[1];
    }
    const Vector f = membraneBendingCompliance(point) * r;
    std::array<double, 6> out{};
    for (std::size_t i = 0; i < 6; ++i)
        out[i] = f[i] + point.homothetyPerRise[i] * temperatures[0] + point.homothetyPerGradient[i] * temperatures[1];
    return {{out[0], out[1], out[2]}, {out[3], out[4], out[5]}};
}

Matrix33 covariantToVoigt(const Matrix22& c)
{
    Matrix33 t{};
    const std::size_t pairs[2][2] = {{0, 0}, {1, 1}};
    for (std::size_t row = 0; row < 2; ++row)
    {
        const std::size_t i = pairs[row][0];
        const std::size_t jj = pairs[row][1];
        t[row][0] = c[0][i] * c[0][jj];
        t[row][1] = c[1][i] * c[1][jj];
        t[row][2] = c[0][i] * c[1][jj] + c[1][i] * c[0][jj];
    }
    t[2][0] = 2.0 * c[0][0] * c[0][1];
    t[2][1] = 2.0 * c[1][0] * c[1][1];
    t[2][2] = 2.0 * (c[0][0] * c[1][1] + c[1][0] * c[0][1]);
    return t;
}

Voigt3 voigtToCovariant(const Matrix22& d, const Voigt3& v)
{
    const Matrix22 e{{{v[0], 0.5 * v[2]}, {0.5 * v[2], v[1]}}};
    const auto component = [&](std::size_t a, std::size_t b)
    {
        double sum = 0.0;
        for (std::size_t i = 0; i < 2; ++i)
        {
            double inner = 0.0;
            for (std::size_t j = 0; j < 2; ++j)
                inner += d[a][i] * d[b][j] * e[i][j];
            sum += inner;
        }
        return sum;
    };
    return {component(0, 0), component(1, 1), component(0, 1)};
}

Matrix33 contravariantToLocal(const Matrix22& d, double j)
{
    const double s = 1.0 / (j * j);
    Matrix33 t{};
    const std::size_t pairs[3][2] = {{0, 0}, {1, 1}, {0, 1}};
    for (std::size_t row = 0; row < 3; ++row)
    {
        const std::size_t i = pairs[row][0];
        const std::size_t jj = pairs[row][1];
        t[row][0] = d[0][i] * d[0][jj] * s;
        t[row][1] = d[1][i] * d[1][jj] * s;
        t[row][2] = (d[0][i] * d[1][jj] + d[1][i] * d[0][jj]) * s;
    }
    return t;
}

} // namespace oos::elements::mixedHybrid
