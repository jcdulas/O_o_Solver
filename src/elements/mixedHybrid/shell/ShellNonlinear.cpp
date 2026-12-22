#include "oos/elements/mixedHybrid/shell/ShellNonlinear.hpp"

#include "ShellElementDetail.hpp"
#include "oos/elements/mixedHybrid/core/DualScalar.hpp"
#include "oos/elements/mixedHybrid/core/JacobiEigen.hpp"
#include "oos/elements/mixedHybrid/geometry/ReferenceShapes.hpp"
#include "oos/elements/mixedHybrid/shell/ShellPointLaw.hpp"
#include "oos/elements/mixedHybrid/shell/ShellSection.hpp"

#include <algorithm>
#include <cmath>
#include <span>
#include <vector>

namespace oos::elements::mixedHybrid
{

using shelldetail::VOIGT_PAIRS;

namespace
{

// The variables of a surface point: φ_,1, φ_,2, φ_,11, φ_,22, φ_,12, three components each, then the covariant shear
// γ_1, γ_2 from POINT_SHEAR.
constexpr std::size_t POINT_VARIABLES = SHELL_POINT_VARIABLES;
constexpr std::size_t POINT_SHEAR = 15;
// The variables of an edge point: φ_,1, φ_,2, then γ_1, γ_2 from EDGE_SHEAR.
constexpr std::size_t EDGE_VARIABLES = SHELL_EDGE_VARIABLES;
constexpr std::size_t EDGE_SHEAR = 6;
// The order of the jets of a displacement function in the point variables: ∂ξ, ∂η, ∂ξξ, ∂ηη, ∂ξη.
constexpr std::size_t JET_OF_VARIABLE[5] = {1, 2, 3, 5, 4};

template <std::size_t N>
HessianVec3<N> constantVector(const SpaceVector& v)
{
    return {HessianScalar<N>::constant(v[0]), HessianScalar<N>::constant(v[1]), HessianScalar<N>::constant(v[2])};
}

// The values (φ_,1, φ_,2, φ_,11, φ_,22, φ_,12, γ_1, γ_2) at surface point q for the unknowns x.
std::array<double, POINT_VARIABLES> pointVariables(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                                   const NonlinearPreparation& pre, std::size_t q,
                                                   std::span<const double> x)
{
    const std::size_t n1 = re.h1Count;
    const std::size_t nc = re.hcurlCount;
    const PointGeometry& g = pre.geometries[q];
    std::array<double, POINT_VARIABLES> v{};
    for (std::size_t c = 0; c < 3; ++c)
    {
        v[c] = g.a[0][c];
        v[3 + c] = g.a[1][c];
        v[6 + c] = pre.secondDerivatives[q][0][c];
        v[9 + c] = pre.secondDerivatives[q][1][c];
        v[12 + c] = pre.secondDerivatives[q][2][c];
    }
    for (std::size_t i = 0; i < n1; ++i)
    {
        const ReferenceJet& j = def.volumeJets[q * n1 + i];
        for (std::size_t c = 0; c < 3; ++c)
        {
            const double u = x[3 * i + c];
            for (std::size_t d = 0; d < 5; ++d)
                v[3 * d + c] += u * j[JET_OF_VARIABLE[d]];
        }
    }
    for (std::size_t i = 0; i < nc; ++i)
    {
        const std::array<double, 6>& h = re.hcurl[q * nc + i];
        v[POINT_SHEAR] += x[3 * n1 + i] * h[0];
        v[POINT_SHEAR + 1] += x[3 * n1 + i] * h[1];
    }
    return v;
}

// The values (φ_,1, φ_,2, γ_1, γ_2) at point g of edge k for the unknowns x.
std::array<double, EDGE_VARIABLES> edgeVariables(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                                 const NonlinearEdgePoint& point, std::size_t k, std::size_t gi,
                                                 std::span<const double> x)
{
    const std::size_t n1 = re.h1Count;
    const std::size_t nc = re.hcurlCount;
    std::array<double, EDGE_VARIABLES> v{};
    for (std::size_t c = 0; c < 3; ++c)
    {
        v[c] = point.g.a[0][c];
        v[3 + c] = point.g.a[1][c];
    }
    for (std::size_t i = 0; i < n1; ++i)
    {
        const EdgeJet& j = def.edgeJets[k][gi * n1 + i];
        for (std::size_t c = 0; c < 3; ++c)
        {
            v[c] += x[3 * i + c] * j[1];
            v[3 + c] += x[3 * i + c] * j[2];
        }
    }
    for (std::size_t i = 0; i < nc; ++i)
    {
        const std::array<double, 2>& h = re.hcurlEdge[k][gi * nc + i];
        v[EDGE_SHEAR] += x[3 * n1 + i] * h[0];
        v[EDGE_SHEAR + 1] += x[3 * n1 + i] * h[1];
    }
    return v;
}

// The membrane functionals of the Green strain at the state of the points (phi1, edgePhi) and their derivatives with
// respect to the displacement unknowns.
struct GreenStrainFunctionals
{
    Vector values;
    Matrix derivatives;
};

GreenStrainFunctionals greenStrainFunctionals(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                              const NonlinearPreparation& pre, const std::vector<SurfaceFrame>& phi1,
                                              const std::vector<std::vector<SurfaceFrame>>& edgePhi, bool geometric,
                                              std::size_t unknownCount)
{
    const std::size_t n1 = re.h1Count;
    const auto edgeTangent = [&](std::size_t k, std::size_t gi)
    {
        const std::array<double, 2>& tv = pre.edges[k][gi].tv;
        const SurfaceFrame& f = edgePhi[k][gi];
        return add3(scl3(f[0], tv[0]), scl3(f[1], tv[1]));
    };
    const ReggeFunctionalTables tables =
        ReggeFunctionalTables::build(re, pre.geometries, def.mapReferenceConstants);
    GreenStrainFunctionals out;
    if (geometric)
    {
        out.values.assign(re.reggeCount, 0.0);
    }
    else
    {
        out.values = reggeFunctionals(
            re, tables,
            [&](std::size_t q) -> std::array<double, 3>
            {
                const SurfaceFrame& f = phi1[q];
                const SurfaceFrame& a = pre.geometries[q].a;
                const auto e = [&](std::size_t al, std::size_t be)
                { return 0.5 * (dot3(f[al], f[be]) - dot3(a[al], a[be])); };
                return {e(0, 0), e(1, 1), e(0, 1)};
            },
            [&](std::size_t k, std::size_t gi)
            {
                const SpaceVector ft = edgeTangent(k, gi);
                const SpaceVector& xt = pre.edges[k][gi].xt;
                return 0.5 * (dot3(ft, ft) - dot3(xt, xt));
            },
            def.mapReferenceConstants);
    }
    out.derivatives = Matrix(re.reggeCount, unknownCount);
    for (std::size_t i = 0; i < n1; ++i)
    {
        for (std::size_t c = 0; c < 3; ++c)
        {
            const Vector column = reggeFunctionals(
                re, tables,
                [&](std::size_t q) -> std::array<double, 3>
                {
                    const ReferenceJet& hj = def.volumeJets[q * n1 + i];
                    const SurfaceFrame& f = phi1[q];
                    return {f[0][c] * hj[1], f[1][c] * hj[2], 0.5 * (f[0][c] * hj[2] + f[1][c] * hj[1])};
                },
                [&](std::size_t k, std::size_t gi)
                {
                    const std::array<double, 2>& tv = pre.edges[k][gi].tv;
                    const EdgeJet& hj = def.edgeJets[k][gi * n1 + i];
                    return edgeTangent(k, gi)[c] * (hj[1] * tv[0] + hj[2] * tv[1]);
                },
                def.mapReferenceConstants);
            out.derivatives.setColumn(3 * i + c, column);
        }
    }
    return out;
}

// Σ_f w_f Q_f: the second variation of the membrane functionals of the Green strain weighted by w (n1 × n1, the same
// on each Cartesian component).
Matrix membraneSecondVariation(const ShellReferenceElement& re, const ShellElementDefinition& def,
                               const NonlinearPreparation& pre, const Vector& wf)
{
    const std::size_t n1 = re.h1Count;
    const std::size_t nv = re.cornerCount;
    Matrix ks(n1, n1);
    std::size_t f = 0;
    std::vector<double> dt(n1);
    for (std::size_t k = 0; k < nv; ++k)
    {
        for (std::size_t l = 0; l <= re.shearDegree; ++l)
        {
            const double wl = wf[f++];
            for (std::size_t gi = 0; gi < re.edgeParameters.size(); ++gi)
            {
                const std::array<double, 2>& tv = pre.edges[k][gi].tv;
                const double cf = wl * re.edgeWeights[gi] * shelldetail::edgeLegendre(l, re.edgeParameters[gi]);
                for (std::size_t i = 0; i < n1; ++i)
                {
                    const EdgeJet& hj = def.edgeJets[k][gi * n1 + i];
                    dt[i] = hj[1] * tv[0] + hj[2] * tv[1];
                }
                for (std::size_t i = 0; i < n1; ++i)
                    for (std::size_t j = 0; j < n1; ++j)
                        ks(i, j) += cf * dt[i] * dt[j];
            }
        }
    }
    const std::size_t nri = re.reggeInteriorMoments.size();
    for (std::size_t q = 0; q < re.points.size(); ++q)
    {
        const PointGeometry& g = pre.geometries[q];
        std::array<double, 3> wc{};
        for (std::size_t m = 0; m < nri; ++m)
            wc[re.reggeInteriorMoments[m].component] += wf[f + m] * re.weights[q] * re.reggeTest[q * nri + m];
        if (def.mapReferenceConstants)
        {
            for (std::size_t cc = 0; cc < 3; ++cc)
                wc[cc] += wf[f + nri + cc] * re.weights[q];
        }
        else
        {
            const Matrix33 tm = covariantToVoigt(g.cov());
            const Matrix33 tt = strainTransformation(g.phi);
            for (std::size_t cc = 0; cc < 3; ++cc)
            {
                const double s = wf[f + nri + cc] * re.weights[q] * g.j;
                for (std::size_t comp = 0; comp < 3; ++comp)
                {
                    const double tmc = tt[cc][0] * tm[0][comp] + tt[cc][1] * tm[1][comp] + tt[cc][2] * tm[2][comp];
                    wc[comp] += s * tmc;
                }
            }
        }
        for (std::size_t i = 0; i < n1; ++i)
        {
            const ReferenceJet& a = def.volumeJets[q * n1 + i];
            for (std::size_t j = 0; j < n1; ++j)
            {
                const ReferenceJet& b = def.volumeJets[q * n1 + j];
                ks(i, j) += wc[0] * a[1] * b[1] + wc[1] * a[2] * b[2] + wc[2] * 0.5 * (a[1] * b[2] + a[2] * b[1]);
            }
        }
    }
    return ks;
}

// The second variation h (variables²) of a measure weighted by w, on the unknowns: kgeo += w Vᵀ h V, V the variation
// of the variables along the unknowns. The displacement unknown (i, c) moves the variables 3 d + c < `shear` by the
// jets jet(i) (d over the `jetCount` jets), the shear unknown i moves the variables `shear` and `shear` + 1 by
// shearOf(i).
template <std::size_t N, typename JetOf, typename ShearOf>
void addMeasureSecondVariation(const std::array<std::array<double, N>, N>& h, double w, std::size_t n1,
                               std::size_t nc, std::size_t jetCount, std::size_t shear, const JetOf& jetOf,
                               const ShearOf& shearOf, Matrix& kgeo)
{
    // displacement × displacement: hj[a][cj] = Σ_e h[a][3e + cj] jet_j[e]
    for (std::size_t j = 0; j < n1; ++j)
    {
        const auto jj = jetOf(j);
        std::array<std::array<double, 3>, N> hj{};
        for (std::size_t a = 0; a < N; ++a)
            for (std::size_t cj = 0; cj < 3; ++cj)
                for (std::size_t e = 0; e < jetCount; ++e)
                    hj[a][cj] += h[a][3 * e + cj] * jj[e];
        for (std::size_t i = 0; i < n1; ++i)
        {
            const auto ji = jetOf(i);
            for (std::size_t ci = 0; ci < 3; ++ci)
            {
                for (std::size_t cj = 0; cj < 3; ++cj)
                {
                    double s = 0.0;
                    for (std::size_t d = 0; d < jetCount; ++d)
                        s += ji[d] * hj[3 * d + ci][cj];
                    kgeo(3 * i + ci, 3 * j + cj) += w * s;
                }
            }
        }
        // displacement × shear, both triangles (h is symmetric)
        for (std::size_t i = 0; i < nc; ++i)
        {
            const std::array<double, 2> si = shearOf(i);
            for (std::size_t cj = 0; cj < 3; ++cj)
            {
                const double s = w * (si[0] * hj[shear][cj] + si[1] * hj[shear + 1][cj]);
                kgeo(3 * n1 + i, 3 * j + cj) += s;
                kgeo(3 * j + cj, 3 * n1 + i) += s;
            }
        }
    }
    // shear × shear
    for (std::size_t i = 0; i < nc; ++i)
    {
        const std::array<double, 2> si = shearOf(i);
        const std::array<double, 2> hs{si[0] * h[shear][shear] + si[1] * h[shear + 1][shear],
                                       si[0] * h[shear][shear + 1] + si[1] * h[shear + 1][shear + 1]};
        for (std::size_t j = 0; j < nc; ++j)
        {
            const std::array<double, 2> sj = shearOf(j);
            kgeo(3 * n1 + i, 3 * n1 + j) += w * (hs[0] * sj[0] + hs[1] * sj[1]);
        }
    }
}

// ∫ m_loc · T · H(κ) dA: the second variation of the bending measures in the element weighted by its moments.
void addBendingSecondVariation(const ShellReferenceElement& re, const ShellElementDefinition& def,
                               const NonlinearPreparation& pre,
                               const std::vector<std::array<HessianScalar<POINT_VARIABLES>, 3>>& measures,
                               const Vector& m, Matrix& kgeo)
{
    const std::size_t n1 = re.h1Count;
    const std::size_t nc = re.hcurlCount;
    const std::size_t ns = re.momentCount;
    for (std::size_t q = 0; q < re.points.size(); ++q)
    {
        const PointGeometry& g = pre.geometries[q];
        const Matrix sv =
            momentsLocal(re, [&](std::size_t jj) { return re.moments[q * ns + jj]; }, g, def.mapReferenceConstants);
        const Voigt3 ml = shelldetail::times3(sv, m);
        const Voigt3 wcov = transposeTimes33(covariantToVoigt(g.cov()), ml);
        std::array<std::array<double, POINT_VARIABLES>, POINT_VARIABLES> hh{};
        for (std::size_t r = 0; r < 3; ++r)
            for (std::size_t a = 0; a < POINT_VARIABLES; ++a)
                for (std::size_t b = 0; b < POINT_VARIABLES; ++b)
                    hh[a][b] += wcov[r] * measures[q][r].hessian[a][b];
        const double w = re.weights[q] * g.j;
        const auto jetOf = [&](std::size_t i)
        {
            const ReferenceJet& t = def.volumeJets[q * n1 + i];
            std::array<double, 5> out{};
            for (std::size_t d = 0; d < 5; ++d)
                out[d] = t[JET_OF_VARIABLE[d]];
            return out;
        };
        const auto shearOf = [&](std::size_t i)
        {
            const std::array<double, 6>& h = re.hcurl[q * nc + i];
            return std::array<double, 2>{h[0], h[1]};
        };
        addMeasureSecondVariation(hh, w, n1, nc, 5, POINT_SHEAR, jetOf, shearOf, kgeo);
    }
}

// −∫ m_μμ H(angle) ds: the second variation of the kink angles weighted by the normal moments of the edges.
void addKinkSecondVariation(const ShellReferenceElement& re, const ShellElementDefinition& def,
                            const NonlinearPreparation& pre,
                            const std::vector<std::vector<HessianScalar<EDGE_VARIABLES>>>& angles, const Vector& m,
                            Matrix& kgeo)
{
    const std::size_t n1 = re.h1Count;
    const std::size_t nc = re.hcurlCount;
    const std::size_t ns = re.momentCount;
    for (std::size_t k = 0; k < re.cornerCount; ++k)
    {
        for (std::size_t gi = 0; gi < pre.edges[k].size(); ++gi)
        {
            const NonlinearEdgePoint& point = pre.edges[k][gi];
            double mmu = 0.0;
            for (std::size_t jj = 0; jj < ns; ++jj)
                mmu += point.normalMoments[jj] * m[jj];
            const double w = -re.edgeWeights[gi] * point.length * mmu;
            const auto jetOf = [&](std::size_t i)
            {
                const EdgeJet& t = def.edgeJets[k][gi * n1 + i];
                return std::array<double, 2>{t[1], t[2]};
            };
            const auto shearOf = [&](std::size_t i) { return re.hcurlEdge[k][gi * nc + i]; };
            addMeasureSecondVariation(angles[k][gi].hessian, w, n1, nc, 2, EDGE_SHEAR, jetOf, shearOf, kgeo);
        }
    }
}

Vector subtract(Vector a, const Vector& b)
{
    for (std::size_t i = 0; i < a.size(); ++i)
        a[i] -= b[i];
    return a;
}

Vector add(Vector a, const Vector& b)
{
    for (std::size_t i = 0; i < a.size(); ++i)
        a[i] += b[i];
    return a;
}

} // namespace

std::array<HessianScalar<SHELL_POINT_VARIABLES>, 3>
bendingMeasure(const std::array<double, SHELL_POINT_VARIABLES>& variables, const std::array<double, 3>& b)
{
    using H = HessianScalar<POINT_VARIABLES>;
    std::array<H, POINT_VARIABLES> x;
    for (std::size_t i = 0; i < POINT_VARIABLES; ++i)
        x[i] = H::variable(variables[i], i);
    const HessianVec3<POINT_VARIABLES> a1{x[0], x[1], x[2]};
    const HessianVec3<POINT_VARIABLES> a2{x[3], x[4], x[5]};
    const HessianVec3<POINT_VARIABLES> director = shellDirector(a1, a2, x[POINT_SHEAR], x[POINT_SHEAR + 1]);
    const auto d = [&](std::size_t o) { return HessianVec3<POINT_VARIABLES>{x[o], x[o + 1], x[o + 2]}; };
    return {H::constant(b[0]) - hessianDot(d(6), director), H::constant(b[1]) - hessianDot(d(9), director),
            H::constant(b[2]) - hessianDot(d(12), director)};
}

HessianScalar<SHELL_EDGE_VARIABLES> edgeAngle(const std::array<double, SHELL_EDGE_VARIABLES>& variables,
                                              const std::array<double, 2>& tv, const SpaceVector& t,
                                              const SpaceVector& nu)
{
    using H = HessianScalar<EDGE_VARIABLES>;
    using V = HessianVec3<EDGE_VARIABLES>;
    std::array<H, EDGE_VARIABLES> x;
    for (std::size_t i = 0; i < EDGE_VARIABLES; ++i)
        x[i] = H::variable(variables[i], i);
    const V a1{x[0], x[1], x[2]};
    const V a2{x[3], x[4], x[5]};
    const V director = shellDirector(a1, a2, x[EDGE_SHEAR], x[EDGE_SHEAR + 1]);
    V xt;
    for (std::size_t c = 0; c < 3; ++c)
        xt[c] = scale(a1[c], tv[0]) + scale(a2[c], tv[1]);
    const V tangent = hessianUnit(xt);
    const V tc = constantVector<EDGE_VARIABLES>(t);
    const V nc = constantVector<EDGE_VARIABLES>(nu);
    V s;
    for (std::size_t c = 0; c < 3; ++c)
        s[c] = tc[c] + tangent[c];
    // the reference normal carried by the minimal rotation from t to t̂
    const H f = hessianDot(s, nc) * reciprocal(H::constant(1.0) + hessianDot(tc, tangent));
    V rn;
    for (std::size_t c = 0; c < 3; ++c)
        rn[c] = nc[c] - s[c] * f;
    return atan2(hessianDot(hessianCross(rn, director), tangent), hessianDot(rn, director));
}

NonlinearPreparation prepareNonlinear(const ShellReferenceElement& re, const ShellElementDefinition& def)
{
    const std::size_t n1 = re.h1Count;
    const std::size_t ns = re.momentCount;
    const std::size_t nr = re.reggeCount;
    const std::size_t nv = re.cornerCount;
    const std::size_t nx = shellUnknownCount(re);
    const std::size_t nq = re.points.size();
    NonlinearPreparation pre;
    pre.geometries = shelldetail::volumeGeometries(re, def);
    for (std::size_t q = 0; q < nq; ++q)
    {
        std::array<SpaceVector, 3> d{};
        for (std::size_t i = 0; i < n1; ++i)
        {
            const ReferenceJet& h = def.volumeJets[q * n1 + i];
            for (std::size_t c = 0; c < 3; ++c)
            {
                d[0][c] += def.mapCoefficients[i][c] * h[3];
                d[1][c] += def.mapCoefficients[i][c] * h[5];
                d[2][c] += def.mapCoefficients[i][c] * h[4];
            }
        }
        const SpaceVector& nu = pre.geometries[q].nu;
        pre.referenceCurvature.push_back({dot3(d[0], nu), dot3(d[1], nu), dot3(d[2], nu)});
        pre.secondDerivatives.push_back(d);
    }
    pre.edges.resize(nv);
    for (std::size_t k = 0; k < nv; ++k)
    {
        const double sk = def.edgeSigns[k];
        for (std::size_t gi = 0; gi < re.edgeParameters.size(); ++gi)
        {
            const double tau = re.edgeParameters[gi];
            NonlinearEdgePoint point;
            point.tv = referenceEdgePointAndDirection(nv, k, tau).second;
            point.g = edgeGeometry(def, n1, k, gi);
            point.xt = add3(scl3(point.g.a[0], point.tv[0]), scl3(point.g.a[1], point.tv[1]));
            point.length = norm3(point.xt);
            point.tangent = scl3(point.xt, 1.0 / point.length);
            const SpaceVector mu = cross3(point.tangent, point.g.nu);
            point.normalMoments = shelldetail::normalMoments(re, k, gi, point.g, mu, def.mapReferenceConstants);
            point.canonicalParameter = sk > 0.0 ? tau : 1.0 - tau;
            point.weight = def.edgeWeights[k][gi];
            point.previousTangent = point.tangent;
            point.previousNormal = point.g.nu;
            pre.edges[k].push_back(std::move(point));
        }
    }
    pre.kr = Matrix(nr, nr);
    pre.cr = Matrix(ns, nr);
    pre.ks = Matrix(nx, nx);
    // a membrane-only section without offset has no transverse shear (ShellElement.hpp)
    const bool sheared = !def.kirchhoff && sectionCarriesMoments(def.section->section().parts, def.offset);
    for (std::size_t q = 0; q < nq; ++q)
    {
        const PointGeometry& g = pre.geometries[q];
        const double w = re.weights[q] * g.j;
        const SectionPoint sp = sectionAtGeometry(*def.section, def.offset, re.points[q][0], re.points[q][1], g);
        const SectionLaws laws = sectionLaws(sp);
        const Matrix rv =
            reggeLocal(re, [&](std::size_t m) { return re.regge[q * nr + m]; }, g, def.mapReferenceConstants);
        const Matrix sv =
            momentsLocal(re, [&](std::size_t jj) { return re.moments[q * ns + jj]; }, g, def.mapReferenceConstants);
        shelldetail::addCongruence(pre.kr, rv, laws.abar, w);
        shelldetail::addTransposeProduct33(pre.cr, sv, laws.dinvBt, rv, w);
        if (laws.coupled)
        {
            if (pre.kb.rows() == 0)
                pre.kb = Matrix(nr, nr);
            shelldetail::addCongruence(pre.kb, rv, laws.bDinvBt, w);
        }
        if (sheared)
        {
            const Matrix22 cv = g.cov();
            Matrix gl(2, nx);
            for (std::size_t i = 0; i < re.hcurlCount; ++i)
            {
                const std::array<double, 6>& h = re.hcurl[q * re.hcurlCount + i];
                for (std::size_t ii = 0; ii < 2; ++ii)
                    gl(ii, 3 * n1 + i) = cv[0][ii] * h[0] + cv[1][ii] * h[1];
            }
            shelldetail::addCongruence2(pre.ks, gl, laws.h, w);
        }
    }
    return pre;
}

namespace
{

// ∂_α β (α = ξ, η; 3 × unknowns each) at surface point q: β the change of the director of pointKinematics,
// −(ν · ∂_γ u) a^γ + g_λ a^λ (g the shear field), with ∂_α ν, ∂_α a^γ = −Γ^γ_αμ a^μ + b_α^γ ν (b_α^γ = b_αμ a^μγ,
// b_αμ = −a_α · ∂_μ ν) and the derivatives of the functions.
std::array<Matrix, 2> directorDerivatives(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                          std::size_t q, const PointGeometry& g, std::size_t unknownCount)
{
    const std::size_t n1 = re.h1Count;
    const std::size_t nc = re.hcurlCount;
    // b_αμ and the derivatives of the contravariant basis dac[α][γ] = ∂_α a^γ
    Matrix22 b{};
    for (std::size_t al = 0; al < 2; ++al)
        for (std::size_t mu = 0; mu < 2; ++mu)
            b[al][mu] = -0.5 * (dot3(g.a[al], g.dnu[mu]) + dot3(g.a[mu], g.dnu[al]));
    std::array<SurfaceFrame, 2> dac{};
    for (std::size_t al = 0; al < 2; ++al)
    {
        for (std::size_t ga = 0; ga < 2; ++ga)
        {
            double mixed = 0.0;
            for (std::size_t mu = 0; mu < 2; ++mu)
                mixed += b[al][mu] * dot3(g.ac[mu], g.ac[ga]);
            SpaceVector v = scl3(g.nu, mixed);
            for (std::size_t mu = 0; mu < 2; ++mu)
                v = add3(v, scl3(g.ac[mu], -g.christoffel[ga][al][mu]));
            dac[al][ga] = v;
        }
    }
    std::array<Matrix, 2> out{Matrix(3, unknownCount), Matrix(3, unknownCount)};
    for (std::size_t i = 0; i < n1; ++i)
    {
        const ReferenceJet& t = def.volumeJets[q * n1 + i];
        const double first[2] = {t[1], t[2]};
        const double second[2][2] = {{t[3], t[4]}, {t[4], t[5]}};
        for (std::size_t al = 0; al < 2; ++al)
        {
            for (std::size_t c = 0; c < 3; ++c)
            {
                SpaceVector v{};
                for (std::size_t ga = 0; ga < 2; ++ga)
                {
                    v = add3(v, scl3(g.ac[ga], -(g.dnu[al][c] * first[ga] + g.nu[c] * second[al][ga])));
                    v = add3(v, scl3(dac[al][ga], -g.nu[c] * first[ga]));
                }
                for (std::size_t r = 0; r < 3; ++r)
                    out[al](r, 3 * i + c) = v[r];
            }
        }
    }
    for (std::size_t i = 0; i < nc; ++i)
    {
        // g_ξ, g_η, ∂ξ g_ξ, ∂η g_ξ, ∂ξ g_η, ∂η g_η
        const std::array<double, 6>& h = re.hcurl[q * nc + i];
        for (std::size_t al = 0; al < 2; ++al)
        {
            SpaceVector v{};
            for (std::size_t la = 0; la < 2; ++la)
                v = add3(v, add3(scl3(g.ac[la], h[2 + 2 * la + al]), scl3(dac[al][la], h[la])));
            for (std::size_t r = 0; r < 3; ++r)
                out[al](r, 3 * n1 + i) = v[r];
        }
    }
    return out;
}

// The membrane force of the preload at a point as contravariant components N^αβ = c[α][I] N_IJ c[β][J].
Matrix22 contravariantForce(const PointGeometry& g, const Voigt3& n)
{
    const Matrix22 c = g.cov();
    const Matrix22 local{{{n[0], n[2]}, {n[2], n[1]}}};
    Matrix22 out{};
    for (std::size_t al = 0; al < 2; ++al)
        for (std::size_t be = 0; be < 2; ++be)
            for (std::size_t i = 0; i < 2; ++i)
                for (std::size_t j = 0; j < 2; ++j)
                    out[al][be] += c[al][i] * local[i][j] * c[be][j];
    return out;
}

// The tangential part T_IJ = e_J · ∂_{e_I} of the gradient of unknown k at a surface point, from the rows of that
// gradient (3 α + r: the component r of ∂_α), with ∂_{e_I} = Σ_α (e_I · a^α) ∂_α.
Matrix22 tangentialGradient(const PointGeometry& g, const Matrix& rows, std::size_t k)
{
    const Matrix22 c = g.cov();
    Matrix22 t{};
    for (std::size_t al = 0; al < 2; ++al)
    {
        const SpaceVector derivative{rows(3 * al, k), rows(3 * al + 1, k), rows(3 * al + 2, k)};
        for (std::size_t jj = 0; jj < 2; ++jj)
        {
            const double component = dot3(derivative, g.e[jj]);
            for (std::size_t i = 0; i < 2; ++i)
                t[i][jj] += c[al][i] * component;
        }
    }
    return t;
}

// The rotation about the normal of a tangential gradient: ω = ½ (T_12 − T_21).
double rotationOf(const Matrix22& t)
{
    return 0.5 * (t[0][1] - t[1][0]);
}

// The membrane strain of the middle surface of the material as the energy of the element holds it, at each surface
// point (3 × unknowns: the tensor components e11, e22, e12 in the local frame): e + z κ̃, e the Regge interpolation of
// the membrane strain and κ̃ = D⁻¹ m the curvature of the moment field m = S M_σ⁻¹ G x that the bending measure pairs
// with, G the pairing less the moment of the coupling C_R I (whose remainder keeps a stiffness of its own,
// ShellCouplingRemainder.hpp). With them the energy of a section A, B, D about the grid surface is
// ½ e · Ā e + ½ (Bᵀ e + D κ̃) · D⁻¹ (Bᵀ e + D κ̃) = ½ e · A e + e · B κ̃ + ½ κ̃ · D κ̃, the strain at the distance z
// from the grid surface being e + z κ̃.
std::vector<Matrix> measuredMiddleStrains(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                          const ShellElementMatrices& matrices, const NonlinearPreparation& pre,
                                          const MiddlePrestress& middle)
{
    const std::size_t ns = re.momentCount;
    const std::size_t nr = re.reggeCount;
    Matrix bendingPairing = matrices.pairing;
    if (matrices.remainderPairing.rows() != 0)
        bendingPairing -= matrices.remainderPairing;
    const Matrix momentCoefficients = matrices.complianceInverse * bendingPairing;
    std::vector<Matrix> out;
    out.reserve(re.points.size());
    for (std::size_t q = 0; q < re.points.size(); ++q)
    {
        const PointGeometry& g = pre.geometries[q];
        const SectionLaws laws =
            sectionLaws(sectionAtGeometry(*def.section, def.offset, re.points[q][0], re.points[q][1], g));
        const Matrix rv =
            reggeLocal(re, [&](std::size_t m) { return re.regge[q * nr + m]; }, g, def.mapReferenceConstants);
        const Matrix sv =
            momentsLocal(re, [&](std::size_t jj) { return re.moments[q * ns + jj]; }, g, def.mapReferenceConstants);
        const Matrix membrane = rv * matrices.reggeInterpolation;
        const Matrix moments = sv * momentCoefficients;
        const double z = middle.distances[q];
        Matrix strain(3, membrane.columns());
        for (std::size_t k = 0; k < membrane.columns(); ++k)
        {
            const Voigt3 curvature = times33(laws.dinv, {moments(0, k), moments(1, k), moments(2, k)});
            for (std::size_t r = 0; r < 3; ++r)
                strain(r, k) = membrane(r, k) + z * curvature[r];
            // the Voigt vectors hold 2 e12 and 2 κ12
            strain(2, k) *= 0.5;
        }
        out.push_back(std::move(strain));
    }
    return out;
}

// The rotation about the normal ω(ψ) − ω̄ (points × unknowns) of the field ψ of the element whose strain is nearest the
// strains d given at its points (3 × unknowns each, tensor components): ψ = Σ_iJ y_iJ φ_i e_J over the displacement
// functions φ_i of the element and its local axes e_J, held constant over the element (∇(φ_i e_J) = ∇φ_i ⊗ e_J),
// min ∫ |sym ∇ψ − d|² dA with |τ|² = τ11² + τ22² + 2 τ12², solved for the least norm (minimumNormInverse, after
// scaling its columns to unit length: the rigid motions of ψ have no strain); ω̄ the mean of ω(ψ) over the element.
// It is the rotation that the compatibility of a strain gives (∂_I ω follows from the derivatives of the strain, the
// relation of Saint-Venant and Cesàro), in least squares over the element.
Matrix compatibleRotation(const ShellReferenceElement& re, const ShellElementDefinition& def,
                          const NonlinearPreparation& pre, const std::vector<Matrix>& strains)
{
    const std::size_t n1 = re.h1Count;
    const std::size_t nq = re.points.size();
    const std::size_t nx = strains.front().columns();
    // ∂_{e_I} φ_i at each point
    std::vector<std::array<double, 2>> derivatives(nq * n1);
    for (std::size_t q = 0; q < nq; ++q)
    {
        const Matrix22 c = pre.geometries[q].cov();
        for (std::size_t i = 0; i < n1; ++i)
        {
            const ReferenceJet& t = def.volumeJets[q * n1 + i];
            for (std::size_t ii = 0; ii < 2; ++ii)
                derivatives[q * n1 + i][ii] = c[0][ii] * t[1] + c[1][ii] * t[2];
        }
    }
    // the rows √w (s11, s22, √2 s12) of the strain s of each function φ_i e_J (column 2 i + J) and of each strain d
    Matrix a(3 * nq, 2 * n1);
    Matrix b(3 * nq, nx);
    double area = 0.0;
    for (std::size_t q = 0; q < nq; ++q)
    {
        const double w = re.weights[q] * pre.geometries[q].j;
        area += w;
        const double rootW = std::sqrt(w);
        const double rootShear = std::sqrt(2.0 * w);
        for (std::size_t i = 0; i < n1; ++i)
        {
            const std::array<double, 2>& d = derivatives[q * n1 + i];
            // φ e_1: s11 = ∂_1 φ, s12 = ½ ∂_2 φ;  φ e_2: s22 = ∂_2 φ, s12 = ½ ∂_1 φ
            a(3 * q, 2 * i) = rootW * d[0];
            a(3 * q + 2, 2 * i) = rootShear * 0.5 * d[1];
            a(3 * q + 1, 2 * i + 1) = rootW * d[1];
            a(3 * q + 2, 2 * i + 1) = rootShear * 0.5 * d[0];
        }
        for (std::size_t k = 0; k < nx; ++k)
        {
            b(3 * q, k) = rootW * strains[q](0, k);
            b(3 * q + 1, k) = rootW * strains[q](1, k);
            b(3 * q + 2, k) = rootShear * strains[q](2, k);
        }
    }
    std::vector<double> scales(2 * n1, 0.0);
    for (std::size_t col = 0; col < 2 * n1; ++col)
    {
        double length = 0.0;
        for (std::size_t row = 0; row < 3 * nq; ++row)
            length += a(row, col) * a(row, col);
        scales[col] = length > 0.0 ? 1.0 / std::sqrt(length) : 0.0;
        for (std::size_t row = 0; row < 3 * nq; ++row)
            a(row, col) *= scales[col];
    }
    Matrix y = minimumNormInverse(a) * b;
    for (std::size_t col = 0; col < 2 * n1; ++col)
        for (std::size_t k = 0; k < nx; ++k)
            y(col, k) *= scales[col];
    // ω(ψ) = ½ (∂_1 ψ_2 − ∂_2 ψ_1) at each point, less its mean
    Matrix out(nq, nx);
    Vector mean(nx, 0.0);
    for (std::size_t q = 0; q < nq; ++q)
    {
        const double w = re.weights[q] * pre.geometries[q].j;
        for (std::size_t k = 0; k < nx; ++k)
        {
            double rotation = 0.0;
            for (std::size_t i = 0; i < n1; ++i)
            {
                const std::array<double, 2>& d = derivatives[q * n1 + i];
                rotation += 0.5 * (y(2 * i + 1, k) * d[0] - y(2 * i, k) * d[1]);
            }
            out(q, k) = rotation;
            mean[k] += w * rotation;
        }
    }
    for (std::size_t q = 0; q < nq; ++q)
        for (std::size_t k = 0; k < nx; ++k)
            out(q, k) -= mean[k] / area;
    return out;
}

// ∫ N^αβ (∂_α u_m · ∂_β u_m − ∂_α u · ∂_β u) dA, u_m the displacement of the middle surface of the material: the
// membrane term of the middle surface less that of the grid surface (the Regge term of evaluateNonlinear). At each
// point, with the rows (α, component) of the gradients ∂_α u (G) and ∂_α u_m (G_m) of every unknown, and Ñ = N^αβ on
// each component: G_mᵀ Ñ G_m − Gᵀ Ñ G.
//
// The middle surface u + z β of the element is not continuous (β · μ jumps across the edges by the kinks, which the
// moments read), and its gradient is not the strain that the energy of the element holds, e + z κ̃
// (measuredMiddleStrains): e is the Regge interpolation of the strain of u and κ̃ the curvature of the moments, kinks
// included. Formed point by point from u + z β, this term met strains and rotations of the middle surface that cost
// the element nothing, and the surface of the grid points buckled in its plane, from an offset of one thickness on a
// section soft across the load (spec section 9). The gradient of the middle surface is then the one the element
// measures:
// - the symmetric part of its tangential gradient T_IJ = e_J · ∂_{e_I} u_m is the strain e + z κ̃;
// - its rotation about the normal is ω(u) + ω_c + ω̄: ω(u) that of the grid surface, ω_c the rotation compatible with
//   the strain that e + z κ̃ adds to that of u (compatibleRotation, of mean zero), and ω̄ the mean rotation of u + z β
//   less that of u over the element (the mean rotation of a field is its circulation along the edges over twice the
//   area, and neighbours share the tangential traces of u and β);
// - its normal part ν · ∂_α u_m is that of u + z β.
// Where the middle surface does not stretch (e + z κ̃ = 0) its rotation is thus the constant rotation of the element.
// As z vanishes the term tends to the difference between the strain of u and its Regge interpolation, which is zero
// where that interpolation holds the strain of u; a material within MATERIAL_OFF_SURFACE_RATIO of the thickness from
// the grid surface is on it (elementGeometricStiffness), so that the round-off of the plies of a centred laminate
// does not bring that difference in.
void addMiddleMembraneTerm(const ShellReferenceElement& re, const ShellElementDefinition& def,
                           const ShellElementMatrices& matrices, const NonlinearPreparation& pre,
                           const MiddlePrestress& middle, Matrix& kgeo)
{
    const std::size_t n1 = re.h1Count;
    const std::size_t nx = kgeo.rows();
    const std::size_t nq = re.points.size();
    if (std::all_of(middle.distances.begin(), middle.distances.end(), [](double z) { return z == 0.0; }))
        return;
    // the gradients G of u and G_m of u + z β at every point (rows 3 α + r: the component r of ∂_α)
    std::vector<Matrix> gradients;
    std::vector<Matrix> middleGradients;
    gradients.reserve(nq);
    middleGradients.reserve(nq);
    for (std::size_t q = 0; q < nq; ++q)
    {
        const std::array<Matrix, 2> db = directorDerivatives(re, def, q, pre.geometries[q], nx);
        Matrix gradient(6, nx);
        for (std::size_t i = 0; i < n1; ++i)
        {
            const ReferenceJet& t = def.volumeJets[q * n1 + i];
            for (std::size_t al = 0; al < 2; ++al)
                for (std::size_t c = 0; c < 3; ++c)
                    gradient(3 * al + c, 3 * i + c) = t[1 + al];
        }
        Matrix middleGradient = gradient;
        for (std::size_t al = 0; al < 2; ++al)
            for (std::size_t r = 0; r < 3; ++r)
                for (std::size_t k = 0; k < nx; ++k)
                    middleGradient(3 * al + r, k) += middle.distances[q] * db[al](r, k);
        gradients.push_back(std::move(gradient));
        middleGradients.push_back(std::move(middleGradient));
    }
    // the measured strain, what it adds to the strain of u, and the mean rotation of u + z β less that of u
    const std::vector<Matrix> measured = measuredMiddleStrains(re, def, matrices, pre, middle);
    std::vector<Matrix> added(nq, Matrix(3, nx));
    Vector meanRotation(nx, 0.0);
    double area = 0.0;
    for (std::size_t q = 0; q < nq; ++q)
    {
        const PointGeometry& g = pre.geometries[q];
        const double w = re.weights[q] * g.j;
        area += w;
        for (std::size_t k = 0; k < nx; ++k)
        {
            const Matrix22 t = tangentialGradient(g, gradients[q], k);
            added[q](0, k) = measured[q](0, k) - t[0][0];
            added[q](1, k) = measured[q](1, k) - t[1][1];
            added[q](2, k) = measured[q](2, k) - 0.5 * (t[0][1] + t[1][0]);
            meanRotation[k] += w * (rotationOf(tangentialGradient(g, middleGradients[q], k)) - rotationOf(t));
        }
    }
    for (std::size_t k = 0; k < nx; ++k)
        meanRotation[k] /= area;
    const Matrix compatible = compatibleRotation(re, def, pre, added);

    for (std::size_t q = 0; q < nq; ++q)
    {
        const PointGeometry& g = pre.geometries[q];
        const Matrix22 d = g.con();
        // the gradient of the middle surface as the element measures it
        Matrix measuredGradient(6, nx);
        for (std::size_t k = 0; k < nx; ++k)
        {
            const double rotation =
                rotationOf(tangentialGradient(g, gradients[q], k)) + compatible(q, k) + meanRotation[k];
            const Matrix& e = measured[q];
            const Matrix22 t{{{e(0, k), e(2, k) + rotation}, {e(2, k) - rotation, e(1, k)}}};
            for (std::size_t al = 0; al < 2; ++al)
            {
                // ∂_α = Σ_IJ (e_I · a_α) T_IJ e_J + (ν · ∂_α) ν
                double normal = 0.0;
                for (std::size_t r = 0; r < 3; ++r)
                    normal += middleGradients[q](3 * al + r, k) * g.nu[r];
                SpaceVector v = scl3(g.nu, normal);
                for (std::size_t i = 0; i < 2; ++i)
                    for (std::size_t jj = 0; jj < 2; ++jj)
                        v = add3(v, scl3(g.e[jj], d[al][i] * t[i][jj]));
                for (std::size_t r = 0; r < 3; ++r)
                    measuredGradient(3 * al + r, k) = v[r];
            }
        }
        const Matrix22 n = contravariantForce(g, middle.forces[q]);
        Matrix force(6, 6);
        for (std::size_t al = 0; al < 2; ++al)
            for (std::size_t be = 0; be < 2; ++be)
                for (std::size_t r = 0; r < 3; ++r)
                    force(3 * al + r, 3 * be + r) = n[al][be];
        const double w = re.weights[q] * g.j;
        Matrix term = transposeTimes(measuredGradient, force * measuredGradient);
        term -= transposeTimes(gradients[q], force * gradients[q]);
        term *= w;
        kgeo += term;
    }
}

// ∫ Sᵀ D⁻¹ z N dA on the moment functions: M_σ⁻¹ of it is the moment field nearest z N in the compliance.
Vector middleMomentTerm(const ShellReferenceElement& re, const ShellElementDefinition& def,
                        const NonlinearPreparation& pre, const MiddlePrestress& middle)
{
    const std::size_t ns = re.momentCount;
    Vector out(ns, 0.0);
    for (std::size_t q = 0; q < re.points.size(); ++q)
    {
        const double z = middle.distances[q];
        if (z == 0.0)
            continue;
        const PointGeometry& g = pre.geometries[q];
        const SectionLaws laws =
            sectionLaws(sectionAtGeometry(*def.section, def.offset, re.points[q][0], re.points[q][1], g));
        const Voigt3 zn{z * middle.forces[q][0], z * middle.forces[q][1], z * middle.forces[q][2]};
        const Voigt3 curvature = times33(laws.dinv, zn);
        const Matrix sv =
            momentsLocal(re, [&](std::size_t jj) { return re.moments[q * ns + jj]; }, g, def.mapReferenceConstants);
        const double w = re.weights[q] * g.j;
        for (std::size_t j = 0; j < ns; ++j)
            out[j] += w * (sv(0, j) * curvature[0] + sv(1, j) * curvature[1] + sv(2, j) * curvature[2]);
    }
    return out;
}

// D_R = K_b − C_Rᵀ M_σ⁻¹ C_R (reggeCount²): the remainder of the coupling (ShellCouplingRemainder.hpp) on the Regge
// coefficients c of a membrane strain without free part, ½ c · D_R c its energy and D_R c its work on the membrane
// basis. Empty on an element whose section is not coupled.
Matrix remainderDeficit(const ShellElementMatrices& matrices, const NonlinearPreparation& pre)
{
    if (matrices.remainderPairing.rows() == 0)
        return {};
    return pre.kb - transposeTimes(pre.cr, matrices.complianceInverse * pre.cr);
}

// ∫ Rᵀ B D⁻¹ r dA on the membrane basis: the work of the membrane forces of the remainder moments r of the coupling.
Vector remainderMembraneWork(const ShellReferenceElement& re, const ShellElementDefinition& def,
                             const NonlinearPreparation& pre, std::span<const Voigt3> remainder)
{
    const std::size_t nr = re.reggeCount;
    Vector out(nr, 0.0);
    for (std::size_t q = 0; q < re.points.size(); ++q)
    {
        const Voigt3& r = remainder[q];
        if (r[0] == 0.0 && r[1] == 0.0 && r[2] == 0.0)
            continue;
        const PointGeometry& g = pre.geometries[q];
        const SectionLaws laws =
            sectionLaws(sectionAtGeometry(*def.section, def.offset, re.points[q][0], re.points[q][1], g));
        const Voigt3 n = times33(laws.b, times33(laws.dinv, r));
        const Matrix rv =
            reggeLocal(re, [&](std::size_t m) { return re.regge[q * nr + m]; }, g, def.mapReferenceConstants);
        const double w = re.weights[q] * g.j;
        for (std::size_t m = 0; m < nr; ++m)
            out[m] += w * (rv(0, m) * n[0] + rv(1, m) * n[1] + rv(2, m) * n[2]);
    }
    return out;
}

} // namespace

NonlinearEvaluation evaluateNonlinear(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                      const ShellElementMatrices& matrices, const NonlinearPreparation& pre,
                                      std::span<const double> x, const Vector* momentTerm, const Vector* membraneTerm,
                                      bool geometric, const MiddlePrestress* middle, std::span<const Voigt3> remainder)
{
    const std::size_t n1 = re.h1Count;
    const std::size_t nc = re.hcurlCount;
    const std::size_t ns = re.momentCount;
    const std::size_t nr = re.reggeCount;
    const std::size_t nv = re.cornerCount;
    const std::size_t nx = shellUnknownCount(re);
    const std::size_t nq = re.points.size();
    // the state at which the measures are differentiated
    const Vector zero(nx, 0.0);
    const std::span<const double> xs = geometric ? std::span<const double>(zero) : x;

    // ---- bending: g, its derivative, the Hessians of the measures
    Vector gv(ns, 0.0);
    Matrix gd(ns, nx);
    std::vector<std::array<HessianScalar<POINT_VARIABLES>, 3>> volumeMeasures;
    volumeMeasures.reserve(nq);
    std::vector<SurfaceFrame> phi1;
    phi1.reserve(nq);
    for (std::size_t q = 0; q < nq; ++q)
    {
        const PointGeometry& g = pre.geometries[q];
        const std::array<double, POINT_VARIABLES> v = pointVariables(re, def, pre, q, xs);
        phi1.push_back({SpaceVector{v[0], v[1], v[2]}, SpaceVector{v[3], v[4], v[5]}});
        const std::array<HessianScalar<POINT_VARIABLES>, 3> kb = bendingMeasure(v, pre.referenceCurvature[q]);
        // the derivatives of the shear, sym ∂γ (linear in the shear unknowns; the Christoffel part of its covariant
        // derivative, −Γ^λ_αβ γ_λ, is the first variation of the measure through the director)
        Voigt3 kg{};
        std::vector<Voigt3> kgd(nc);
        for (std::size_t i = 0; i < nc; ++i)
        {
            const std::array<double, 6>& hc = re.hcurl[q * nc + i];
            const Matrix22 dg{{{hc[2], hc[3]}, {hc[4], hc[5]}}};
            for (std::size_t r = 0; r < 3; ++r)
            {
                const std::size_t al = VOIGT_PAIRS[r][0];
                const std::size_t be = VOIGT_PAIRS[r][1];
                const double value = 0.5 * (dg[al][be] + dg[be][al]);
                kgd[i][r] = value + kb[r].gradient[POINT_SHEAR] * hc[0] + kb[r].gradient[POINT_SHEAR + 1] * hc[1];
                kg[r] += value * x[3 * n1 + i];
            }
        }
        const Matrix33 tm = covariantToVoigt(g.cov());
        const Matrix sv =
            momentsLocal(re, [&](std::size_t jj) { return re.moments[q * ns + jj]; }, g, def.mapReferenceConstants);
        const double w = re.weights[q] * g.j;
        if (!geometric)
        {
            const Voigt3 kl = times33(tm, {kb[0].value + kg[0], kb[1].value + kg[1], kb[2].value + kg[2]});
            for (std::size_t j = 0; j < ns; ++j)
                gv[j] += (sv(0, j) * kl[0] + sv(1, j) * kl[1] + sv(2, j) * kl[2]) * w;
        }
        // the derivative of the local curvature with respect to the unknowns
        Matrix kd(3, nx);
        for (std::size_t i = 0; i < n1; ++i)
        {
            const ReferenceJet& j = def.volumeJets[q * n1 + i];
            for (std::size_t c = 0; c < 3; ++c)
            {
                Voigt3 column{};
                for (std::size_t r = 0; r < 3; ++r)
                    for (std::size_t d = 0; d < 5; ++d)
                        column[r] += kb[r].gradient[3 * d + c] * j[JET_OF_VARIABLE[d]];
                const Voigt3 lc = times33(tm, column);
                for (std::size_t r = 0; r < 3; ++r)
                    kd(r, 3 * i + c) = lc[r];
            }
        }
        for (std::size_t i = 0; i < nc; ++i)
        {
            const Voigt3 lc = times33(tm, kgd[i]);
            for (std::size_t r = 0; r < 3; ++r)
                kd(r, 3 * n1 + i) = lc[r];
        }
        shelldetail::addTransposeProduct(gd, sv, kd, w);
        volumeMeasures.push_back(kb);
    }

    // ---- the kinks: the angle of each side about the edge, γ · μ and the hybrid unknown
    std::vector<std::vector<HessianScalar<EDGE_VARIABLES>>> edgeAngles(nv);
    std::vector<std::vector<SurfaceFrame>> edgePhi(nv);
    for (std::size_t k = 0; k < nv; ++k)
    {
        const double sk = def.edgeSigns[k];
        for (std::size_t gi = 0; gi < pre.edges[k].size(); ++gi)
        {
            const NonlinearEdgePoint& point = pre.edges[k][gi];
            const std::array<double, EDGE_VARIABLES> v = edgeVariables(re, def, point, k, gi, xs);
            edgePhi[k].push_back({SpaceVector{v[0], v[1], v[2]}, SpaceVector{v[3], v[4], v[5]}});
            HessianScalar<EDGE_VARIABLES> angle =
                geometric ? edgeAngle(v, point.tv, point.tangent, point.g.nu)
                          : edgeAngle(v, point.tv, point.previousTangent, point.previousNormal);
            if (!geometric)
                angle.value += point.previousAngle;
            // the shear through the director (its first variation γ · μ) and the hybrid unknown a_T (linear)
            Vector column(nx, 0.0);
            for (std::size_t i = 0; i < nc; ++i)
            {
                const std::array<double, 2>& hc = re.hcurlEdge[k][gi * nc + i];
                column[3 * n1 + i] += angle.gradient[EDGE_SHEAR] * hc[0] + angle.gradient[EDGE_SHEAR + 1] * hc[1];
            }
            double aT = 0.0;
            for (std::size_t l = 0; l < re.rotationCount(k); ++l)
            {
                const std::size_t index = shellRotationUnknown(re, k, l);
                const double value = -sk * shelldetail::edgeLegendre(l, point.canonicalParameter) /
                                     (point.length * point.weight * point.weight);
                column[index] += value;
                aT -= value * x[index];
            }
            for (std::size_t i = 0; i < n1; ++i)
            {
                const EdgeJet& j = def.edgeJets[k][gi * n1 + i];
                for (std::size_t c = 0; c < 3; ++c)
                    column[3 * i + c] += angle.gradient[c] * j[1] + angle.gradient[3 + c] * j[2];
            }
            const double bv = angle.value - aT;
            const double w = re.edgeWeights[gi] * point.length;
            for (std::size_t jj = 0; jj < ns; ++jj)
            {
                const double f = -w * point.normalMoments[jj];
                if (!geometric)
                    gv[jj] += f * bv;
                std::span<double> row = gd.rowSpan(jj);
                for (std::size_t i = 0; i < nx; ++i)
                    if (column[i] != 0.0)
                        row[i] += f * column[i];
            }
            edgeAngles[k].push_back(angle);
        }
    }

    // ---- membrane: the membrane functionals of the Green strain and their derivatives
    const GreenStrainFunctionals green = greenStrainFunctionals(re, def, pre, phi1, edgePhi, geometric, nx);

    // ---- the stresses
    const Vector fr0 = membraneTerm ? *membraneTerm : Vector(nr, 0.0);
    Vector c;
    Matrix jm;
    if (geometric)
    {
        c = matrices.reggeInterpolation * x;
        jm = matrices.reggeInterpolation;
    }
    else
    {
        c = matrices.reggeFunctionalInverse * green.values;
        jm = matrices.reggeFunctionalInverse * green.derivatives;
    }
    Vector gt = geometric ? matrices.pairing * x : add(gv, pre.cr * c);
    if (momentTerm)
        gt = subtract(std::move(gt), *momentTerm);
    const Vector m = matrices.complianceInverse * gt;
    const Vector nmem = subtract(pre.kr * c, fr0);
    // the remainder of the coupling: the moments given of the preload, or those of the state c (without free strains)
    const Matrix deficit = remainderDeficit(matrices, pre);
    Vector forceWork = add(nmem, transposeTimes(pre.cr, m));
    if (!remainder.empty())
        forceWork = add(std::move(forceWork), remainderMembraneWork(re, def, pre, remainder));
    else if (deficit.rows() != 0)
        forceWork = add(std::move(forceWork), deficit * c);
    const Vector wf = re.rawMembraneWeights(transposeTimes(matrices.reggeFunctionalInverse, forceWork));

    // ---- the second variations weighted by the stresses
    Matrix kgeo(nx, nx);
    const Matrix ks1 = membraneSecondVariation(re, def, pre, wf);
    for (std::size_t i = 0; i < n1; ++i)
        for (std::size_t j = 0; j < n1; ++j)
            for (std::size_t cc = 0; cc < 3; ++cc)
                kgeo(3 * i + cc, 3 * j + cc) += ks1(i, j);
    // on the middle surface of the material: its membrane term and the moments about it
    Vector bendingMoments = m;
    if (geometric && middle != nullptr)
    {
        addMiddleMembraneTerm(re, def, matrices, pre, *middle, kgeo);
        bendingMoments = subtract(std::move(bendingMoments),
                                  matrices.complianceInverse * middleMomentTerm(re, def, pre, *middle));
    }
    addBendingSecondVariation(re, def, pre, volumeMeasures, bendingMoments, kgeo);
    addKinkSecondVariation(re, def, pre, edgeAngles, bendingMoments, kgeo);
    shelldetail::symmetrise(kgeo);

    NonlinearEvaluation out;
    if (geometric)
    {
        out.forces.assign(nx, 0.0);
        out.tangent = std::move(kgeo);
        return out;
    }
    const Matrix gtd = gd + pre.cr * jm;
    const Vector ksx = pre.ks * x;
    out.energy = 0.5 * dot(c, pre.kr * c) - dot(c, fr0) + 0.5 * dot(gt, m) + 0.5 * dot(x, ksx);
    out.forces = add(add(transposeTimes(jm, nmem), transposeTimes(gtd, m)), ksx);
    Matrix tangent = transposeTimes(jm, pre.kr * jm);
    tangent += transposeTimes(gtd, matrices.complianceInverse * gtd);
    tangent += pre.ks;
    tangent += kgeo;
    if (deficit.rows() != 0)
    {
        // E_r = ½ c · D_R c: its forces J_mᵀ D_R c and the rest of its tangent J_mᵀ D_R J_m
        const Vector work = deficit * c;
        out.energy += 0.5 * dot(c, work);
        out.forces = add(std::move(out.forces), transposeTimes(jm, work));
        tangent += transposeTimes(jm, deficit * jm);
    }
    shelldetail::symmetrise(tangent);
    out.tangent = std::move(tangent);
    return out;
}

namespace
{

// The variation of the point variables (φ_,1, φ_,2, φ_,11, φ_,22, φ_,12, γ_1, γ_2) at surface point q along the
// unknowns `phi`.
std::array<double, POINT_VARIABLES> pointVariation(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                                   std::size_t q, std::span<const double> phi)
{
    const std::size_t n1 = re.h1Count;
    const std::size_t nc = re.hcurlCount;
    std::array<double, POINT_VARIABLES> v{};
    for (std::size_t i = 0; i < n1; ++i)
    {
        const ReferenceJet& j = def.volumeJets[q * n1 + i];
        for (std::size_t c = 0; c < 3; ++c)
            for (std::size_t d = 0; d < 5; ++d)
                v[3 * d + c] += phi[3 * i + c] * j[JET_OF_VARIABLE[d]];
    }
    for (std::size_t i = 0; i < nc; ++i)
    {
        const std::array<double, 6>& h = re.hcurl[q * nc + i];
        v[POINT_SHEAR] += phi[3 * n1 + i] * h[0];
        v[POINT_SHEAR + 1] += phi[3 * n1 + i] * h[1];
    }
    return v;
}

// The variation of the edge variables (φ_,1, φ_,2, γ_1, γ_2) at point gi of edge k along the unknowns `phi`.
std::array<double, EDGE_VARIABLES> edgeVariation(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                                 std::size_t k, std::size_t gi, std::span<const double> phi)
{
    const std::size_t n1 = re.h1Count;
    const std::size_t nc = re.hcurlCount;
    std::array<double, EDGE_VARIABLES> v{};
    for (std::size_t i = 0; i < n1; ++i)
    {
        const EdgeJet& j = def.edgeJets[k][gi * n1 + i];
        for (std::size_t c = 0; c < 3; ++c)
        {
            v[c] += phi[3 * i + c] * j[1];
            v[3 + c] += phi[3 * i + c] * j[2];
        }
    }
    for (std::size_t i = 0; i < nc; ++i)
    {
        const std::array<double, 2>& h = re.hcurlEdge[k][gi * nc + i];
        v[EDGE_SHEAR] += phi[3 * n1 + i] * h[0];
        v[EDGE_SHEAR + 1] += phi[3 * n1 + i] * h[1];
    }
    return v;
}

// vᵀ·H·v.
template <std::size_t N>
double quadraticForm(const std::array<std::array<double, N>, N>& h, const std::array<double, N>& v)
{
    double sum = 0.0;
    for (std::size_t a = 0; a < N; ++a)
        for (std::size_t b = 0; b < N; ++b)
            sum += v[a] * h[a][b] * v[b];
    return sum;
}

// a_f = φᵀ·(Q_f ⊗ I₃)·φ for each membrane functional f, Q_f the matrix membraneSecondVariation weighs by w_f: the
// same sums, each product of two functions replaced by the product of the variations of φ along them.
Vector membraneSecondVariationProducts(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                       const NonlinearPreparation& pre, std::span<const double> phi)
{
    const std::size_t n1 = re.h1Count;
    const std::size_t nv = re.cornerCount;
    Vector products(nv * (re.shearDegree + 1) + re.reggeInteriorMoments.size() + 3, 0.0); // the raw functionals
    std::size_t f = 0;
    for (std::size_t k = 0; k < nv; ++k)
    {
        for (std::size_t l = 0; l <= re.shearDegree; ++l)
        {
            double sum = 0.0;
            for (std::size_t gi = 0; gi < re.edgeParameters.size(); ++gi)
            {
                const std::array<double, 2>& tv = pre.edges[k][gi].tv;
                // Σ_i (∂_τ N_i) φ_i: the derivative of φ along the edge.
                SpaceVector tangential{};
                for (std::size_t i = 0; i < n1; ++i)
                {
                    const EdgeJet& hj = def.edgeJets[k][gi * n1 + i];
                    const double dt = hj[1] * tv[0] + hj[2] * tv[1];
                    for (std::size_t c = 0; c < 3; ++c)
                        tangential[c] += dt * phi[3 * i + c];
                }
                sum += re.edgeWeights[gi] * shelldetail::edgeLegendre(l, re.edgeParameters[gi]) *
                       dot3(tangential, tangential);
            }
            products[f++] = sum;
        }
    }
    const std::size_t nri = re.reggeInteriorMoments.size();
    for (std::size_t q = 0; q < re.points.size(); ++q)
    {
        const PointGeometry& g = pre.geometries[q];
        const std::array<double, POINT_VARIABLES> v = pointVariation(re, def, q, phi);
        const SpaceVector d1{v[0], v[1], v[2]};
        const SpaceVector d2{v[3], v[4], v[5]};
        // The factors of wc[0], wc[1], wc[2] in membraneSecondVariation.
        const std::array<double, 3> pc{dot3(d1, d1), dot3(d2, d2), dot3(d1, d2)};
        for (std::size_t m = 0; m < nri; ++m)
            products[f + m] += re.weights[q] * re.reggeTest[q * nri + m] * pc[re.reggeInteriorMoments[m].component];
        if (def.mapReferenceConstants)
        {
            for (std::size_t cc = 0; cc < 3; ++cc)
                products[f + nri + cc] += re.weights[q] * pc[cc];
        }
        else
        {
            const Matrix33 tm = covariantToVoigt(g.cov());
            const Matrix33 tt = strainTransformation(g.phi);
            for (std::size_t cc = 0; cc < 3; ++cc)
            {
                double s = 0.0;
                for (std::size_t comp = 0; comp < 3; ++comp)
                    s += (tt[cc][0] * tm[0][comp] + tt[cc][1] * tm[1][comp] + tt[cc][2] * tm[2][comp]) * pc[comp];
                products[f + nri + cc] += re.weights[q] * g.j * s;
            }
        }
    }
    return products;
}

// b_j = φᵀ·(∂K/∂m_j)·φ for each moment function j: the bending (addBendingSecondVariation) and kink
// (addKinkSecondVariation) second variations of a unit moment j, contracted with φ.
Vector momentSecondVariationProducts(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                     const NonlinearPreparation& pre, std::span<const double> phi)
{
    const std::size_t ns = re.momentCount;
    const Vector zero(shellUnknownCount(re), 0.0);
    Vector products(ns, 0.0);
    for (std::size_t q = 0; q < re.points.size(); ++q)
    {
        const PointGeometry& g = pre.geometries[q];
        const std::array<HessianScalar<POINT_VARIABLES>, 3> kb =
            bendingMeasure(pointVariables(re, def, pre, q, zero), pre.referenceCurvature[q]);
        const std::array<double, POINT_VARIABLES> v = pointVariation(re, def, q, phi);
        const Voigt3 h{quadraticForm(kb[0].hessian, v), quadraticForm(kb[1].hessian, v),
                       quadraticForm(kb[2].hessian, v)};
        // Σ_r wcov_r h_r with wcov = tmᵀ·(sv·m): the weight of m_j is Σ_s sv(s, j) (tm·h)_s.
        const Voigt3 th = times33(covariantToVoigt(g.cov()), h);
        const Matrix sv =
            momentsLocal(re, [&](std::size_t jj) { return re.moments[q * ns + jj]; }, g, def.mapReferenceConstants);
        const double w = re.weights[q] * g.j;
        for (std::size_t j = 0; j < ns; ++j)
            products[j] += w * (sv(0, j) * th[0] + sv(1, j) * th[1] + sv(2, j) * th[2]);
    }
    for (std::size_t k = 0; k < re.cornerCount; ++k)
    {
        for (std::size_t gi = 0; gi < pre.edges[k].size(); ++gi)
        {
            const NonlinearEdgePoint& point = pre.edges[k][gi];
            const HessianScalar<EDGE_VARIABLES> angle =
                edgeAngle(edgeVariables(re, def, point, k, gi, zero), point.tv, point.tangent, point.g.nu);
            const double h = quadraticForm(angle.hessian, edgeVariation(re, def, k, gi, phi));
            const double w = -re.edgeWeights[gi] * point.length * h;
            for (std::size_t j = 0; j < ns; ++j)
                products[j] += w * point.normalMoments[j];
        }
    }
    return products;
}

} // namespace

Vector geometricStiffnessGradient(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                  const ShellElementMatrices& matrices, const NonlinearPreparation& pre,
                                  std::span<const double> phi)
{
    // In evaluateNonlinear with `geometric`: K(x) = Σ_f w_f (Q_f ⊗ I₃) + Σ_j m_j B_j, with c = R x, m = C⁻¹ P x and
    // w = F⁻ᵀ (K_r c + C_rᵀ m + D_R c) (R the Regge interpolation, P the pairing, C⁻¹ the inverse compliance, F⁻¹ the
    // inverse of the Regge functionals, D_R the remainder of the coupling, zero on a section without coupling; the
    // thermal terms are constant in x). With a_f = φᵀ (Q_f ⊗ I₃) φ, b_j = φᵀ B_j φ and α = F⁻¹ a:
    //   φᵀ K(x) φ = w · a + m · b,   ∂/∂x = Rᵀ (K_rᵀ + D_R) α + Pᵀ C⁻ᵀ (C_r α + b).
    const Vector alpha =
        matrices.reggeFunctionalInverse * re.membraneFunctionals(membraneSecondVariationProducts(re, def, pre, phi));
    const Vector b = momentSecondVariationProducts(re, def, pre, phi);
    const Vector onMoments = transposeTimes(matrices.complianceInverse, add(pre.cr * alpha, b));
    Vector onMembrane = transposeTimes(pre.kr, alpha);
    // the remainder of the coupling: w also has D_R c, whose derivative is Iᵀ D_R α (D_R symmetric)
    const Matrix deficit = remainderDeficit(matrices, pre);
    if (deficit.rows() != 0)
        onMembrane = add(std::move(onMembrane), deficit * alpha);
    return add(transposeTimes(matrices.reggeInterpolation, onMembrane), transposeTimes(matrices.pairing, onMoments));
}

void acceptNonlinearState(const ShellReferenceElement& re, const ShellElementDefinition& def,
                          NonlinearPreparation& preparation, std::span<const double> x)
{
    for (std::size_t k = 0; k < re.cornerCount; ++k)
    {
        for (std::size_t gi = 0; gi < preparation.edges[k].size(); ++gi)
        {
            NonlinearEdgePoint& point = preparation.edges[k][gi];
            const std::array<double, EDGE_VARIABLES> v = edgeVariables(re, def, point, k, gi, x);
            const HessianScalar<EDGE_VARIABLES> angle =
                edgeAngle(v, point.tv, point.previousTangent, point.previousNormal);
            const SpaceVector a1{v[0], v[1], v[2]};
            const SpaceVector a2{v[3], v[4], v[5]};
            const SpaceVector xt = add3(scl3(a1, point.tv[0]), scl3(a2, point.tv[1]));
            using H = HessianScalar<EDGE_VARIABLES>;
            const HessianVec3<EDGE_VARIABLES> director =
                shellDirector<EDGE_VARIABLES>(constantVector<EDGE_VARIABLES>(a1), constantVector<EDGE_VARIABLES>(a2),
                                              H::constant(v[EDGE_SHEAR]), H::constant(v[EDGE_SHEAR + 1]));
            point.previousAngle += angle.value;
            point.previousTangent = unit3(xt);
            point.previousNormal = {director[0].value, director[1].value, director[2].value};
        }
    }
}

} // namespace oos::elements::mixedHybrid
