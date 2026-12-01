#pragma once

// Internal to the geometry of the mixed hybrid formulation: the reading of the shared edge curves of a mesh
// (Topology::fromMesh). Document 25 of the reference, 3.2, and document 26, 3.2.
//
// The states of the edges are those of the topology (Topology::states and partners, from the declarations and the
// fold angle of the input). A raw edge is straight, and a mesh line does not go on across a raw edge. A sharp edge
// follows its own mesh line, which is geometry for the elements on both sides, and each side ends there as at a
// junction where no element faces it: the lines that reach it are prolonged from their other grids. Which line goes
// on into which follows the rules of candidates, or the lines declared (MeshReadingInput::declaredLines).
//
// Every smooth edge follows its mesh line (parallels and meridians of a sphere stay parallels and meridians): it is
// the conic tangent to the line at its two grids. The tangent of a mesh line at a grid is that of the circle through
// the grid and its two neighbours on the line, corrected for the variation of the curvature along the line. At the
// open end of a line the tangent is prolonged from the other grids of the line, and the boundary of the mesh tells
// whether the surface is symmetric there or cut: the tangent moves towards the normal of the plane of the boundary
// when that normal is within its uncertainty.
//
// A normal declared at a grid (Topology::declaredNormals, from the geometry the mesh was made on) is the normal of the
// surface there for the shells that take it, in the place of the one read from the mesh lines and from the fit: the
// tangents of their edges are taken in its plane, and the edges that are plane sections of the surface take their
// weight from it. The lines of the mesh still say in which direction each edge leaves the grid.
//
// The reading caches what it computes (tangents, normals, fits) as it goes: every quantity is a function of the mesh
// alone, so the order of the queries does not change the results, nor the thread that makes them.
// Thread-safety: with a pool of several threads, bulge() may be called from several threads at once as soon as
// isShareable() is true (the caches are then filled under the locks of their slices, SlicedCache below); until then,
// and without such a pool, one thread. sectionNormal() is read once the bulges are.
// Ownership: borrows the input, the topology and the pool, which must outlive it.
//
// Reference: src/model.rs::Reconstruction.

#include "oos/base/threading/ThreadPool.hpp"
#include "oos/elements/mixedHybrid/geometry/MeshTopology.hpp"

#include <array>
#include <atomic>
#include <cstddef>
#include <map>
#include <optional>
#include <set>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace oos::elements::mixedHybrid::detail
{

// A cache that several threads may fill: a hashed table cut into slices, each with its own lock. The lock of a slice
// is held for a look-up or an insertion alone, never while a value is computed: two threads may compute the value of
// one key at the same time, the first one kept, which is the value of the other too when the values are functions of
// their keys alone. A value kept never moves nor changes: its address may be held. Without sharing (share(false),
// the state of a new cache) no lock is taken: one thread.
//
// PERFORMANCE: the lock is a flag that a waiting thread tests in a loop (a look-up lasts tens of nanoseconds, far
// less than putting a thread to sleep), and the slices keep the threads apart: with 64 of them twelve threads seldom
// meet.
template <typename Key, typename Value, typename Hash> class SlicedCache
{
public:
    // Whether several threads use the cache from now on. Called while one thread alone uses it.
    void share(bool isShared) noexcept { m_isShared = isShared; }

    // The value kept for `key`, or null.
    [[nodiscard]] const Value* find(const Key& key) const
    {
        const Slice& slice = sliceOf(key);
        const Lock lock(slice.busy, m_isShared);
        const auto found = slice.values.find(key);
        return found == slice.values.end() ? nullptr : &found->second;
    }

    // Gives back the values of slice `slice` (below SLICES), while no thread uses the cache.
    void releaseSlice(std::size_t slice) { std::unordered_map<Key, Value, Hash>().swap(m_slices[slice].values); }

    static constexpr std::size_t SLICE_BITS = 6;
    static constexpr std::size_t SLICES = std::size_t{1} << SLICE_BITS;

    // Keeps `value` for `key` unless the key has a value already, and returns the value kept.
    const Value& keep(const Key& key, Value value)
    {
        Slice& slice = sliceOf(key);
        const Lock lock(slice.busy, m_isShared);
        return slice.values.try_emplace(key, std::move(value)).first->second;
    }

private:
    struct Slice
    {
        mutable std::atomic_flag busy;
        std::unordered_map<Key, Value, Hash> values;
    };
    // Holds the flag of a slice from its construction to its destruction, when the cache is shared.
    class Lock
    {
    public:
        Lock(std::atomic_flag& busy, bool isShared) noexcept : m_busy(isShared ? &busy : nullptr)
        {
            if (m_busy == nullptr)
                return;
            while (m_busy->test_and_set(std::memory_order_acquire))
                while (m_busy->test(std::memory_order_relaxed))
                {
                }
        }
        Lock(const Lock&) = delete;
        Lock& operator=(const Lock&) = delete;
        ~Lock()
        {
            if (m_busy != nullptr)
                m_busy->clear(std::memory_order_release);
        }

    private:
        std::atomic_flag* m_busy;
    };

    // The slice of a key: the high bits of its hash once mixed, where the table of the slice uses the low ones.
    [[nodiscard]] std::size_t sliceIndex(const Key& key) const noexcept
    {
        constexpr std::size_t MIX = 0x9E3779B97F4A7C15ULL;
        return (Hash{}(key) * MIX) >> (64 - SLICE_BITS);
    }
    [[nodiscard]] Slice& sliceOf(const Key& key) noexcept { return m_slices[sliceIndex(key)]; }
    [[nodiscard]] const Slice& sliceOf(const Key& key) const noexcept { return m_slices[sliceIndex(key)]; }

    std::array<Slice, SLICES> m_slices;
    bool m_isShared = false;
};

class SurfaceReconstruction
{
public:
    // `pool`: the threads the reading may use (null: the calling thread alone). With several threads the caches are
    // shared from the start, and the agreement of the normals of the triangles runs its loops on the pool.
    SurfaceReconstruction(const MeshReadingInput& input, const Topology& topology, base::ThreadPool* pool = nullptr);

    // Whether bulge() may now be called from several threads at once: the mesh has no triangle, or the normals of its
    // triangles have been made to agree (relaxTriangleNormals, which the first query of the normal of a triangle
    // runs, on the thread that makes it). Until then the edges are read one after the other.
    [[nodiscard]] bool isShareable() const noexcept { return m_relaxed || !m_hasTriangles; }

    // Gives back the caches on the pool, once the reading is over (nothing may be asked afterwards).
    // PERFORMANCE: millions of small values, given back one after the other when the reading ended: 18 ms on one
    // thread for 4 608 triangles.
    void releaseCaches();

    // The bulge of the curve of edge a − b: half the offset of the control point of its conic from the middle of the
    // chord. The conic is tangent to the mesh line at both grids and lies in the plane of the sum of the parts of the
    // two tangents normal to the chord. Zero on a raw edge.
    // Reference: Reconstruction::bulge.
    [[nodiscard]] Vector3 bulge(std::size_t a, std::size_t b);

    // The normal at a of the edge a − b when that edge was read as a plane section of the surface (the edges of
    // triangles, Topology::weights), else null.
    [[nodiscard]] const Vector3* sectionNormal(std::size_t a, std::size_t b) const;

private:
    // An ordered pair of grids (a, b): the edge a → b seen from a. Or (element, grid).
    using GridPair = std::pair<std::size_t, std::size_t>;
    // PERFORMANCE: the caches of the reading are hashed tables. Every quantity is asked many times (a fit asks the
    // tangents, the fans and the turns of three rings of elements), and nothing reads a cache in order. Measured on
    // 512 triangles of a cylinder: the reading from 40 ms to 34 ms.
    struct GridPairHash
    {
        [[nodiscard]] std::size_t operator()(const GridPair& key) const noexcept
        {
            // a multiplicative mix of the two indices (Fibonacci hashing), as EdgeKeyHash
            constexpr std::size_t MIX = 0x9E3779B97F4A7C15ULL;
            return std::hash<std::size_t>{}(key.first * MIX ^ key.second);
        }
    };
    struct GridTripleHash
    {
        [[nodiscard]] std::size_t operator()(const std::tuple<std::size_t, std::size_t, std::size_t>& key) const noexcept
        {
            constexpr std::size_t MIX = 0x9E3779B97F4A7C15ULL;
            return std::hash<std::size_t>{}((std::get<0>(key) * MIX ^ std::get<1>(key)) * MIX ^ std::get<2>(key));
        }
    };
    // The key of the grids of a fit: (grid, whether the element is a triangle, the elements of its fan in order).
    using FitKey = std::tuple<std::size_t, bool, std::vector<std::size_t>>;
    struct FitKeyHash
    {
        [[nodiscard]] std::size_t operator()(const FitKey& key) const noexcept
        {
            constexpr std::size_t MIX = 0x9E3779B97F4A7C15ULL;
            std::size_t hash = std::get<0>(key) * MIX ^ static_cast<std::size_t>(std::get<1>(key));
            for (const std::size_t element : std::get<2>(key))
                hash = hash * MIX ^ element;
            return hash;
        }
    };
    template <typename Value> using ByGridPair = SlicedCache<GridPair, Value, GridPairHash>;

    // An element at one of its grids, with the far grid of its other edge there.
    using RingStep = std::pair<std::size_t, std::size_t>;

    // What the mesh line of edge a → b does at a.
    struct Continuation
    {
        bool smooth = false;  // the line goes on through a across smooth edges
        Vector3 tangent{};    // its tangent at a (the chord direction when it does not go on)
        bool openEnd = false; // the line has no continuation at all at a
    };
    // The circle through three grids of a line.
    struct Circle
    {
        double curvature = 0.0;
        Vector3 centre{};
        Vector3 binormal{}; // T × N
    };
    // The quadric fitted at a grid: its normal, the weight of the fit against the mesh lines, the variance of the
    // normal and that of the position of a grid (the residual of the fit, as a squared length).
    struct QuadricFit
    {
        Vector3 normal{};
        double weight = 0.0;
        double normalVariance = 0.0;
        double positionVariance = 0.0;
        bool irregularLines = false;
    };
    // A normal from the edges of a fan and its uncertainty (a squared angle).
    struct FanNormal
    {
        Vector3 normal{};
        double uncertainty = 0.0;
    };
    // A condition n · direction = value of a fan normal, from the edge to grid `grid`.
    struct NormalCondition
    {
        std::size_t grid = 0;
        Vector3 direction{};
        double value = 0.0;
    };
    // A triangle at one of its grids in the agreement of the normals of the triangles (relaxTriangleNormals), with
    // its normal.
    struct AgreementSite
    {
        std::size_t element = 0;
        std::size_t grid = 0;
        Vector3 normal{};
    };
    // A condition of that agreement: Σ_k coefficient_k (n_k · direction) = value over the sites (site, coefficient)
    // of `terms`, with its weight in the least squares. The site the condition belongs to is the last term.
    struct AgreementRow
    {
        Vector3 direction{};
        double value = 0.0;
        double weight = 1.0;
        bool chord = false;
        std::vector<std::pair<std::size_t, double>> terms;
    };
    struct NormalAgreement
    {
        std::vector<AgreementSite> sites;
        std::vector<AgreementRow> rows;
    };
    // The normal, the fit weight, and the variances of the fits at one grid of an edge, over its elements.
    struct EdgeGridNormal
    {
        Vector3 normal{};
        double weight = 0.0;
        double normalVariance = 0.0;
        double positionVariance = 0.0;
    };

    [[nodiscard]] const Vector3& position(std::size_t grid) const { return m_input.grids[grid]; }
    [[nodiscard]] const ShellCorners& shell(std::size_t element) const { return m_input.shells[element]; }
    [[nodiscard]] const std::vector<std::size_t>& elementsOf(std::size_t a, std::size_t b) const;
    [[nodiscard]] bool isRaw(std::size_t a, std::size_t b) const { return m_topology.isRaw(a, b); }

    [[nodiscard]] std::size_t other(std::size_t e, std::size_t a, std::size_t b) const;
    [[nodiscard]] std::optional<std::size_t> facing(std::size_t e, std::size_t a, std::size_t d) const;
    [[nodiscard]] bool hasTriangle(std::size_t a) const;
    [[nodiscard]] bool triangleEdge(std::size_t a, std::size_t b) const;
    [[nodiscard]] std::pair<std::vector<RingStep>, bool> ring(std::size_t e, std::size_t a, std::size_t b);
    [[nodiscard]] const std::map<std::size_t, bool>& candidates(std::size_t a, std::size_t b);
    [[nodiscard]] std::map<std::size_t, bool> candidatesAt(std::size_t a, std::size_t b);
    // An edge at a mesh transition on a boundary that goes straight on (transitionEdge): the grid of the edge it goes
    // on into (nothing: the edge ends there), and whether it does so without crossing a raw edge.
    struct TransitionEdge
    {
        std::optional<std::size_t> goesOnTo;
        bool smooth = false;
    };
    [[nodiscard]] std::optional<TransitionEdge> transitionEdge(std::size_t e, std::size_t a, std::size_t b);
    [[nodiscard]] double cornerAngle(std::size_t e, std::size_t a) const;
    [[nodiscard]] bool informed(std::size_t a, std::size_t b);
    [[nodiscard]] std::optional<std::size_t> previous(std::size_t a, std::size_t b);
    [[nodiscard]] static std::optional<Circle> circle(const Vector3& x0, const Vector3& x1, const Vector3& x2);
    [[nodiscard]] static Vector3 curvatureVariation(const std::vector<Vector3>& line, std::size_t it,
                                                    const std::array<Vector3, 3>& base, double product);
    [[nodiscard]] static double circleSpread(const std::vector<Vector3>& line, std::size_t mid);
    [[nodiscard]] std::optional<Vector3> boundaryPlane(std::size_t a, std::size_t b, const Vector3& t);
    [[nodiscard]] std::vector<Vector3> chain(std::size_t a, std::size_t b, std::size_t count);
    [[nodiscard]] Continuation continuation(std::size_t a, std::size_t b);
    [[nodiscard]] Vector3 lineTangent(std::size_t a, std::size_t b);
    [[nodiscard]] double tangentUncertaintySquared(std::size_t a, std::size_t b) const;
    [[nodiscard]] const std::vector<std::size_t>& fan(std::size_t e, std::size_t g);
    [[nodiscard]] std::vector<std::size_t> fanAt(std::size_t e, std::size_t g) const;
    [[nodiscard]] std::optional<FanNormal> fanNormal(std::size_t e, std::size_t a, std::size_t level);
    [[nodiscard]] std::optional<FanNormal> fanNormalAt(std::size_t e, std::size_t a, std::size_t level);
    [[nodiscard]] Vector3 facetNormal(std::size_t e, std::size_t a, std::size_t b);
    [[nodiscard]] std::optional<Vector3> farNormal(std::size_t e, std::size_t a, std::size_t b, std::size_t level);
    [[nodiscard]] static std::optional<Vector3> normalMeeting(const std::vector<NormalCondition>& conditions,
                                                              const Vector3& start);
    [[nodiscard]] static double conditionsLeft(const std::vector<NormalCondition>& conditions, const Vector3& n);
    [[nodiscard]] std::vector<std::size_t> fanEnds(std::size_t e, std::size_t a);
    [[nodiscard]] std::optional<FanNormal> firstFanNormal(std::size_t e, std::size_t a);
    [[nodiscard]] NormalAgreement normalAgreement();
    [[nodiscard]] static double chordVariance(const NormalAgreement& agreement, const std::vector<double>& residuals);
    [[nodiscard]] static std::vector<double> usualMoves(const NormalAgreement& agreement,
                                                        const std::vector<double>& moves);
    [[nodiscard]] static std::vector<double> agreementResiduals(const NormalAgreement& agreement);
    [[nodiscard]] static std::vector<double> agreementStep(const NormalAgreement& agreement,
                                                           const std::vector<std::array<Vector3, 2>>& bases,
                                                           const std::vector<double>& residuals);
    void relaxTriangleNormals();
    [[nodiscard]] std::optional<FanNormal> triangleNormal(std::size_t e, std::size_t a);
    [[nodiscard]] Vector3 lineNormal(std::size_t e, std::size_t a);
    [[nodiscard]] std::optional<QuadricFit> fit(std::size_t e, std::size_t g);
    [[nodiscard]] bool reversesTurn(std::size_t a, std::size_t b);
    [[nodiscard]] std::optional<QuadricFit> fitAt(std::size_t e, std::size_t g);
    // The grids a fit is made on (the rings around its grid), and whether the mesh lines are irregular there.
    struct FitGrids
    {
        std::set<std::size_t> nodes;
        bool irregular = false;
    };
    [[nodiscard]] const FitGrids& fitGrids(std::size_t e, std::size_t g);
    [[nodiscard]] FitGrids fitGridsAt(std::size_t e, std::size_t g);
    [[nodiscard]] Vector3 normalFromMesh(std::size_t e, std::size_t a);
    [[nodiscard]] const Vector3* declaredNormal(std::size_t e, std::size_t a) const;
    [[nodiscard]] Vector3 normal(std::size_t e, std::size_t a);
    [[nodiscard]] EdgeGridNormal edgeGridNormal(const std::vector<std::size_t>& owners, const Vector3& frameNormal,
                                                std::size_t g);
    [[nodiscard]] Vector3 tangent(std::size_t a, std::size_t b);

    const MeshReadingInput& m_input;
    const Topology& m_topology;
    base::ThreadPool* m_pool = nullptr;
    bool m_hasTriangles = false;
    // The edges (with elements) at each grid, in edge order.
    std::map<std::size_t, std::vector<std::size_t>> m_nodeEdges;
    // The continuations of each edge a → b at a (candidates; the reference computes them on each query).
    ByGridPair<std::map<std::size_t, bool>> m_candidates;
    ByGridPair<Continuation> m_continuation;
    // The tangent at a of the curve of edge a → b.
    ByGridPair<Vector3> m_tangent;
    // The tangent at a of the mesh line of edge a → b, before the local fit.
    ByGridPair<Vector3> m_lineTangent;
    // The spread of the tangents of the lines that continue edge a → b at a.
    ByGridPair<double> m_branch;
    // The uncertainty of the line tangent: how much it was corrected for the variation of the curvature, how far its
    // circle is from the neighbouring ones, how much the lines differ where the line branches (zero on a circle, of
    // the order of the kinks on a line that zigzags).
    ByGridPair<double> m_tangentUncertainty;
    // (element, grid) → the quadric fitted on the neighbourhood of the grid.
    ByGridPair<std::optional<QuadricFit>> m_fits;
    SlicedCache<EdgeKey, bool, EdgeKeyHash> m_reversesTurn;
    // The variance of the tangent of the curve of edge a → b at a (a squared angle).
    ByGridPair<double> m_tangentVariance;
    // The normal at a of the edge a − b that is a plane section of the surface.
    ByGridPair<Vector3> m_section;
    // (grid, whether the element is a triangle, the elements of its fan there in order) → the grids of the fit.
    SlicedCache<FitKey, FitGrids, FitKeyHash> m_fitGrids;
    // (element, grid) → fan.
    ByGridPair<std::vector<std::size_t>> m_fans;
    // (element, grid, level) → fanNormal.
    SlicedCache<std::tuple<std::size_t, std::size_t, std::size_t>, std::optional<FanNormal>, GridTripleHash>
        m_fanNormals;
    // (triangle, grid) → the normal of its fan once relaxed, where the relaxation moved it (relaxTriangleNormals,
    // run at the first query of a triangle normal, on one thread: written there alone, read by all afterwards).
    std::unordered_map<GridPair, FanNormal, GridPairHash> m_relaxedNormals;
    bool m_relaxed = false;
};

// The bulge of the conic of chord u (unit), of length `length`, in the plane (u, direction), whose end tangents are
// u + sa·direction at the first grid and −u + sb·direction at the second (see the source).
// Reference: src/model.rs::end_slope_bulge.
[[nodiscard]] Vector3 endSlopeBulge(const Vector3& u, double length, const Vector3& direction, double sa, double sb,
                                    double variance);

} // namespace oos::elements::mixedHybrid::detail
