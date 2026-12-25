#pragma once

#include "oos/assembly/constraints/MpcEquations.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/base/ids/EntityId.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/elements/core/EntityLayout.hpp"

#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace oos::elements
{
class FormulationModel;
}

namespace oos::assembly
{

// What the rows of the edges and faces of the glued surfaces depend on, besides the model itself: two sets of
// constraints of one model whose glue has the same surfaces have the same rows.
struct GluedSurfaces
{
    std::optional<base::EntityId> contactId; // the contact table, which gives the pairs and their tolerances
    const elements::FormulationModel* formulation = nullptr;
    elements::EntityLayout::Kind layoutKind = elements::EntityLayout::Kind::Static; // the numbering of the DOFs
    bool readsFibres = false; // whether a shell of the surfaces is tied on its own fibre
    // The grid points of the surfaces that lie on a face (node table rows, increasing) and the glued pair of each (its
    // index among the pairs of the contact table).
    std::vector<std::int32_t> gridRows;
    std::vector<std::int32_t> pairs;

    [[nodiscard]] bool operator==(const GluedSurfaces&) const = default;
};

// The rows that tie the edges and faces of the glued surfaces to the faces under them, with an element formulation that
// has unknowns along its edges and over its faces (GlueConstraints.hpp, "the edges and faces of such a formulation"):
// one row for each unknown the pair ties, whatever the supports and the other relations of a subcase do to it.
// GlueConstraints takes those whose unknown is free, so that every set of constraints of a model shares one object.
//
// Thread-safety: immutable; concurrent reads are safe. Ownership: owns its arrays (budgeted); the budget must outlive
// it.
class GlueBoundaryRows
{
public:
    // An edge (two grid points) or a face between grid points of one glued surface. One of which a point is off the
    // primary faces keeps its own unknowns: it has no row.
    struct Boundary
    {
        std::int32_t pairIndex = 0;
        std::uint8_t isOffFaces = 0;
        std::int64_t gridEnd = 0; // its grid points end there in the list of all, those of the next one start
        std::int64_t rowEnd = 0;  // the same of its rows
    };
    // The rows of consecutive boundaries, as they are made: pieces that follow one another make the whole.
    struct Piece
    {
        std::vector<Boundary> boundaries;
        std::vector<std::int32_t> gridRows;
        std::vector<base::DofIndex> dependents;
        std::vector<std::uint8_t> isRotation;
        std::vector<std::int64_t> termEnds; // of each row
        std::vector<ConstraintTerm> terms;
    };

    // `unknowns`: see unknowns(). Takes the pieces in their order, each freed once copied. Throws MemoryBudgetError.
    GlueBoundaryRows(std::span<const base::DofIndex> unknowns, std::vector<Piece>&& pieces, base::MemoryBudget& budget);

    // The unknowns of every edge and face whose grid points are all in the glued surfaces, tied by a row or not (those
    // between the surfaces of two pairs are not), increasing.
    [[nodiscard]] std::span<const base::DofIndex> unknowns() const noexcept { return m_unknowns.span(); }

    [[nodiscard]] std::size_t boundaryCount() const noexcept { return m_boundaries.size(); }
    [[nodiscard]] const Boundary& boundary(std::size_t b) const noexcept { return m_boundaries[b]; }
    // Its grid points (node table rows).
    [[nodiscard]] std::span<const std::int32_t> gridRowsOf(std::size_t b) const noexcept
    {
        const std::int64_t begin = b > 0 ? m_boundaries[b - 1].gridEnd : 0;
        return {m_gridRows.data() + begin, static_cast<std::size_t>(m_boundaries[b].gridEnd - begin)};
    }
    // Its rows are [firstRowOf(b), firstRowOf(b + 1)).
    [[nodiscard]] std::size_t firstRowOf(std::size_t b) const noexcept
    {
        return b > 0 ? static_cast<std::size_t>(m_boundaries[b - 1].rowEnd) : 0;
    }

    [[nodiscard]] std::size_t rowCount() const noexcept { return m_dependents.size(); }
    // Row r: the unknown it makes dependent, whether that is the rotation of an edge about itself, and its terms by
    // increasing DOF.
    [[nodiscard]] base::DofIndex dependentDof(std::size_t r) const noexcept { return m_dependents[r]; }
    [[nodiscard]] bool isRotation(std::size_t r) const noexcept { return m_isRotation[r] != 0; }
    [[nodiscard]] std::span<const ConstraintTerm> row(std::size_t r) const noexcept
    {
        const std::int64_t begin = r > 0 ? m_termEnds[r - 1] : 0;
        return {m_terms.data() + begin, static_cast<std::size_t>(m_termEnds[r] - begin)};
    }

private:
    base::BudgetedBuffer<base::DofIndex> m_unknowns;
    base::BudgetedBuffer<Boundary> m_boundaries;
    base::BudgetedBuffer<std::int32_t> m_gridRows;
    base::BudgetedBuffer<base::DofIndex> m_dependents;
    base::BudgetedBuffer<std::uint8_t> m_isRotation;
    base::BudgetedBuffer<std::int64_t> m_termEnds;
    base::BudgetedBuffer<ConstraintTerm> m_terms;
};

} // namespace oos::assembly
