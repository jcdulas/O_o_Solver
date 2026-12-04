#include "oos/reduction/condense/SymmetricBlockAccess.hpp"

#include "oos/base/errors/ErrorMessage.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

namespace oos::reduction
{

std::int32_t SymmetricBlockAccess::nodeOf(std::int64_t dof) const noexcept
{
    return static_cast<std::int32_t>(std::upper_bound(m_firstDof.begin(), m_firstDof.end(), dof) - m_firstDof.begin()) -
           1;
}

std::int64_t SymmetricBlockAccess::positionOf(std::int64_t i, std::int64_t j, bool& isStored) const
{
    const std::int32_t a = nodeOf(i);
    const std::int32_t b = nodeOf(j);
    isStored = a >= b;
    const std::int32_t rowNode = isStored ? a : b;
    const std::int32_t columnNode = isStored ? b : a;
    const std::int64_t rowComponent = (isStored ? i : j) - m_firstDof[static_cast<std::size_t>(rowNode)];
    const std::int64_t columnComponent = (isStored ? j : i) - m_firstDof[static_cast<std::size_t>(columnNode)];
    const std::int64_t block = m_pattern->findBlock(rowNode, columnNode);
    if (block < 0)
        return NOT_COUPLED;
    return positionInBlock(m_pattern->blockValueOffset(block), rowNode, rowComponent, columnNode, columnComponent);
}

std::int64_t SymmetricBlockAccess::positionInBlock(std::int64_t offset, std::int32_t rowNode,
                                                   std::int64_t rowComponent, std::int32_t columnNode,
                                                   std::int64_t columnComponent) const noexcept
{
    const auto rows = static_cast<std::int64_t>(m_pattern->nodeDofCount(rowNode));
    if (rowComponent >= rows || columnComponent >= m_pattern->nodeDofCount(columnNode))
        return NOT_STORED;
    return offset + rowComponent + rows * columnComponent;
}

std::int64_t SymmetricBlockAccess::positionOf(std::int64_t i, std::int32_t nodeOfI, std::int64_t j,
                                              std::int32_t nodeOfJ, bool& isStored, BlockCursor& cursor) const
{
    isStored = nodeOfI >= nodeOfJ;
    const std::int32_t rowNode = isStored ? nodeOfI : nodeOfJ;
    const std::int32_t columnNode = isStored ? nodeOfJ : nodeOfI;
    if (cursor.rowNode != rowNode || cursor.columnNode != columnNode)
    {
        const std::int64_t block = m_pattern->findBlock(rowNode, columnNode);
        cursor = {rowNode, columnNode, block < 0 ? -1 : m_pattern->blockValueOffset(block)};
    }
    if (cursor.offset < 0)
        return NOT_COUPLED;
    const std::int64_t rowComponent = (isStored ? i : j) - m_firstDof[static_cast<std::size_t>(rowNode)];
    const std::int64_t columnComponent = (isStored ? j : i) - m_firstDof[static_cast<std::size_t>(columnNode)];
    return positionInBlock(cursor.offset, rowNode, rowComponent, columnNode, columnComponent);
}

double SymmetricBlockAccess::read(std::int64_t i, std::int32_t nodeOfI, std::int64_t j, std::int32_t nodeOfJ,
                                  BlockCursor& cursor) const
{
    bool isStored = false;
    const std::int64_t position = positionOf(i, nodeOfI, j, nodeOfJ, isStored, cursor);
    return position < 0 ? 0.0 : m_values[static_cast<std::size_t>(position)];
}

void SymmetricBlockAccess::add(std::int64_t i, std::int32_t nodeOfI, std::int64_t j, std::int32_t nodeOfJ,
                               double value, BlockCursor& cursor) const
{
    bool isStored = false;
    const std::int64_t position = positionOf(i, nodeOfI, j, nodeOfJ, isStored, cursor);
    if (requireWritable(position, i, j, value) && isStored)
        m_values[static_cast<std::size_t>(position)] += value;
}

bool SymmetricBlockAccess::requireWritable(std::int64_t position, std::int64_t i, std::int64_t j, double value)
{
    if (position == NOT_COUPLED)
        throw std::logic_error(base::concatenate(
            {"SymmetricBlockAccess: the term (", std::to_string(i), ", ", std::to_string(j),
             ") is outside the pattern; the node graph must hold the couplings of the relations and of the spiders "
             "(an internal error: report it)"}));
    if (position == NOT_STORED && value != 0.0)
        throw std::logic_error(base::concatenate(
            {"SymmetricBlockAccess: the term (", std::to_string(i), ", ", std::to_string(j),
             ") is on a DOF the pattern does not store; the DOFs stored at a node must be those something acts on "
             "(an internal error: report it)"}));
    return position >= 0;
}

double SymmetricBlockAccess::read(std::int64_t i, std::int64_t j) const
{
    bool isStored = false;
    const std::int64_t position = positionOf(i, j, isStored);
    return position < 0 ? 0.0 : m_values[static_cast<std::size_t>(position)];
}

void SymmetricBlockAccess::add(std::int64_t i, std::int64_t j, double value) const
{
    bool isStored = false;
    const std::int64_t position = positionOf(i, j, isStored);
    if (requireWritable(position, i, j, value) && isStored)
        m_values[static_cast<std::size_t>(position)] += value;
}

void SymmetricBlockAccess::setSymmetric(std::int64_t i, std::int64_t j, double value) const
{
    bool isStored = false;
    const std::int64_t position = positionOf(i, j, isStored);
    if (!requireWritable(position, i, j, value))
        return;
    m_values[static_cast<std::size_t>(position)] = value;
    const std::int64_t mirror = positionOf(j, i, isStored);
    m_values[static_cast<std::size_t>(mirror)] = value;
}

} // namespace oos::reduction
