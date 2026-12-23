#pragma once

#include "oos/base/arrow/ImportedTable.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace oos::base
{

// A table of one "int32" column without nulls, made by the solver: the IDs of elements it adds to a model (the cells of
// an interface layer), so that they form a batch read as those of O_o_Model are. The table owns the values.
[[nodiscard]] ImportedTable integerTable(std::string columnName, std::vector<std::int32_t> values);

} // namespace oos::base
