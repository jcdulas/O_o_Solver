#pragma once

#include <optional>
#include <span>
#include <string>

namespace oos::base
{

// y(x) of the points (xs, ys) of a table of one variable (TableMaterial1, TableDynamic1): linear between two points,
// and along the two first or the two last points beyond them; on a jump (two points of one x) the mean of their
// values. `logX` and `logY` read an axis on its logarithm. Nothing, with `problem`, for a table of no point or a
// logarithmic axis that meets a value not above zero.
//
// Thread-safety: a pure function.
[[nodiscard]] std::optional<double> interpolatedTable(std::span<const double> xs, std::span<const double> ys, double x,
                                                      bool logX, bool logY, std::string& problem);

} // namespace oos::base
