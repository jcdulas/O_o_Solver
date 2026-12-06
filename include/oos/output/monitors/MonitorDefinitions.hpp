#pragma once

#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"
#include "oos/output/monitors/MonitorPoint1.hpp"
#include "oos/output/monitors/MonitorPoint3.hpp"

#include <vector>

namespace oos::output
{

// The monitor points a model declares, as a static aeroelastic analysis takes them (solutions::TrimOptions).
struct MonitorDefinitions
{
    std::vector<MonitorPoint1Definition> integratedLoads; // the MonitorIntegratedLoad1 cards
    std::vector<MonitorPoint3Definition> nodeForceSums;   // the MonitorNodeForceSum3 cards
};

// The monitor points of a snapshot: the rows of O_o_Model's aeroMonitorPointsTable, which gives each point with what
// it sums already resolved (the boxes or the grid points of the component of a MonitorIntegratedLoad1, its unions
// expanded; the grid points and the elements of the sets of a MonitorNodeForceSum3). A component given by its
// aerodynamic panels takes every box of them (aeroBoxesTable). A point O_o_Model could not resolve (a component, a
// list or a set that does not exist, a component of an aerodynamic mesh) is left out with a warning
// (`monitor-unresolved`) to `sink`; nothing without the table.
[[nodiscard]] MonitorDefinitions monitorDefinitionsOf(const input::ModelSnapshot& snapshot,
                                                      base::DiagnosticSink& sink);

} // namespace oos::output
