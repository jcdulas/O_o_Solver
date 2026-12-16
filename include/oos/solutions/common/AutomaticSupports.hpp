#pragma once

#include "oos/assembly/constraints/SpcSet.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <string>

namespace oos::solutions
{

// What the automatic constraint of singular degrees of freedom (PARAM AutoSingularityConstr) takes of the loads.
//
// It holds at zero the components of a grid point that nothing stiffens, or next to nothing. That is harmless while
// nothing pushes on them: the support then has no force. A force there says that the model is another one: a load on a
// component without stiffness is lost, and a component whose stiffness is small but real (the deflection of a bar whose
// length is ten thousand times its depth, against its extension) does not move as it should, nor does what hangs on it.
// The displacements look computed; only the force of the support tells. One warning for the run gives the largest.
//
// A force counts when it is more than NOTICE_SHARE of the largest force of its case (applied or of a support), a moment
// against the largest moment; below ROUNDING_SHARE of the largest force times the size of the model, a moment is the
// rounding of the forces.
//
// Thread-safety: none (one case at a time). Ownership: borrows the DOF map.
class AutomaticSupports
{
public:
    static constexpr double NOTICE_SHARE = 1.0e-3;
    static constexpr double ROUNDING_SHARE = 1.0e-9;

    // `size`: the largest dimension of the model.
    AutomaticSupports(const assembly::DofMap& dofMap, double size) : m_dofMap(&dofMap), m_size(size) {}

    // One case: its applied loads and support forces on the g set, the DOFs its solution holds, the supports the model
    // gives (`spc`, and the FreeBodySupport components of `supports`). Nothing without `spc` or with vectors that are
    // not the whole g set.
    void observe(std::int32_t subcase, std::span<const double> applied, std::span<const double> supportForces,
                 std::span<const std::uint8_t> isConstrained, const assembly::SpcSet* spc,
                 std::span<const base::DofIndex> supports);

    void report(base::DiagnosticSink& sink) const;

private:
    struct Worst
    {
        double share = 0.0; // of the largest force of its case
        double force = 0.0;
        base::DofIndex dof = 0;
        std::int32_t subcase = 0;
    };

    const assembly::DofMap* m_dofMap;
    double m_size;
    Worst m_worst;
    std::size_t m_mostComponents = 0; // of one case
    std::size_t m_caseCount = 0;
};

} // namespace oos::solutions
