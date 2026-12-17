#include "oos/elements/masses/massDof/MassDofElement.hpp"

namespace oos::elements
{

// M = m s s^T, so the mass rate is s s^T and the same-field second rate is zero.
FieldUse MassDofElement::designFieldUse(const DesignedField& field) const
{
    // MassProp: M is a scalar mass; it changes the mass only.
    return findFieldUse(field, {{"MassProp", "mass", FieldUse::massOnly()}});
}

bool MassDofElement::massFieldDerivative(const ElementBatchView& view, std::int64_t row, const DesignedField& field,
                                         const MassOptions& /*options*/, ElementMatrixBlock& block) const
{
    if (field.card != "MassProp" || field.column != "mass" || field.item != -1)
        return false;
    const Columns columns(view);
    appendScalarMatrix(block, row, resolve(view, columns, row).required().connection, 1.0);
    return true;
}

bool MassDofElement::massFieldSecondDerivative(const ElementBatchView& /*view*/, std::int64_t /*row*/,
                                               const DesignedField& field, const MassOptions& /*options*/,
                                               ElementMatrixBlock& /*block*/) const
{
    return field.card == "MassProp" && field.column == "mass" && field.item == -1;
}

} // namespace oos::elements
