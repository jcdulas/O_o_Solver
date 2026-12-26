#include "oos/solutions/common/GlueLayerScope.hpp"

#include "oos/assembly/assemble/ParamLookup.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/input/tables/ModelFormulation.hpp"

#include <cstdint>

namespace oos::solutions
{

namespace
{

// Whether a subcase selects a contact.
bool selectsContact(const input::ModelSnapshot& snapshot)
{
    if (!snapshot.hasTable(input::TableRole::ContactPairs) || !snapshot.hasTable(input::TableRole::Subcases))
        return false;
    const input::SubcaseTable& subcases = snapshot.subcases();
    for (std::int64_t row = 0; row < subcases.rowCount(); ++row)
        if (subcases.contactTableAtRow(row))
            return true;
    return false;
}

} // namespace

std::optional<std::string> glueMethodProblem(const input::ModelSnapshot& snapshot)
{
    const input::ParamTable* params = snapshot.hasTable(input::TableRole::Params) ? &snapshot.params() : nullptr;
    const std::optional<input::GlueMethod> method = input::glueMethodOf(params, snapshot.isMixedHybrid());
    if (!method)
        return base::concatenate(
            {"expected the model parameter ", input::GLUE_METHOD_PARAMETER, " to be ", input::GLUE_METHOD_POINT_TIE,
             " (the default in ClassicFormulation) or ", input::GLUE_METHOD_INTERFACE_LAYER, " (the default in ",
             input::MIXED_HYBRID_FORMULATION, "), found ",
             assembly::describeParamValue(*params->find(input::GLUE_METHOD_PARAMETER)), "; correct it"});
    if (*method == input::GlueMethod::InterfaceLayer && !snapshot.hasTable(input::TableRole::ContactFaces) &&
        selectsContact(snapshot))
        return base::concatenate(
            {"the glued contact of the model is made by an interface layer (", input::GLUE_METHOD_PARAMETER, " = ",
             input::GLUE_METHOD_INTERFACE_LAYER, ", the default in ", input::MIXED_HYBRID_FORMULATION,
             "), which reads the whole surfaces of the contact bodies, and the snapshot has no 'contactFacesTable'; "
             "take that table with the others (an O_o_Model that gives it), or give the model parameter ",
             input::GLUE_METHOD_PARAMETER, " = ", input::GLUE_METHOD_POINT_TIE});
    return std::nullopt;
}

} // namespace oos::solutions
