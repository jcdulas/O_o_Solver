#pragma once

#include "oos/api/AutomaticUnits.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <memory>

namespace oos::wasm
{
struct Model
{
    std::shared_ptr<const input::ModelSnapshot> snapshot;
    // The units of a condensed analysis in place of the components of the model: the automatic units made for this
    // snapshot (modelFromReader's condensation: "automatic"), with what the dissection found; null: the components.
    std::shared_ptr<const api::ModelUnits> automaticUnits;
};
} // namespace oos::wasm
