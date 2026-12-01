#pragma once

#include "oos/api/Analyses.hpp"
#include "oos/api/AutomaticUnits.hpp"
#include "oos/base/diagnostics/Diagnostic.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <emscripten/val.h>

#include <memory>
#include <vector>

namespace oos::wasm
{
struct Model
{
    std::shared_ptr<const input::ModelSnapshot> snapshot;
    // The units of a condensed analysis in place of the components of the model: the automatic units made for this
    // snapshot (modelFromReader's condensation: "automatic"), with what the dissection found; null: the components.
    std::shared_ptr<const api::ModelUnits> automaticUnits;
};

// The condensation of the settings of a run or of a design problem (settings.condensation, Bindings.cpp), on the
// units of `model`: its automatic units when it was read with them, else its components.
[[nodiscard]] api::CondensationSettings condensationSettings(const emscripten::val& given, const Model& model);
// What the plan of a condensed path decided: { condensedUnits, fullUnits, interfaceDofs, note, unitByUnit, path,
// pathChosen, pathChoice }.
[[nodiscard]] emscripten::val condensationSummaryObject(const api::CondensationSummary& summary);
// Diagnostics as an array of { severity, code, message, card, id, field, text }.
[[nodiscard]] emscripten::val diagnosticsObject(const std::vector<base::Diagnostic>& diagnostics);
} // namespace oos::wasm
