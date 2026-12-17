#pragma once

#include "oos/base/diagnostics/Diagnostic.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <vector>

namespace oos::api
{

// What the user should know of the solids of a model before reading its results (as ModelNotes: one diagnostic for the
// whole model each, which counts the cards and names the first one):
// - `solid-numbering-reversed` (warning): solids whose corners are numbered inside out (a negative volume in the order
//   of the card). They are computed as the same solid in the right order: the matrices do not see the sense;
// - `solid-faces-not-joined` (warning): faces of solids that lie on a face of another solid and share some of its grid
//   points only: two meshes that do not match, joined at the points they share and open between them;
// - `shell-hinged-on-solids` (warning) with ClassicFormulation, `shell-clamped-on-solids` (information) with
//   MixedHybridFormulation: edges of shells on solids that no shell lies on there. The solids of the first have no
//   rotation to hold the shell, which turns freely about the edge; those of the second hold it over its thickness.
//   The same model is thus two structures.
void addSolidNotes(const input::ModelSnapshot& snapshot, bool isMixedHybrid,
                   std::vector<base::Diagnostic>& diagnostics);

} // namespace oos::api
