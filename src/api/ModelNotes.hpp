#pragma once

#include "oos/base/diagnostics/Diagnostic.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <vector>

namespace oos::api
{

// What the user should know of the elements and the properties of a model before reading its results: data an analysis
// can compute with, but that is more often a mistake than a choice. Each note is one diagnostic for the whole model,
// which counts the cards and names the first one:
// - `shell-warped` (warning): quadrilateral shells whose four corners are far from a plane;
// - `shells-coincident` (information): shells of ClassicFormulation on the same corner grid points, whose stiffnesses
//   and masses add up (MixedHybridFormulation refuses them);
// - `poisson-ratio-above-half` (warning): isotropic materials of shells with ν above 0.5, which no isotropic solid has
//   (a plane stress takes them);
// - `section-beyond-bounds` (warning for a torsion constant, information for an area): sections of bars and beams that
//   no shape has, which a value written one field too early or too late gives, or an area made large on purpose;
// - those of the solids (SolidNotes).
void addModelNotes(const input::ModelSnapshot& snapshot, std::vector<base::Diagnostic>& diagnostics);

} // namespace oos::api
