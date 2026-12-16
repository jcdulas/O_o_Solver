# Stresses at grid points and the error indicator

A stress table of the shells gives one value per element, at its centre, unless the corners are asked for. That is the
value of one point of the element: the peak of a plate under pressure is at the middle of a bay and along its
stiffeners, where no element centre lies. This page describes what to read instead: the corner rows of the elements,
the stresses at the grid points, and the discontinuity of the stresses, which tells where the mesh is too coarse.

## Why the centre of an element is not enough

The measure below is the von Mises stress of the skin of a stiffened panel under pressure (three bays, two blade
stiffeners, clamped ends), at the middle of the central bay and at a stiffener, against the value of a converged
mesh. The triangles are moved off a regular lattice.

| Mesh | Read at the nearest element centre | Read at the grid point |
| --- | --- | --- |
| 96 `ShellTria3`, `MixedHybridFormulation` | −4 % to −77 % | 0.0 % |
| 280 `ShellTria3`, `MixedHybridFormulation` | −9 % to −43 % | 0.0 % |
| 140 `ShellQuad4`, `ClassicFormulation` | −26 % to −61 % | −23 % to −61 % |

An element of `MixedHybridFormulation` carries a stress field of the degree of the model (4 by default), and that
field is right at the corners of a coarse element: the centre is simply another point of the plate. The elements of
`ClassicFormulation` carry a stress that is right in the mean over the element: their corner values are
extrapolations, and the values at the grid points improve with the mesh, not with the place they are read at.

## Corner rows

The stress, strain and force tables of the shells have one row per fibre at the centre of each element (grid point
0), and, with the corner rows, at each corner (the ID of its grid point).

| Formulation | Without a describer | `CornerResults` | `CenterOnly` |
| --- | --- | --- | --- |
| `ClassicFormulation` | centre | centre and corners | centre |
| `MixedHybridFormulation` | centre and corners | centre and corners | centre |

One describer on `StressOutput`, `StrainOutput` or `ElemForceOutput` applies to the three. A run may also ask for
the corner rows, or leave them out, whatever the model writes:

**JavaScript / WebAssembly**

```javascript
const run = solver.run(model, "statics", { cornerResults: true });
```

**Python**

```python
run = model.run("statics", corner_results=True)
```

**C++20**

```cpp
const auto model = oos::api::modelFromDeck(deck);
const auto run = oos::api::runAnalysis(*model, oos::api::Analysis::Statics, {.cornerResults = true});
```

`false` keeps the centre rows only. A `ShellTria3` of `ClassicFormulation` has a uniform stress and writes its centre
row whatever is asked.

## Stresses at the grid points

`NodeStressOutput` gives the table `ShellGridPoints` of kind `stress`: the stress of the shells at each grid point,
in the basic coordinate system, on each fibre.

```text
NodeStressOutput;All
NodeStressOutput;10          (the grid points of SetDefinition 10)
```

The shells around a grid point do not always share one stress: across a stiffener, a fold or a change of thickness
the stresses jump, and a mean over them all would be the stress of nothing. The shells are therefore cut into
**sectors**: two shells are in the same sector when they share an edge at the grid point across which the surface is
smooth. An edge separates its shells when

- it has one shell (the outline) or more than two (a junction: a stiffener on a skin);
- its two shells have different properties;
- its two shells are numbered in opposite directions (the fibres Z1 and Z2 of one are those of the other exchanged);
- the surface folds there: `MixedHybridFormulation` reads the edge sharp (its
  [geometry declarations](mixed-hybrid-formulation-spec.md), or the fold angle of the model); in
  `ClassicFormulation`, the normals of the two shells are further apart than `Parameter;ShellNormalAngle` (20 degrees
  by default).

A grid point inside a smooth skin has one sector; one on a stiffener line has three: the skin on each side and the
stiffener.

| Column | Value |
| --- | --- |
| element ID, grid point | the ID of the grid point |
| layer | the fibre: 1 (Z1), 2 (Z2) |
| `sector` | the lowest element ID of the sector, which tells the sectors of one grid point apart |
| `elements` | the number of shells of the sector |
| `fiberDistance` | the distance of the fibre from the reference surface |
| `oxx`, `oyy`, `ozz`, `txy`, `tyz`, `txz` | the stress in the basic coordinate system |
| `major`, `minor` | the principal stresses in the tangent plane of the sector |
| `vonMises` | the von Mises stress |

The stress of a sector is the mean of the stresses its shells have at the grid point, each turned to the tangent
plane of the sector (the plane normal to the mean of their normals), so that the flat elements of a curved surface are
compared in one plane. In `MixedHybridFormulation` the shells of a sector agree at the grid point, and the mean is the
stress of each. In `ClassicFormulation` it is the usual mean of the corner stresses; a `ShellTria3` gives its centre
stress to its three corners (a `ShellTria3Drilling` has stresses of its own at its corners: the membrane strains of
its quadratic field there, its constant curvatures).

The plies of a laminate have no row in this table.

## The discontinuity of the stresses

Where the stresses of the elements disagree at a grid point, the mesh does not resolve the stress field there. Two
requests measure it:

```text
NodeStressDiscontinuityOutput;All     (table ShellGridPoints, kind stressDiscontinuity)
ElemStressDiscontinuityOutput;All     (one table per element card, and Model; kind stressDiscontinuity)
```

With Δ the difference between the stress of a shell at a grid point and the stress of its sector there:

| Table | Columns | Value |
| --- | --- | --- |
| `ShellGridPoints` | `sector`, `elements`, `fiberDistance` | as in the stress table |
| | `oxx` … `txz` | the root mean square of each component of Δ over the shells of the sector |
| | `vonMises` | the root mean square of the von Mises value of Δ |
| | `relative` | `vonMises` over the largest von Mises stress of the shells of the sector |
| element card | `fiberDistance` | the mean fibre distance of the corners |
| | `vonMises` | the root mean square, over the corners of the element, of the von Mises value of Δ |
| | `relative` | `vonMises` over the largest von Mises stress of the sectors at its corners |

A sector of one shell has no discontinuity. The element table has one row per element and fibre, at grid point 0.

`ElemStressDiscontinuityOutput` also takes the solids, the plane elements and the axisymmetric elements. Their
tables have one row per element and the columns `vonMises` and `relative`, read as above; the smoothed stress at a
grid point is the mean over the elements of one property, because the stresses jump where the property changes. The
solids of `MixedHybridFormulation` are treated the same way.

This is an error indicator of the kind of Zienkiewicz and Zhu (*A simple error estimator and adaptive procedure for
practical engineering analysis*, International Journal for Numerical Methods in Engineering 24, 1987): the distance
between the stresses of the elements and a smoothed field. It decreases as the mesh is refined where the solution is
smooth.

### The error of the mesh

`ElemStressDiscontinuityOutput` gives one more table, of element type `Model`, with one row per subcase. It gathers
the discontinuities of all the elements asked for into one value, each element counting for its volume:

| Column | Value |
| --- | --- |
| `volume` | the volume of the elements asked for that have a stress (their area times their thickness for the shells) |
| `stress` | the root mean square over that volume of the von Mises value of the smoothed stress |
| `vonMises` | the root mean square over that volume of the von Mises value of Δ |
| `relative` | `vonMises` / √(`stress`² + `vonMises`²) |

A run says the largest `relative` of its subcases in the information `mesh-error`. On a quarter of a thick cylinder
under an internal pressure (radii 100 and 200, `n` elements through the wall), the value against the true error of
the stresses at the corners of the elements:

| Element | n | `relative` | True error |
| --- | --- | --- | --- |
| `PlaneStrainQuad4`, `SolidHexa` (8 nodes) | 4 | 18.7 % | 20.4 % |
| | 8 | 9.8 % | 10.3 % |
| | 16 | 5.0 % | 5.2 % |
| `PlaneStrainTria3`, `SolidPenta` (6 nodes) | 8 | 12.5 % | 13.7 % |
| `SolidTetra` (4 nodes) | 8 | 11.8 % | 13.7 % |
| `PlaneStrainTria6` | 8 | 0.18 % | 0.42 % |
| `SolidTetra` (10 nodes) | 8 | 0.24 % | 0.46 % |
| `PlaneStrainQuad8` | 8 | 0.07 % | 0.25 % |
| `SolidHexa` (20 nodes) | 8 | 0.04 % | 0.31 % |

The estimate is close to the error of the linear elements. It is lower than the error of the quadratic elements, whose
neighbours agree better with each other than with the exact solution: there, it ranks the elements and compares two
meshes, but it is not a bound. It says nothing of the error of the model itself (its loads, supports and thicknesses).

### Refining a mesh from the indicator

The solver does not change a mesh. A program that does reads the element table:

1. run the analysis with `ElemStressDiscontinuityOutput;All`;
2. take, for each element, its `relative` (for a shell, the larger of its two fibres);
3. refine the elements above a target (0.05 to 0.10 is a common one) and run again.

An element whose `relative` does not decrease from one mesh to the next is at a singularity (below): refining it
further brings nothing.

### What a run tells

With `NodeStressDiscontinuityOutput`, a run ends with the information `stress-discontinuity` when grid points have a
`relative` discontinuity above 20 % where the stress is at least a tenth of the largest of the table. It gives their
number and names the five worst, with their subcase.

## Singularities

At a re-entrant corner, under a point load or a point support, at a fastener modelled by one grid point and at the
end of a stiffener, the stress of the elastic solution is unbounded: the value at the grid point grows with every
refinement, and the discontinuity stays. Such a point is not read at its grid point: a nominal stress is read at a
distance (a few thicknesses away, where the tables agree from one mesh to the next) and a concentration factor or a
dedicated check is applied to it. The points the run names are the candidates.

## Where the tables are made

Statics, normal modes, buckling and the trim on the full path, and the condensed path when it recovers every unit
together. The condensed path, when it leaves a unit out of the recovery or recovers its
units one by one, does not hold every shell around a grid point at once: it says so and gives the element tables only.
