# Static input checks and non-structural mass

## Support checks

`modelFromReader` transfers the complete bulk-card inventory as well as the analysis tables. A card that a query
does not export can therefore still produce an `unsupported-card` refusal. The inventory is retained when an
optimization creates an overlaid model.

`model.checkSupport("statics")` reports unsupported source card types and incompatible selections exported by
`subcasesTable`. Nonlinear static parameters, dynamic loads, frequency sets, time steps and material-temperature
selections are refused by the linear analysis. For example, `CreepMat` and `NonlinearStaticParams` cannot silently
produce an elastic static result. `solver.run` applies the same support check before assembly.
An explicitly selected unsupported `AnalysisKind`, including `NonlinearStatics`, is also refused.

Known damping, plot and unused eigenvalue cards produce explicit warnings. Design declarations are reported
separately as declarations processed by the optimization API. Support for a card type does not validate every field:
the element, constraint and load checks run afterwards. This is not a certification of arbitrary control commands
or parameter combinations outside the transferred contract.

**JavaScript / WebAssembly**

~~~javascript
const model = solver.modelFromReader(oor, deck);
try {
  const report = model.checkSupport("statics");
  if (!report.isComplete) {
    console.error(report.refusals);
  } else {
    const result = solver.run(model, "statics");
  }
} finally {
  model.delete();
}
~~~

**Python**

In Python, run the analysis and inspect its diagnostics.

```python
from oo_solver import model_from_reader

result = model_from_reader(deck).run("statics")
print(result["diagnostics"])
```

**C++20**

```cpp
const auto model = oos::api::modelFromDeck(deck);
const auto report = oos::api::checkSupport(*model, oos::api::Analysis::Statics);
for (const auto& refusal : report.refusals)
    std::cerr << refusal.message << '\n';
if (report.refusals.empty()) {
    const auto result = oos::api::runAnalysis(*model, oos::api::Analysis::Statics, {});
    for (const auto& diagnostic : result.diagnostics)
        std::cout << diagnostic.message << '\n';
}
```

## Selected sets must be defined

A set that a subcase selects must be defined by a card of the Bulk Data. A mistyped set ID would otherwise hold, tie
or load nothing without a word, so the run stops before solving:

| Selection | Refused when | Diagnostic |
| --- | --- | --- |
| `SinglePointConstrSelection` | no constraint card defines the set | `spc-unknown-set` |
| `MultiPointConstrSelection` | no multipoint constraint card defines the set | `mpc-unknown-set` |
| `StaticLoadSelection` | no load, pressure, line load, inertial load, temperature or enforced displacement card defines the set | `load-unknown-set` |
| `TemperatureSelection` | no temperature card defines the set | `load-unknown-set` |

A set that a `LoadCombination` combines follows the same rule. A load set that only enforced displacements define is
a defined set. In a run with superelements, each model defines the sets its own subcases select.

A `FacePressureLoad` written as a line load is refused rather than applied as something else (`load-unsupported`).

A rigid element with a thermal expansion coefficient (`alphaCoefficient`, `referenceTemperature`) grows under a thermal
load: each arm, from its first independent point, by α·ΔT times its length, ΔT the mean of the temperatures of its two
ends less the initial or the reference temperature. An assembly of one coefficient then expands without stress through
its rigid elements. The full and the condensed paths, the aeroelastic trim and the gradients of a design take it. Analyses
with superelements, with external units or that hand over their load basis refuse it (`rigid-expansion-unsupported`). In a
design, a shape that changes the arms of a `RigidInterpolation` that expands and the compliance are refused too.

The checks are in `wasm/test/cases/review-assembly.mjs` and `wasm/test/cases/rigid-expansion.mjs`.

## Combinations of subcases

A `SubcaseCombination` combines subcases that are solved, each times its coefficient (`SubcaseCombinationFactors`).
Its displacements, its forces of constraint and its element results are those of its subcases with these coefficients:
a stress of the combination is $\sum c_i\,\sigma_i$. The failure indices, the principal and the equivalent stresses,
which are not linear, are computed from the combined stresses.

This holds with thermal loads and element deformations too. A subcase with a temperature has stresses
$C(\varepsilon - \alpha\,\Delta T)$: the combination subtracts the thermal strains of its subcases, each times its
coefficient, from the strains of its combined displacements. A plate that is free to expand, combined from a
mechanical subcase and a thermal one, has the membrane forces of the mechanical subcase alone.

The combination does not read a `TemperatureSelection` (`TemperatureLoadPart`) or a `DeformationLoadSelection` of its
own, whether written in it or above the subcases: it would subtract the strains of that set once, whatever the
coefficients, and strains its displacements may not hold. When such a selection is not what the combination already
has (the same set, in one subcase of coefficient 1), the run says so with the warning
`combination-own-initial-strains`, which gives the sets and the coefficients it takes. To combine a thermal load, give
it to a subcase and combine that subcase.

The checks are in `wasm/test/cases/static-inputs.mjs`.

## Parameters with an invalid value

A `Parameter` whose value is not what it expects stops the run with the error `bad-param`, which names the
parameter, what it expects and what was found: a text where a number is expected (`Parameter;CoupledMass;Yes`, an
integer: `1` asks for the coupled mass), a number outside the range of the parameter (`WeightToMass` and
`MaxDiagonalRatio` are positive, `InertiaRelief` is 0, -1 or -2, `PivotZeroThreshold` is between 0 and 1), a
`WeightReferenceNode` that is no grid point of the model. The value is never replaced by the default: correct it, or
remove the parameter to take the default.

A `Parameter` that no analysis of this solver reads changes nothing, and the run says so once with the information
`parameter-not-read`, which names it; a selection of a subcase that the analysis does not read is named the same way by
`selection-not-read`. So is a parameter of a `ModelParams` card other than `OffsetDefinition`, the only one that the
solver reads, and whose value is refused (`unsupported-parameter`) when it is not `ElemOffsetsOnly`, `ElemOffsetZ` or
`LoadRecoveryOffsets`. Neither stops the run: check that the results do not count on one of them.

`OffsetDefinition` says where the loads applied to an element with an offset act (pressures, line loads): at the
grid points under `ElemOffsetsOnly`, the default, on the offset under the two other values. The mass and the thermal
loads are not among them: the mass is the inertia of the material, which is where the offset puts it, and the thermal
loads are the forces that hold the free expansion of the element; both go through the offset as its stiffness does,
under every value. The frequencies of a free plate, a shell or a bar do not depend on where its offset puts its grid
points. A shell, a bar or a beam with an offset that is free
to expand has no stress under a temperature rise, in `ClassicFormulation` as in `MixedHybridFormulation`.

## Materials that are no stiffness

An `IsoMat` needs E and G not negative, one of them positive, and a Poisson's ratio above -1; the membrane or the
bending material of a shell also needs a Young's modulus and a plane-stress matrix that gives no strain a negative
energy ($|\nu| < 1$ for an `IsoMat`, $\nu_{12}^2 < E_1/E_2$ for an `OrthoMat2D`). Two moduli with a blank Poisson's ratio
give it as $E/2G - 1$, which may be above 1. The run is refused (`invalid-field`), naming the element, the property
field and the constants. The coupling material of a `ShellProp` is no stiffness of its own: its sign is free.

## Singular components

With `Parameter;AutoSingularityConstr;Yes` (the default), the components of a grid point whose stiffness is zero, or
below `Parameter;PivotZeroThreshold` (1.E-8) of the largest of the three translations, or of the three rotations, of
the grid point, are held at zero. That is harmless while nothing pushes on them. Two warnings tell when it is not:

- `automatic-support-loaded`: such a support takes a force, more than a thousandth of the largest one of the case. The
  load acts on nothing, or on a component that should have moved: the displacements there are not those of the structure;
- `weak-translation-held`: a translation is held whose stiffness is small, not zero. The deflection of a bar whose
  length is L and whose depth is h has $(h/L)^2$ of the stiffness of its extension: from a slenderness of $10^4$ on, the
  bar does not bend. `Parameter;PivotZeroThreshold;1.E-14` lets it.

A negative stiffness is not a missing one: it is never held, and the factorisation reports it (below).

## Stiffness pivots

The factorisation of the stiffness tests each pivot, and lists every degree of freedom that fails with its grid or
scalar point and component:

- a pivot that lost almost all of its stiffness to the degrees of freedom coupled with it: the matrix diagonal over
  the factor diagonal is above `Parameter;MaxDiagonalRatio` (1e7 by default), a mechanism or nearly one. In
  `MixedHybridFormulation` the unknowns of the edges and of the interiors of the shells may reach ten times that
  limit: their ratio also grows as the mesh is refined, and a structure that is held fails the test when its elements
  are much smaller than its thickness (a strip of 200 elements a quarter of its thickness long). The results would
  then lose their digits: the message says so, and a coarser mesh or a lower `MixedHybridDegree` is the answer;
- a negative pivot, whatever the sign of its matrix diagonal: the stiffness is not positive definite. A spring of
  negative stiffness that nothing else stiffens is found this way, as is a structure loaded beyond a negative term of
  its stiffness.

The run then stops, naming these degrees of freedom. `Parameter;SingularityBailOut;-1` keeps the factor instead: the
analysis ends with the warning `max-diagonal-ratio-exceeded`, which lists the same degrees of freedom, and the results
near them may be inaccurate. Constrain the mechanisms there (`SinglePointConstr`, `AutoSingularityConstr`) or check
the connections and the properties, rather than keep the factor.

## Selecting added mass

Select a bulk non-structural mass set in Case Control:

~~~text
[case]
NonStructMassSelection;20
SubcaseStart;1
SinglePointConstrSelection;1
StaticLoadSelection;2
DisplacementOutput;All
[model]
# Additional mass per unit length for the elements of RodProp 1.
NonStructMass;20;RodProp;1;2.
~~~

Model exports the effective selection in the `nonStructMass` column of `subcasesTable`. Global selections are
inherited and each subcase can override them. An unselected set contributes nothing. `NonStructMassUnion`
members are expanded by Model; their contributions are added once by the solver.

The full static path includes selected `NonStructMass` and `NonStructMassList` values
in the mass matrix used by gravity, acceleration, rotational loads and inertia relief. The values add to the
non-structural mass stored in element properties. `Parameter;WeightToMass` scales the assembled element mass.
Line elements take a mass per length; shell and shear-panel elements take a mass per area. Subcases selecting
different sets have separate mass matrices and load bases.

A real eigenvalue analysis (SOL 103) on the full path adds the set its subcase selects to the mass of its
eigenproblem: subcases that select different sets are solved apart, each with its mass, and the modal effective
masses and the grid point weight read that mass. In a buckling analysis (SOL 105) the set weighs in the inertial
loads of the static preload, whose subcase selects it, and so in the load factors.

Unknown selected sets, missing targets, invalid values and incompatible target dimensions stop the run before
solving. A card reaches the elements whose property card is the one it names: `NonStructMass;20;ShellProp;1;2.` does
not reach the elements of `RodProp;1`, and is refused as a missing target (`nsm-unknown-target`) when no element has
a `ShellProp;1`. Lumped set cards (`NonStructMassLumped`, `NonStructMassLumpedList`) are still refused when selected:
their distribution is not implemented. A selected set is refused, naming the subcase, where its mass would be left
out: on the condensed path of every analysis, in a static aeroelastic analysis (SOL 144), in an analysis with
superelements, and in the buckling analysis of a design problem, whose derivatives do not form the mass of the set.
The static and eigenvalue analyses of a design problem take it: their derivatives form the mass of the set. These
restrictions concern selected bulk mass sets; the existing mass fields in element properties remain available.

The end-to-end checks in `wasm/test/cases/static-inputs.mjs` compare gravity displacements with the independent
axial-rod solution, test inherited and overridden selections, unions, property mass and unit scaling, and verify
that unsupported input stops the calculation. For the eigenvalue analyses they check that a set that doubles or
triples the mass divides the eigenvalues by two or three (a rod, a shell), that a selected set gives the eigenvalue
of the same mass written in the property, and that a set that doubles the weight of a column halves its buckling
load factor.

The [fast combination suite](testing.md) extends these checks across element families, loads, constraints and mass
options, with a watchdog below one second per test.
