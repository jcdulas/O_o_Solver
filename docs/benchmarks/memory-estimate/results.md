# Memory estimate benchmark

The memory estimate of a run of O_o_Solver (`estimate`) beside the smallest memory budget the same run passes in, found by bisection within 2 %, on one machine.

- Machine: 12th Gen Intel(R) Core(TM) i5-12400F, 6 cores, 12 logical cores, 32 GiB of memory, Windows-11-10.0.26300-SP0.
- Software: oo-solver 0.7.0, oo-model 0.4.0, Python 3.13.3. Note: the sources that follow version 0.7.0 (a development build of the package) for the normal modes and the buckling of the full path, measured on the date below; the static runs and the condensed runs were measured on 2026-12-03 and 2026-12-04 with the sources that became or followed version 0.4.0.
- Measured on 2026-12-16T00:51:55+00:00.

*Estimate*: the smallest budget the path the run takes is estimated to pass in. *Smallest budget*: the smallest `memory_bytes` the run passes in. *Peak with all the memory*: the largest memory the budget of the run held when it was given the memory of the machine. *Estimate (s)* and *Run (s)*: the wall time of the estimate and of the run with all the memory. Megabytes of 10⁶ bytes.

## Full path

| Model | Analysis | Path | Threads | DOF | Estimate (MB) | Smallest budget (MB) | Estimate / budget | Peak with all the memory (MB) | Estimate (s) | Run (s) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Square plate, ShellQuad4 | statics | full | 1 | 6,534 | 15 | 14 | 1.10 | 16 | 0.04 | 0.07 |
| Square plate, ShellQuad4 | statics | full | 1 | 99,846 | 295 | 273 | 1.08 | 350 | 0.36 | 1.01 |
| Square plate, ShellQuad4 | statics | full | 6 | 99,846 | 295 | 273 | 1.08 | 360 | 0.13 | 0.44 |
| Cylinder, ShellQuad4 | statics | full | 1 | 99,864 | 322 | 290 | 1.11 | 357 | 0.36 | 1.03 |
| Wing box, ShellQuad4 | statics | full | 1 | 100,560 | 331 | 305 | 1.09 | 459 | 0.35 | 1.00 |
| Block, SolidHexa | statics | full | 1 | 185,856 | 822 | 760 | 1.08 | 1,202 | 1.08 | 2.91 |
| Assembly of 36 panels, 36 load cases | statics | full | 6 | 104,544 | 588 | 553 | 1.06 | 631 | 0.14 | 2.53 |
| Square plate, ShellQuad4 | statics | full | 6 | 1,003,686 | 3,684 | 3,497 | 1.05 | 4,222 | 1.23 | 5.47 |
| Block, SolidHexa | statics | full | 6 | 639,360 | 4,208 | 3,915 | 1.07 | 6,343 | 1.28 | 6.41 |
| Square plate, ShellQuad4, mixed hybrid formulation | statics | full | 1 | 308,798 | 1,220 | 1,127 | 1.08 | 1,361 | 1.70 | 7.16 |
| Square plate, ShellQuad4 | modes | full | 1 | 99,846 | 390 | 334 | 1.17 | 459 | 0.35 | 3.10 |
| Block, SolidHexa | modes | full | 1 | 185,856 | 992 | 921 | 1.08 | 1,685 | 1.07 | 6.56 |
| Square plate, ShellQuad4 | modes | full | 6 | 402,486 | 1,727 | 1,563 | 1.10 | 2,001 | 0.54 | 7.32 |
| Square plate, ShellQuad4, mixed hybrid formulation | modes | full | 6 | 308,798 | 1,770 | 1,642 | 1.08 | 1,983 | 0.71 | 8.12 |
| Square plate, ShellQuad4 | buckling | full | 1 | 99,846 | 352 | 318 | 1.11 | 453 | 0.41 | 4.08 |
| Cylinder, ShellQuad4 | buckling | full | 6 | 402,192 | 1,614 | 1,484 | 1.09 | 2,064 | 0.68 | 17.95 |
| Square plate, ShellQuad4 | modes | full, `out_of_core` | 1 | 99,846 | 120 | 104 | 1.16 | 211 | 0.39 | 8.59 |
| Square plate, ShellQuad4 | modes | full, `out_of_core` | 6 | 402,486 | 461 | 396 | 1.16 | 859 | 0.62 | 44.12 |
| Block, SolidHexa | modes | full, `out_of_core` | 6 | 185,856 | 238 | 175 | 1.36 | 984 | 0.38 | 8.66 |
| Square plate, ShellQuad4 | buckling | full, `out_of_core` | 1 | 99,846 | 295 | 274 | 1.08 | 350 | 0.32 | 30.19 |
| Square plate with rigid elements, ShellQuad4 | statics | full | 1 | 100,062 | 290 | 272 | 1.07 | 334 | 0.32 | 0.93 |
| Square plate with rigid elements, ShellQuad4 | statics | full | 6 | 403,350 | 1,347 | 1,285 | 1.05 | 1,552 | 0.50 | 1.77 |
| Square plate with rigid elements, ShellQuad4 | modes | full | 1 | 100,062 | 386 | 331 | 1.17 | 437 | 0.33 | 3.04 |
| Square plate with rigid elements, ShellQuad4 | buckling | full | 1 | 100,062 | 348 | 312 | 1.11 | 429 | 0.33 | 3.23 |

## Condensed path

A condensed run makes its memory plan before it condenses anything and stops when the plan does not fit: the estimate is that plan, so the smallest budget is the estimate, within the 2 % of the search (found from above: a ratio of 0.99). With all the memory a run keeps more than its plan asks at the least: every recovery and the factors that fit.

| Model | Analysis | Path | Threads | DOF | Estimate (MB) | Smallest budget (MB) | Estimate / budget | Peak with all the memory (MB) | Estimate (s) | Run (s) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Square plate, ShellQuad4 | statics | condensed, `speed`, units cut by the solver | 6 | 99,846 | 502 | 507 | 0.99 | 432 | 0.30 | 0.64 |
| Square plate, ShellQuad4 | statics | condensed, `auto`, units cut by the solver | 6 | 99,846 | 155 | 155 | 1.00 | 432 | 0.30 | 0.61 |
| Square plate, ShellQuad4 | statics | condensed, `low_memory`, units cut by the solver | 6 | 99,846 | 155 | 157 | 0.99 | 360 | 0.29 | 0.84 |
| Block, SolidHexa | statics | condensed, `speed`, units cut by the solver | 6 | 185,856 | 1,039 | 1,056 | 0.98 | 1,206 | 1.16 | 3.10 |
| Square plate, ShellQuad4 | statics | condensed, `auto`, units cut by the solver | 6 | 402,486 | 622 | 622 | 1.00 | 1,874 | 1.24 | 2.72 |
| Assembly of 36 panels, 36 load cases | statics | condensed, `speed`, units of the model | 6 | 104,544 | 644 | 653 | 0.99 | 721 | 0.30 | 2.88 |
| Assembly of 36 panels, 36 load cases | statics | condensed, `auto`, units of the model | 6 | 104,544 | 335 | 337 | 0.99 | 719 | 0.30 | 2.88 |
