# Memory estimate benchmark

The memory estimate of a run of O_o_Solver (`estimate`) beside the smallest memory budget the same run passes in, found by bisection within 2 %, on one machine.

- Machine: 12th Gen Intel(R) Core(TM) i5-12400F, 6 cores, 12 logical cores, 32 GiB of memory, Windows-11-10.0.26200-SP0.
- Software: oo-solver 0.4.0, oo-model 0.2.4, Python 3.13.3. Note: the sources that follow version 0.4.0 (a development build of the package) for the condensed run of the block of solids, measured on the date below; the other runs were measured on 2026-12-03 with the sources that became version 0.4.0.
- Measured on 2026-12-04T12:23:30+00:00.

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
| Square plate, ShellQuad4 | modes | full | 1 | 99,846 | 464 | 407 | 1.14 | 548 | 0.32 | 3.08 |
| Block, SolidHexa | modes | full | 1 | 185,856 | 1,117 | 1,008 | 1.11 | 1,767 | 1.05 | 6.58 |
| Square plate, ShellQuad4 | modes | full | 6 | 402,486 | 2,029 | 1,790 | 1.13 | 2,361 | 0.49 | 6.79 |
| Square plate, ShellQuad4, mixed hybrid formulation | modes | full | 6 | 308,798 | 1,971 | 1,827 | 1.08 | 2,248 | 0.60 | 6.79 |
| Square plate, ShellQuad4 | buckling | full | 1 | 99,846 | 406 | 377 | 1.08 | 519 | 0.59 | 5.51 |
| Cylinder, ShellQuad4 | buckling | full | 6 | 402,192 | 1,912 | 1,752 | 1.09 | 2,336 | 0.89 | 23.27 |
| Square plate, ShellQuad4 | modes | full, `out_of_core` | 1 | 99,846 | 195 | 119 | 1.63 | 299 | 0.32 | 7.50 |
| Square plate, ShellQuad4 | modes | full, `out_of_core` | 6 | 402,486 | 763 | 484 | 1.58 | 1,214 | 0.50 | 33.74 |
| Block, SolidHexa | modes | full, `out_of_core` | 6 | 185,856 | 363 | 229 | 1.58 | 1,068 | 0.37 | 8.71 |
| Square plate, ShellQuad4 | buckling | full, `out_of_core` | 1 | 99,846 | 295 | 274 | 1.08 | 350 | 0.32 | 32.37 |
| Square plate with rigid elements, ShellQuad4 | statics | full | 1 | 100,062 | 290 | 272 | 1.07 | 334 | 0.32 | 0.93 |
| Square plate with rigid elements, ShellQuad4 | statics | full | 6 | 403,350 | 1,347 | 1,285 | 1.05 | 1,552 | 0.50 | 1.77 |
| Square plate with rigid elements, ShellQuad4 | modes | full | 1 | 100,062 | 458 | 397 | 1.15 | 524 | 0.32 | 2.98 |
| Square plate with rigid elements, ShellQuad4 | buckling | full | 1 | 100,062 | 399 | 367 | 1.09 | 494 | 0.33 | 3.17 |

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
