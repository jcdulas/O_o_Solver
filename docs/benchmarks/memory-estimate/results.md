# Memory estimate benchmark

The memory estimate of a run of O_o_Solver (`estimate`) beside the smallest memory budget the same run passes in, found by bisection within 2 %, on one machine.

- Machine: 12th Gen Intel(R) Core(TM) i5-12400F, 6 cores, 12 logical cores, 32 GiB of memory, Windows-11-10.0.26200-SP0.
- Software: oo-solver 0.2.12, oo-model 0.2.4, Python 3.13.3. Note: the sources that follow version 0.2.12 (a development build of the package).
- Measured on 2026-12-02T18:34:07+00:00.

*Estimate*: the smallest budget the path the run takes is estimated to pass in. *Smallest budget*: the smallest `memory_bytes` the run passes in. *Peak with all the memory*: the largest memory the budget of the run held when it was given the memory of the machine. *Estimate (s)* and *Run (s)*: the wall time of the estimate and of the run with all the memory. Megabytes of 10⁶ bytes.

## Full path

| Model | Analysis | Path | Threads | DOF | Estimate (MB) | Smallest budget (MB) | Estimate / budget | Peak with all the memory (MB) | Estimate (s) | Run (s) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Square plate, ShellQuad4 | statics | full | 1 | 6,534 | 17 | 15 | 1.10 | 18 | 0.02 | 0.05 |
| Square plate, ShellQuad4 | statics | full | 1 | 99,846 | 330 | 304 | 1.08 | 382 | 0.35 | 1.10 |
| Square plate, ShellQuad4 | statics | full | 6 | 99,846 | 330 | 303 | 1.09 | 392 | 0.15 | 0.45 |
| Cylinder, ShellQuad4 | statics | full | 1 | 99,864 | 356 | 322 | 1.11 | 389 | 0.38 | 1.04 |
| Wing box, ShellQuad4 | statics | full | 1 | 100,560 | 367 | 338 | 1.08 | 492 | 0.35 | 1.02 |
| Block, SolidHexa | statics | full | 1 | 185,856 | 863 | 793 | 1.09 | 1,239 | 1.14 | 2.93 |
| Assembly of 36 panels, 36 load cases | statics | full | 6 | 104,544 | 564 | 553 | 1.02 | 631 | 0.15 | 2.49 |
| Square plate, ShellQuad4 | statics | full | 6 | 1,003,686 | 4,033 | 3,765 | 1.07 | 4,546 | 1.27 | 5.26 |
| Block, SolidHexa | statics | full | 6 | 639,360 | 4,352 | 4,003 | 1.09 | 6,486 | 1.30 | 6.37 |
| Square plate, ShellQuad4, mixed hybrid formulation | statics | full | 1 | 308,798 | 1,549 | 1,439 | 1.08 | 1,675 | 1.70 | 7.61 |
| Square plate, ShellQuad4 | modes | full | 1 | 99,846 | 566 | 504 | 1.12 | 645 | 0.40 | 3.79 |
| Block, SolidHexa | modes | full | 1 | 185,856 | 1,244 | 1,121 | 1.11 | 1,889 | 1.43 | 8.11 |
| Square plate, ShellQuad4 | modes | full | 6 | 402,486 | 2,444 | 2,199 | 1.11 | 2,760 | 0.58 | 8.23 |
| Square plate, ShellQuad4, mixed hybrid formulation | modes | full | 6 | 308,798 | 2,983 | 2,812 | 1.06 | 3,214 | 0.63 | 7.60 |
| Square plate, ShellQuad4 | buckling | full | 1 | 99,846 | 509 | 449 | 1.13 | 593 | 0.47 | 4.20 |
| Cylinder, ShellQuad4 | buckling | full | 6 | 402,192 | 2,330 | 2,060 | 1.13 | 2,637 | 0.61 | 18.08 |
| Square plate, ShellQuad4 | modes | full, `out_of_core` | 1 | 99,846 | 195 | 119 | 1.63 | 299 | 0.33 | 12.30 |
| Square plate, ShellQuad4 | modes | full, `out_of_core` | 6 | 402,486 | 763 | 484 | 1.58 | 1,215 | 0.52 | 19.73 |
| Block, SolidHexa | modes | full, `out_of_core` | 6 | 185,856 | 363 | 229 | 1.58 | 1,066 | 0.37 | 8.78 |
| Square plate, ShellQuad4 | buckling | full, `out_of_core` | 1 | 99,846 | 329 | 304 | 1.08 | 382 | 0.32 | 33.11 |

## Condensed path

A condensed run makes its memory plan before it condenses anything and stops when the plan does not fit: the estimate is that plan, so the smallest budget is the estimate, within the 2 % of the search (found from above: a ratio of 0.99). With all the memory a run keeps more than its plan asks at the least: every recovery and the factors that fit.

| Model | Analysis | Path | Threads | DOF | Estimate (MB) | Smallest budget (MB) | Estimate / budget | Peak with all the memory (MB) | Estimate (s) | Run (s) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Square plate, ShellQuad4 | statics | condensed, `speed`, units cut by the solver | 6 | 99,846 | 502 | 507 | 0.99 | 432 | 0.37 | 0.74 |
| Square plate, ShellQuad4 | statics | condensed, `auto`, units cut by the solver | 6 | 99,846 | 155 | 155 | 1.00 | 432 | 0.35 | 0.74 |
| Square plate, ShellQuad4 | statics | condensed, `low_memory`, units cut by the solver | 6 | 99,846 | 155 | 156 | 1.00 | 376 | 0.34 | 0.98 |
| Block, SolidHexa | statics | condensed, `speed`, units cut by the solver | 6 | 185,856 | 3,431 | 3,470 | 0.99 | 3,001 | 1.06 | 5.54 |
| Square plate, ShellQuad4 | statics | condensed, `auto`, units cut by the solver | 6 | 402,486 | 622 | 622 | 1.00 | 1,874 | 1.61 | 3.37 |
| Assembly of 36 panels, 36 load cases | statics | condensed, `speed`, units of the model | 6 | 104,544 | 644 | 649 | 0.99 | 717 | 0.34 | 3.60 |
| Assembly of 36 panels, 36 load cases | statics | condensed, `auto`, units of the model | 6 | 104,544 | 335 | 337 | 1.00 | 718 | 0.36 | 3.46 |
