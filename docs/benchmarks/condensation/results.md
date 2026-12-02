# Condensation benchmark

Performance figures of the condensed path of O_o_Solver against its full path: the wall time and the peak memory of linear statics on an assembly of 36 panels joined by fasteners, with one load case per panel, on one machine.

- Machine: 12th Gen Intel(R) Core(TM) i5-12400F, 6 cores, 12 logical cores, 32 GiB of memory, Windows-11-10.0.26200-SP0.
- Software: oo-solver 0.2.12, oo-model 0.2.4, Python 3.13.3; 12 threads. Note: the sources that follow version 0.2.12 (a development build of the package).
- Measured on 2026-12-01T19:46:00.281373+00:00.

Times in seconds. *Model*: building the solver's model from the deck, with its units when the solver cuts them. *Analysis*: the wall time of the analysis. *Against the full path*: the time of the analysis over that of the full path on the same model. *Peak memory*: the peak resident memory of the process. *Difference*: the largest difference of the displacements of the last panel from those of the full path, over the largest displacement.

## Displacements asked on one panel

| Path | DOF | Units | Model | Analysis | Against the full path | Peak memory | Difference |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Full path | 95,256 | – | 0.0136 | 2.41 | – | 0.57 GiB | – |
| Condensed, the panels as units | 95,256 | 36 condensed, 0 full | 0.0536 | 1.03 | 0.43 | 0.49 GiB | 1.5e-08 |
| Condensed, units cut by the solver | 95,256 | full path (1 unit) | 0.221 | 2.35 | 0.98 | 0.58 GiB | 0.0e+00 |
| Path chosen by the solver | 95,256 | full path (1 unit) | 0.227 | 2.36 | 0.98 | 0.58 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 95,256 | 36 condensed, 0 full | 0.0550 | 1.08 | 0.45 | 0.60 GiB | 1.5e-08 |
| Full path | 363,096 | – | 0.0325 | 5.18 | – | 2.14 GiB | – |
| Condensed, the panels as units | 363,096 | 36 condensed, 0 full | 0.154 | 4.16 | 0.80 | 1.61 GiB | 2.3e-07 |
| Condensed, units cut by the solver | 363,096 | 28 condensed, 0 full | 0.790 | 3.96 | 0.76 | 1.36 GiB | 7.1e-08 |
| Path chosen by the solver | 363,096 | 28 condensed, 0 full | 0.780 | 4.03 | 0.78 | 1.36 GiB | 7.1e-08 |
| Condensed, the panels as units, with a cache | 363,096 | 36 condensed, 0 full | 0.149 | 4.29 | 0.83 | 1.83 GiB | 2.3e-07 |
| Full path | 969,624 | – | 0.0760 | 12.3 | – | 5.46 GiB | – |
| Condensed, the panels as units | 969,624 | 36 condensed, 0 full | 0.307 | 12.7 | 1.03 | 3.76 GiB | 6.4e-07 |
| Condensed, units cut by the solver | 969,624 | 28 condensed, 0 full | 2.05 | 11.7 | 0.95 | 3.78 GiB | 1.0e-06 |
| Path chosen by the solver | 969,624 | 28 condensed, 0 full | 2.05 | 11.9 | 0.97 | 3.77 GiB | 1.0e-06 |
| Condensed, the panels as units, with a cache | 969,624 | 36 condensed, 0 full | 0.342 | 12.9 | 1.05 | 4.12 GiB | 6.4e-07 |

## Displacements asked on every grid point

| Path | DOF | Units | Model | Analysis | Against the full path | Peak memory | Difference |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Full path | 95,256 | – | 0.0124 | 2.34 | – | 0.59 GiB | – |
| Condensed, the panels as units | 95,256 | 36 condensed, 0 full | 0.0512 | 2.78 | 1.19 | 0.72 GiB | 1.5e-08 |
| Condensed, units cut by the solver | 95,256 | full path (1 unit) | 0.224 | 2.37 | 1.01 | 0.60 GiB | 0.0e+00 |
| Path chosen by the solver | 95,256 | full path (1 unit) | 0.225 | 2.40 | 1.02 | 0.60 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 95,256 | 36 condensed, 0 full | 0.0526 | 2.82 | 1.20 | 0.83 GiB | 1.5e-08 |
| Full path | 363,096 | – | 0.0331 | 5.28 | – | 2.25 GiB | – |
| Condensed, the panels as units | 363,096 | 36 condensed, 0 full | 0.150 | 6.93 | 1.31 | 2.65 GiB | 2.3e-07 |
| Condensed, units cut by the solver | 363,096 | 28 condensed, 0 full | 0.789 | 6.82 | 1.29 | 2.30 GiB | 7.1e-08 |
| Path chosen by the solver | 363,096 | full path (28 units) | 0.792 | 5.44 | 1.03 | 2.27 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 363,096 | 36 condensed, 0 full | 0.151 | 7.07 | 1.34 | 2.94 GiB | 2.3e-07 |
| Full path | 969,624 | – | 0.0784 | 12.5 | – | 5.77 GiB | – |
| Condensed, the panels as units | 969,624 | 36 condensed, 0 full | 0.325 | 17.5 | 1.40 | 6.43 GiB | 6.4e-07 |
| Condensed, units cut by the solver | 969,624 | 28 condensed, 0 full | 2.02 | 16.7 | 1.33 | 6.20 GiB | 1.0e-06 |
| Path chosen by the solver | 969,624 | full path (28 units) | 2.03 | 12.6 | 1.01 | 5.82 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 969,624 | 36 condensed, 0 full | 0.312 | 17.9 | 1.43 | 7.04 GiB | 6.4e-07 |

## What the solver chose

- 95,256 DOF, one-panel: the full path: the model is one unit with no connection: it is solved on the full path whatever the plan.
- 95,256 DOF, everywhere: the full path: the model is one unit with no connection: it is solved on the full path whatever the plan.
- 363,096 DOF, one-panel: the condensed path: the full path fits the memory budget (14 GB: 1.23 GB) and their estimated times are within PATH_TIME_MARGIN = 1.5 times of each other (full 8.93 s, condensed 10.5 s): the size decides, the model has 361620 DOFs, more than FULL_PATH_MAX_DOFS (100000); if its memory plan fits the budget.
- 363,096 DOF, everywhere: the full path: the full path fits the memory budget (14 GB: 1.23 GB) and the full path is estimated faster by more than PATH_TIME_MARGIN = 1.5 times (full 8.93 s, condensed 18.3 s).
- 969,624 DOF, one-panel: the condensed path: the full path fits the memory budget (14.1 GB: 3.58 GB) and their estimated times are within PATH_TIME_MARGIN = 1.5 times of each other (full 39 s, condensed 42.8 s): the size decides, the model has 967212 DOFs, more than FULL_PATH_MAX_DOFS (100000); if its memory plan fits the budget.
- 969,624 DOF, everywhere: the full path: the full path fits the memory budget (14.3 GB: 3.58 GB) and the full path is estimated faster by more than PATH_TIME_MARGIN = 1.5 times (full 39 s, condensed 76.8 s).

## Reanalysis after the thickness of one panel changed

| DOF | Outputs | First analysis | Analysis after the change | Units from the cache | Units condensed |
| ---: | --- | ---: | ---: | ---: | ---: |
| 95,256 | one-panel | 1.08 | 0.985 | 35 | 1 |
| 95,256 | everywhere | 2.82 | 2.74 | 35 | 1 |
| 363,096 | one-panel | 4.29 | 3.89 | 35 | 1 |
| 363,096 | everywhere | 7.07 | 7.01 | 35 | 1 |
| 969,624 | one-panel | 12.9 | 11.6 | 35 | 1 |
| 969,624 | everywhere | 17.9 | 17.7 | 35 | 1 |
