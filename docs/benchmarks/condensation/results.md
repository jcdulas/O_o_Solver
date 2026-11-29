# Condensation benchmark

Performance figures of the condensed path of O_o_Solver against its full path: the wall time and the peak memory of linear statics on an assembly of 36 panels joined by fasteners, with one load case per panel, on one machine.

- Machine: 12th Gen Intel(R) Core(TM) i5-12400F, 6 cores, 12 logical cores, 32 GiB of memory, Windows-11-10.0.26200-SP0.
- Software: oo-solver 0.2.8, oo-model 0.2.4, Python 3.13.3; 12 threads. Note: the sources that follow version 0.2.8 (a development build of the package).
- Measured on 2026-11-28T22:44:30.171456+00:00.

Times in seconds. *Model*: building the solver's model from the deck, with its units when the solver cuts them. *Analysis*: the wall time of the analysis. *Against the full path*: the time of the analysis over that of the full path on the same model. *Peak memory*: the peak resident memory of the process. *Difference*: the largest difference of the displacements of the last panel from those of the full path, over the largest displacement.

## Displacements asked on one panel

| Path | DOF | Units | Model | Analysis | Against the full path | Peak memory | Difference |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Full path | 95,256 | – | 0.0182 | 2.77 | – | 0.57 GiB | – |
| Condensed, the panels as units | 95,256 | 36 condensed, 0 full | 0.0693 | 1.54 | 0.56 | 0.54 GiB | 4.3e-07 |
| Condensed, units cut by the solver | 95,256 | full path (1 unit) | 0.247 | 2.83 | 1.02 | 0.58 GiB | 0.0e+00 |
| Path chosen by the solver | 95,256 | full path (1 unit) | 0.276 | 2.73 | 0.99 | 0.58 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 95,256 | 36 condensed, 0 full | 0.0532 | 1.33 | 0.48 | 0.58 GiB | 4.3e-07 |
| Full path | 363,096 | – | 0.0315 | 5.13 | – | 2.14 GiB | – |
| Condensed, the panels as units | 363,096 | 36 condensed, 0 full | 0.143 | 5.21 | 1.02 | 1.79 GiB | 2.2e-06 |
| Condensed, units cut by the solver | 363,096 | 4 condensed, 0 full | 0.859 | 4.23 | 0.83 | 1.29 GiB | 1.0e-07 |
| Path chosen by the solver | 363,096 | 4 condensed, 0 full | 0.766 | 4.24 | 0.83 | 1.30 GiB | 1.0e-07 |
| Condensed, the panels as units, with a cache | 363,096 | 36 condensed, 0 full | 0.146 | 5.19 | 1.01 | 1.97 GiB | 2.2e-06 |
| Full path | 969,624 | – | 0.0732 | 11.8 | – | 5.67 GiB | – |
| Condensed, the panels as units | 969,624 | 36 condensed, 0 full | 0.347 | 15.8 | 1.34 | 4.08 GiB | 8.3e-06 |
| Condensed, units cut by the solver | 969,624 | 16 condensed, 0 full | 2.24 | 12.3 | 1.05 | 3.81 GiB | 9.6e-07 |
| Path chosen by the solver | 969,624 | 16 condensed, 0 full | 2.02 | 12.3 | 1.04 | 3.81 GiB | 9.6e-07 |
| Condensed, the panels as units, with a cache | 969,624 | 36 condensed, 0 full | 0.293 | 15.9 | 1.34 | 4.57 GiB | 8.3e-06 |

## Displacements asked on every grid point

| Path | DOF | Units | Model | Analysis | Against the full path | Peak memory | Difference |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Full path | 95,256 | – | 0.0133 | 2.42 | – | 0.59 GiB | – |
| Condensed, the panels as units | 95,256 | 36 condensed, 0 full | 0.0503 | 3.08 | 1.28 | 0.78 GiB | 4.3e-07 |
| Condensed, units cut by the solver | 95,256 | full path (1 unit) | 0.222 | 2.49 | 1.03 | 0.60 GiB | 0.0e+00 |
| Path chosen by the solver | 95,256 | full path (1 unit) | 0.223 | 2.44 | 1.01 | 0.60 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 95,256 | 36 condensed, 0 full | 0.0525 | 3.07 | 1.27 | 0.82 GiB | 4.3e-07 |
| Full path | 363,096 | – | 0.0381 | 5.15 | – | 2.25 GiB | – |
| Condensed, the panels as units | 363,096 | 36 condensed, 0 full | 0.146 | 7.95 | 1.54 | 2.86 GiB | 2.2e-06 |
| Condensed, units cut by the solver | 363,096 | 4 condensed, 0 full | 0.774 | 7.85 | 1.53 | 2.02 GiB | 1.0e-07 |
| Path chosen by the solver | 363,096 | full path (4 units) | 0.772 | 5.40 | 1.05 | 2.27 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 363,096 | 36 condensed, 0 full | 0.144 | 7.96 | 1.55 | 3.04 GiB | 2.2e-06 |
| Full path | 969,624 | – | 0.0882 | 11.9 | – | 5.95 GiB | – |
| Condensed, the panels as units | 969,624 | 36 condensed, 0 full | 0.320 | 21.2 | 1.79 | 6.94 GiB | 8.3e-06 |
| Condensed, units cut by the solver | 969,624 | 16 condensed, 0 full | 2.10 | 18.4 | 1.55 | 6.11 GiB | 9.6e-07 |
| Path chosen by the solver | 969,624 | full path (16 units) | 2.05 | 12.8 | 1.08 | 6.00 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 969,624 | 36 condensed, 0 full | 0.333 | 21.1 | 1.78 | 7.43 GiB | 8.3e-06 |

## What the solver chose

- 95,256 DOF, one-panel: the full path: the model is one unit with no connection: it is solved on the full path whatever the plan.
- 95,256 DOF, everywhere: the full path: the model is one unit with no connection: it is solved on the full path whatever the plan.
- 363,096 DOF, one-panel: the condensed path: the full path fits the memory budget (16.4 GB: 1.23 GB) and their estimated times are within PATH_TIME_MARGIN = 1.5 times of each other (full 8.93 s, condensed 12.1 s): the size decides, the model has 361620 DOFs, more than FULL_PATH_MAX_DOFS (100000); if its memory plan fits the budget.
- 363,096 DOF, everywhere: the full path: the full path fits the memory budget (16.4 GB: 1.23 GB) and the full path is estimated faster by more than PATH_TIME_MARGIN = 1.5 times (full 8.93 s, condensed 18.1 s).
- 969,624 DOF, one-panel: the condensed path: the full path fits the memory budget (16.4 GB: 3.58 GB) and their estimated times are within PATH_TIME_MARGIN = 1.5 times of each other (full 39 s, condensed 56.5 s): the size decides, the model has 967212 DOFs, more than FULL_PATH_MAX_DOFS (100000); if its memory plan fits the budget.
- 969,624 DOF, everywhere: the full path: the full path fits the memory budget (16.4 GB: 3.58 GB) and the full path is estimated faster by more than PATH_TIME_MARGIN = 1.5 times (full 39 s, condensed 79 s).

## Reanalysis after the thickness of one panel changed

| DOF | Outputs | First analysis | Analysis after the change | Units from the cache | Units condensed |
| ---: | --- | ---: | ---: | ---: | ---: |
| 95,256 | one-panel | 1.33 | 1.28 | 35 | 1 |
| 95,256 | everywhere | 3.07 | 2.92 | 35 | 1 |
| 363,096 | one-panel | 5.19 | 4.71 | 35 | 1 |
| 363,096 | everywhere | 7.96 | 7.74 | 35 | 1 |
| 969,624 | one-panel | 15.9 | 14.6 | 35 | 1 |
| 969,624 | everywhere | 21.1 | 21.1 | 35 | 1 |
