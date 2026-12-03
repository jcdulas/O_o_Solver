# Condensation benchmark

Performance figures of the condensed path of O_o_Solver against its full path: the wall time and the peak memory of linear statics on an assembly of 36 panels joined by fasteners, with one load case per panel, on one machine.

- Machine: 12th Gen Intel(R) Core(TM) i5-12400F, 6 cores, 12 logical cores, 32 GiB of memory, Windows-11-10.0.26200-SP0.
- Software: oo-solver 0.3.0, oo-model 0.2.4, Python 3.13.3; 12 threads. Note: the sources that follow version 0.3.0 (a development build of the package).
- Measured on 2026-12-03T18:43:25.123944+00:00.

Times in seconds. *Model*: building the solver's model from the deck, with its units when the solver cuts them. *Analysis*: the wall time of the analysis. *Against the full path*: the time of the analysis over that of the full path on the same model. *Peak memory*: the peak resident memory of the process. *Difference*: the largest difference of the displacements of the last panel from those of the full path, over the largest displacement.

## Displacements asked on one panel

| Path | DOF | Units | Model | Analysis | Against the full path | Peak memory | Difference |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Full path | 95,256 | – | 0.0216 | 2.52 | – | 0.57 GiB | – |
| Condensed, the panels as units | 95,256 | 36 condensed, 0 full | 0.0534 | 1.07 | 0.42 | 0.49 GiB | 1.5e-08 |
| Condensed, units cut by the solver | 95,256 | full path (1 unit) | 0.237 | 2.36 | 0.94 | 0.58 GiB | 0.0e+00 |
| Path chosen by the solver | 95,256 | full path (1 unit) | 0.225 | 2.41 | 0.96 | 0.58 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 95,256 | 36 condensed, 0 full | 0.0528 | 1.08 | 0.43 | 0.59 GiB | 1.5e-08 |
| Full path | 363,096 | – | 0.0343 | 5.04 | – | 2.14 GiB | – |
| Condensed, the panels as units | 363,096 | 36 condensed, 0 full | 0.149 | 3.98 | 0.79 | 1.60 GiB | 2.3e-07 |
| Condensed, units cut by the solver | 363,096 | 28 condensed, 0 full | 0.766 | 3.82 | 0.76 | 1.37 GiB | 7.1e-08 |
| Path chosen by the solver | 363,096 | 28 condensed, 0 full | 0.761 | 3.90 | 0.77 | 1.36 GiB | 7.1e-08 |
| Condensed, the panels as units, with a cache | 363,096 | 36 condensed, 0 full | 0.159 | 4.14 | 0.82 | 1.81 GiB | 2.3e-07 |
| Full path | 969,624 | – | 0.0774 | 11.8 | – | 5.57 GiB | – |
| Condensed, the panels as units | 969,624 | 36 condensed, 0 full | 0.299 | 12.2 | 1.04 | 3.76 GiB | 6.4e-07 |
| Condensed, units cut by the solver | 969,624 | 28 condensed, 0 full | 1.95 | 11.4 | 0.96 | 3.78 GiB | 1.0e-06 |
| Path chosen by the solver | 969,624 | 28 condensed, 0 full | 1.93 | 11.5 | 0.98 | 3.78 GiB | 1.0e-06 |
| Condensed, the panels as units, with a cache | 969,624 | 36 condensed, 0 full | 0.286 | 12.7 | 1.08 | 4.12 GiB | 6.4e-07 |

## Displacements asked on every grid point

| Path | DOF | Units | Model | Analysis | Against the full path | Peak memory | Difference |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Full path | 95,256 | – | 0.0125 | 2.33 | – | 0.60 GiB | – |
| Condensed, the panels as units | 95,256 | 36 condensed, 0 full | 0.0515 | 2.72 | 1.17 | 0.72 GiB | 1.5e-08 |
| Condensed, units cut by the solver | 95,256 | full path (1 unit) | 0.219 | 2.31 | 0.99 | 0.61 GiB | 0.0e+00 |
| Path chosen by the solver | 95,256 | full path (1 unit) | 0.223 | 2.29 | 0.99 | 0.60 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 95,256 | 36 condensed, 0 full | 0.0536 | 2.76 | 1.19 | 0.84 GiB | 1.5e-08 |
| Full path | 363,096 | – | 0.0321 | 5.12 | – | 2.25 GiB | – |
| Condensed, the panels as units | 363,096 | 36 condensed, 0 full | 0.145 | 6.82 | 1.33 | 2.65 GiB | 2.3e-07 |
| Condensed, units cut by the solver | 363,096 | 28 condensed, 0 full | 0.778 | 6.68 | 1.30 | 2.29 GiB | 7.1e-08 |
| Path chosen by the solver | 363,096 | full path (28 units) | 0.773 | 5.32 | 1.04 | 2.27 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 363,096 | 36 condensed, 0 full | 0.200 | 6.96 | 1.36 | 2.88 GiB | 2.3e-07 |
| Full path | 969,624 | – | 0.0806 | 12.1 | – | 5.84 GiB | – |
| Condensed, the panels as units | 969,624 | 36 condensed, 0 full | 0.311 | 17.2 | 1.42 | 6.43 GiB | 6.4e-07 |
| Condensed, units cut by the solver | 969,624 | 28 condensed, 0 full | 1.94 | 16.5 | 1.37 | 6.20 GiB | 1.0e-06 |
| Path chosen by the solver | 969,624 | full path (28 units) | 1.91 | 12.4 | 1.03 | 5.90 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 969,624 | 36 condensed, 0 full | 0.303 | 17.6 | 1.46 | 7.05 GiB | 6.4e-07 |

## What the solver chose

- 95,256 DOF, one-panel: the full path: the model is one unit with no connection: it is solved on the full path whatever the plan.
- 95,256 DOF, everywhere: the full path: the model is one unit with no connection: it is solved on the full path whatever the plan.
- 363,096 DOF, one-panel: the condensed path: the full path fits the memory budget (15.3 GB: 2.06 GB) and their estimated times are within PATH_TIME_MARGIN = 1.5 times of each other (full 8.93 s, condensed 10.5 s): the size decides, the model has 361620 DOFs, more than FULL_PATH_MAX_DOFS (100000); if its memory plan fits the budget.
- 363,096 DOF, everywhere: the full path: the full path fits the memory budget (15.3 GB: 2.18 GB) and the full path is estimated faster by more than PATH_TIME_MARGIN = 1.5 times (full 8.93 s, condensed 18.3 s).
- 969,624 DOF, one-panel: the condensed path: the full path fits the memory budget (15.3 GB: 5.79 GB) and their estimated times are within PATH_TIME_MARGIN = 1.5 times of each other (full 39 s, condensed 42.8 s): the size decides, the model has 967212 DOFs, more than FULL_PATH_MAX_DOFS (100000); if its memory plan fits the budget.
- 969,624 DOF, everywhere: the full path: the full path fits the memory budget (15.3 GB: 6.11 GB) and the full path is estimated faster by more than PATH_TIME_MARGIN = 1.5 times (full 39 s, condensed 76.8 s).

## Reanalysis after the thickness of one panel changed

| DOF | Outputs | First analysis | Analysis after the change | Units from the cache | Units condensed |
| ---: | --- | ---: | ---: | ---: | ---: |
| 95,256 | one-panel | 1.08 | 0.985 | 35 | 1 |
| 95,256 | everywhere | 2.76 | 2.84 | 35 | 1 |
| 363,096 | one-panel | 4.14 | 3.72 | 35 | 1 |
| 363,096 | everywhere | 6.96 | 6.98 | 35 | 1 |
| 969,624 | one-panel | 12.7 | 11.4 | 35 | 1 |
| 969,624 | everywhere | 17.6 | 17.5 | 35 | 1 |
