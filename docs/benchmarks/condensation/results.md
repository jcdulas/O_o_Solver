# Condensation benchmark

Performance figures of the condensed path of O_o_Solver against its full path: the wall time and the peak memory of linear statics on an assembly of 36 panels joined by fasteners, with one load case per panel, on one machine.

- Machine: 12th Gen Intel(R) Core(TM) i5-12400F, 6 cores, 12 logical cores, 32 GiB of memory, Windows-11-10.0.26200-SP0.
- Software: oo-solver 0.2.10, oo-model 0.2.4, Python 3.13.3; 12 threads. Note: the sources that follow version 0.2.10 (a development build of the package).
- Measured on 2026-12-01T14:41:56.894449+00:00.

Times in seconds. *Model*: building the solver's model from the deck, with its units when the solver cuts them. *Analysis*: the wall time of the analysis. *Against the full path*: the time of the analysis over that of the full path on the same model. *Peak memory*: the peak resident memory of the process. *Difference*: the largest difference of the displacements of the last panel from those of the full path, over the largest displacement.

## Displacements asked on one panel

| Path | DOF | Units | Model | Analysis | Against the full path | Peak memory | Difference |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Full path | 95,256 | – | 0.0163 | 2.68 | – | 0.91 GiB | – |
| Condensed, the panels as units | 95,256 | 36 condensed, 0 full | 0.0560 | 1.19 | 0.44 | 1.11 GiB | 4.3e-07 |
| Condensed, units cut by the solver | 95,256 | full path (1 unit) | 0.242 | 2.60 | 0.97 | 0.92 GiB | 0.0e+00 |
| Path chosen by the solver | 95,256 | full path (1 unit) | 0.244 | 2.65 | 0.99 | 0.92 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 95,256 | 36 condensed, 0 full | 0.0603 | 1.12 | 0.42 | 1.15 GiB | 4.3e-07 |
| Full path | 363,096 | – | 0.0311 | 5.37 | – | 3.02 GiB | – |
| Condensed, the panels as units | 363,096 | 36 condensed, 0 full | 0.147 | 4.24 | 0.79 | 2.58 GiB | 2.2e-06 |
| Condensed, units cut by the solver | 363,096 | 28 condensed, 0 full | 0.782 | 3.86 | 0.72 | 2.20 GiB | 1.2e-07 |
| Path chosen by the solver | 363,096 | 28 condensed, 0 full | 0.777 | 3.97 | 0.74 | 2.20 GiB | 1.2e-07 |
| Condensed, the panels as units, with a cache | 363,096 | 36 condensed, 0 full | 0.142 | 4.35 | 0.81 | 2.79 GiB | 2.2e-06 |
| Full path | 969,624 | – | 0.0798 | 12.3 | – | 6.32 GiB | – |
| Condensed, the panels as units | 969,624 | 36 condensed, 0 full | 0.319 | 13.0 | 1.06 | 4.67 GiB | 8.3e-06 |
| Condensed, units cut by the solver | 969,624 | 28 condensed, 0 full | 1.97 | 11.5 | 0.94 | 4.63 GiB | 6.5e-07 |
| Path chosen by the solver | 969,624 | full path (28 units) | 2.01 | 13.1 | 1.06 | 6.37 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 969,624 | 36 condensed, 0 full | 0.291 | 13.4 | 1.09 | 5.21 GiB | 8.3e-06 |

## Displacements asked on every grid point

| Path | DOF | Units | Model | Analysis | Against the full path | Peak memory | Difference |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Full path | 95,256 | – | 0.0127 | 2.39 | – | 0.92 GiB | – |
| Condensed, the panels as units | 95,256 | 36 condensed, 0 full | 0.0559 | 2.73 | 1.14 | 1.24 GiB | 4.3e-07 |
| Condensed, units cut by the solver | 95,256 | full path (1 unit) | 0.224 | 2.43 | 1.02 | 0.93 GiB | 0.0e+00 |
| Path chosen by the solver | 95,256 | full path (1 unit) | 0.222 | 2.31 | 0.97 | 0.93 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 95,256 | 36 condensed, 0 full | 0.0559 | 2.77 | 1.16 | 1.31 GiB | 4.3e-07 |
| Full path | 363,096 | – | 0.0314 | 5.28 | – | 3.07 GiB | – |
| Condensed, the panels as units | 363,096 | 36 condensed, 0 full | 0.145 | 6.98 | 1.32 | 3.62 GiB | 2.2e-06 |
| Condensed, units cut by the solver | 363,096 | 28 condensed, 0 full | 0.788 | 6.63 | 1.26 | 3.19 GiB | 1.2e-07 |
| Path chosen by the solver | 363,096 | full path (28 units) | 0.771 | 5.34 | 1.01 | 3.09 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 363,096 | 36 condensed, 0 full | 0.147 | 7.13 | 1.35 | 3.85 GiB | 2.2e-06 |
| Full path | 969,624 | – | 0.0894 | 12.1 | – | 6.47 GiB | – |
| Condensed, the panels as units | 969,624 | 36 condensed, 0 full | 0.326 | 18.0 | 1.49 | 7.56 GiB | 8.3e-06 |
| Condensed, units cut by the solver | 969,624 | 28 condensed, 0 full | 1.96 | 16.6 | 1.37 | 7.32 GiB | 6.5e-07 |
| Path chosen by the solver | 969,624 | full path (28 units) | 1.98 | 12.2 | 1.01 | 6.51 GiB | 0.0e+00 |
| Condensed, the panels as units, with a cache | 969,624 | 36 condensed, 0 full | 0.323 | 18.2 | 1.51 | 8.10 GiB | 8.3e-06 |

## What the solver chose

- 95,256 DOF, one-panel: the full path: the model is one unit with no connection: it is solved on the full path whatever the plan.
- 95,256 DOF, everywhere: the full path: the model is one unit with no connection: it is solved on the full path whatever the plan.
- 363,096 DOF, one-panel: the condensed path: the full path fits the memory budget (15.1 GB: 1.23 GB) and their estimated times are within PATH_TIME_MARGIN = 1.5 times of each other (full 8.93 s, condensed 12.4 s): the size decides, the model has 361620 DOFs, more than FULL_PATH_MAX_DOFS (100000); if its memory plan fits the budget.
- 363,096 DOF, everywhere: the full path: the full path fits the memory budget (15.1 GB: 1.23 GB) and the full path is estimated faster by more than PATH_TIME_MARGIN = 1.5 times (full 8.93 s, condensed 16.3 s).
- 969,624 DOF, one-panel: the full path: the full path fits the memory budget (15 GB: 3.58 GB) and the full path is estimated faster by more than PATH_TIME_MARGIN = 1.5 times (full 39 s, condensed 63 s).
- 969,624 DOF, everywhere: the full path: the full path fits the memory budget (15 GB: 3.58 GB) and the full path is estimated faster by more than PATH_TIME_MARGIN = 1.5 times (full 39 s, condensed 80 s).

## Reanalysis after the thickness of one panel changed

| DOF | Outputs | First analysis | Analysis after the change | Units from the cache | Units condensed |
| ---: | --- | ---: | ---: | ---: | ---: |
| 95,256 | one-panel | 1.12 | 1.06 | 35 | 1 |
| 95,256 | everywhere | 2.77 | 2.70 | 35 | 1 |
| 363,096 | one-panel | 4.35 | 3.97 | 35 | 1 |
| 363,096 | everywhere | 7.13 | 7.04 | 35 | 1 |
| 969,624 | one-panel | 13.4 | 12.2 | 35 | 1 |
| 969,624 | everywhere | 18.2 | 18.5 | 35 | 1 |
