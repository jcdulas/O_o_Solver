# Solver scaling

Performance figures of O_o_Solver: the wall time and the peak memory of linear statics, normal modes and linear buckling against the number of degrees of freedom of a model, on one thread and on several threads of one machine.

- Machine: 12th Gen Intel(R) Core(TM) i5-12400F, 6 cores, 12 logical cores, 32 GiB of memory, Windows-11-10.0.26200-SP0.
- Software: oo-solver 0.3.0, oo-model 0.2.4, Python 3.13.3; element formulation: the solver's default. Note: the sources that follow version 0.3.0 (a development build of the package).
- Measured on 2026-12-03T18:48:12+00:00.

Times in seconds. *Read + snapshot*: reading the deck and building the solver's model (one thread). *1 thread*, *12 threads*: the wall time of the analysis. *Peak memory*: the peak resident memory of the process, 1 thread / 12 threads. *Check*: the relative difference from the model's reference value.

*Over budget*: the solver stopped the run with a message naming what it needed, because the factorisation needed more than the memory budget of the run, which is the memory free when the run starts (15.1 to 15.2 GB on this machine).

## Linear statics

| Model | DOF | Read + snapshot | 1 thread | 12 threads | Speed-up | Peak memory | Check |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Square plate, ShellQuad4 | 9,720 | 0.0256 | 0.0837 | 0.0559 | 1.50 | 83 MiB / 90 MiB | +0.14 % |
| Square plate, ShellQuad4 | 29,610 | 0.0345 | 0.254 | 0.143 | 1.77 | 147 MiB / 159 MiB | +0.08 % |
| Square plate, ShellQuad4 | 98,688 | 0.0591 | 0.976 | 0.414 | 2.36 | 395 MiB / 416 MiB | +0.06 % |
| Square plate, ShellQuad4 | 301,728 | 0.132 | 3.33 | 1.15 | 2.89 | 1.15 GiB / 1.18 GiB | +0.05 % |
| Square plate, ShellQuad4 | 1,000,008 | 0.410 | 13.8 | 4.37 | 3.17 | 3.96 GiB / 3.97 GiB | +0.05 % |
| Square plate, ShellQuad4 | 2,006,238 | 0.805 | 32.7 | 9.87 | 3.32 | 7.88 GiB / 7.89 GiB | +0.05 % |
| Cylinder, ShellQuad4 | 9,576 | 0.0250 | 0.0770 | 0.0511 | 1.51 | 80 MiB / 91 MiB | -0.10 % |
| Cylinder, ShellQuad4 | 29,884 | 0.0339 | 0.270 | 0.148 | 1.83 | 151 MiB / 160 MiB | -0.04 % |
| Cylinder, ShellQuad4 | 98,724 | 0.0594 | 0.977 | 0.411 | 2.38 | 402 MiB / 423 MiB | -0.02 % |
| Cylinder, ShellQuad4 | 299,772 | 0.139 | 3.48 | 1.18 | 2.95 | 1.15 GiB / 1.17 GiB | -0.01 % |
| Cylinder, ShellQuad4 | 999,844 | 0.420 | 14.5 | 4.52 | 3.21 | 3.97 GiB / 3.98 GiB | -0.01 % |
| Cylinder, ShellQuad4 | 2,003,968 | 0.844 | 34.3 | 10.1 | 3.41 | 7.76 GiB / 7.84 GiB | -0.01 % |
| Wing box, ShellQuad4 | 10,440 | 0.0251 | 0.0862 | 0.0537 | 1.60 | 87 MiB / 99 MiB | -0.29 % |
| Wing box, ShellQuad4 | 24,240 | 0.0298 | 0.203 | 0.102 | 1.98 | 146 MiB / 156 MiB | -0.26 % |
| Wing box, ShellQuad4 | 100,200 | 0.0585 | 0.953 | 0.375 | 2.54 | 491 MiB / 527 MiB | -0.23 % |
| Wing box, ShellQuad4 | 282,120 | 0.119 | 3.14 | 0.978 | 3.21 | 1.33 GiB / 1.36 GiB | -0.22 % |
| Wing box, ShellQuad4 | 1,028,400 | 0.398 | 15.2 | 4.27 | 3.57 | 4.78 GiB / 4.80 GiB | -0.22 % |
| Wing box, ShellQuad4 | 1,931,400 | 0.754 | 33.8 | 8.91 | 3.79 | 9.08 GiB / 9.11 GiB | -0.22 % |
| Block, SolidHexa | 10,752 | 0.0297 | 0.177 | 0.0779 | 2.28 | 125 MiB / 139 MiB | -0.99 % |
| Block, SolidHexa | 29,040 | 0.0474 | 0.589 | 0.225 | 2.62 | 310 MiB / 334 MiB | -0.92 % |
| Block, SolidHexa | 92,160 | 0.0981 | 2.85 | 0.914 | 3.12 | 1.11 GiB / 1.17 GiB | -0.88 % |
| Block, SolidHexa | 317,952 | 0.312 | 21.0 | 5.59 | 3.75 | 5.08 GiB / 5.19 GiB | -0.85 % |
| Block, SolidHexa | 999,600 | – | over budget | over budget | – | – / – | – |

- Square plate, ShellQuad4: centre deflection against Navier's thin-plate series.
- Cylinder, ShellQuad4: mean radial displacement at mid-length against the membrane value p R²/(E t).
- Wing box, ShellQuad4: mean tip deflection against Timoshenko beam theory (bending + shear of the webs).
- Block, SolidHexa: mean end deflection against Timoshenko beam theory (Cowper's shear coefficient).

## Normal modes (first 10)

| Model | DOF | Read + snapshot | 1 thread | 12 threads | Speed-up | Peak memory | Check |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Square plate, ShellQuad4 | 9,720 | 0.0242 | 0.294 | 0.275 | 1.07 | 103 MiB / 108 MiB | -0.12 % |
| Square plate, ShellQuad4 | 29,610 | 0.0323 | 0.811 | 0.577 | 1.41 | 201 MiB / 218 MiB | -0.06 % |
| Square plate, ShellQuad4 | 98,688 | 0.0547 | 3.05 | 1.43 | 2.13 | 573 MiB / 586 MiB | -0.04 % |
| Square plate, ShellQuad4 | 301,728 | 0.125 | 10.7 | 3.57 | 3.00 | 1.67 GiB / 1.70 GiB | -0.03 % |
| Square plate, ShellQuad4 | 1,000,008 | 0.382 | 43.8 | 13.9 | 3.16 | 5.60 GiB / 5.61 GiB | -0.03 % |
| Square plate, ShellQuad4 | 2,006,238 | 0.755 | 123 | 55.9 | 2.20 | 9.29 GiB / 9.31 GiB | -0.03 % |
| Cylinder, ShellQuad4 | 9,576 | 0.0240 | 0.264 | 0.237 | 1.11 | 99 MiB / 114 MiB | -0.04 % |
| Cylinder, ShellQuad4 | 29,884 | 0.0323 | 0.951 | 0.659 | 1.44 | 205 MiB / 221 MiB | -0.01 % |
| Cylinder, ShellQuad4 | 98,724 | 0.0585 | 4.23 | 2.08 | 2.03 | 572 MiB / 591 MiB | +0.01 % |
| Cylinder, ShellQuad4 | 299,772 | 0.134 | 12.0 | 4.15 | 2.89 | 1.69 GiB / 1.73 GiB | +0.01 % |
| Cylinder, ShellQuad4 | 999,844 | 0.398 | 58.8 | 20.0 | 2.94 | 5.56 GiB / 5.45 GiB | +0.01 % |
| Cylinder, ShellQuad4 | 2,003,968 | 0.785 | 117 | 52.1 | 2.25 | 9.42 GiB / 9.44 GiB | +0.01 % |
| Wing box, ShellQuad4 | 10,440 | 0.0247 | 0.357 | 0.338 | 1.05 | 110 MiB / 129 MiB | -0.57 % |
| Wing box, ShellQuad4 | 24,240 | 0.0299 | 0.858 | 0.630 | 1.36 | 198 MiB / 207 MiB | -0.59 % |
| Wing box, ShellQuad4 | 100,200 | 0.0590 | 4.23 | 2.13 | 1.98 | 722 MiB / 736 MiB | -0.60 % |
| Wing box, ShellQuad4 | 282,120 | 0.121 | 13.4 | 4.90 | 2.73 | 1.99 GiB / 2.03 GiB | -0.61 % |
| Wing box, ShellQuad4 | 1,028,400 | 0.406 | 61.5 | 20.8 | 2.96 | 7.03 GiB / 6.87 GiB | -0.61 % |
| Wing box, ShellQuad4 | 1,931,400 | 0.727 | 142 | 63.8 | 2.23 | 9.50 GiB / 9.52 GiB | -0.61 % |
| Block, SolidHexa | 10,752 | 0.0299 | 0.336 | 0.186 | 1.81 | 166 MiB / 173 MiB | +0.63 % |
| Block, SolidHexa | 29,040 | 0.0449 | 1.20 | 0.549 | 2.18 | 444 MiB / 469 MiB | +0.60 % |
| Block, SolidHexa | 92,160 | 0.103 | 6.55 | 2.33 | 2.81 | 1.60 GiB / 1.65 GiB | +0.58 % |
| Block, SolidHexa | 317,952 | 0.295 | 49.3 | 16.1 | 3.07 | 7.20 GiB / 7.03 GiB | +0.56 % |
| Block, SolidHexa | 999,600 | – | over budget | over budget | – | – / – | – |

- Square plate, ShellQuad4: first frequency against the thin-plate value π/a² √(D/ρt).
- Cylinder, ShellQuad4: first frequency against Sanders' shell theory (end diaphragms).
- Wing box, ShellQuad4: first frequency against a Timoshenko beam with the ribs' mass spread along the span.
- Block, SolidHexa: first frequency against a Timoshenko beam.

## Linear buckling (first factor)

| Model | DOF | Read + snapshot | 1 thread | 12 threads | Speed-up | Peak memory | Check |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Square plate, ShellQuad4 | 9,720 | 0.0255 | 0.258 | 0.168 | 1.54 | 100 MiB / 108 MiB | -0.08 % |
| Square plate, ShellQuad4 | 29,610 | 0.0334 | 0.846 | 0.418 | 2.03 | 195 MiB / 205 MiB | -0.07 % |
| Square plate, ShellQuad4 | 98,688 | 0.0562 | 3.18 | 1.25 | 2.54 | 549 MiB / 561 MiB | -0.06 % |
| Square plate, ShellQuad4 | 301,728 | 0.127 | 11.4 | 4.02 | 2.84 | 1.59 GiB / 1.61 GiB | -0.06 % |
| Square plate, ShellQuad4 | 1,000,008 | 0.382 | 48.3 | 15.8 | 3.06 | 5.33 GiB / 5.31 GiB | -0.06 % |
| Square plate, ShellQuad4 | 2,006,238 | 0.770 | 114 | 36.3 | 3.14 | 10.90 GiB / 10.94 GiB | -0.06 % |
| Cylinder, ShellQuad4 | 9,576 | 0.0238 | 0.511 | 0.422 | 1.21 | 98 MiB / 113 MiB | +3.09 % |
| Cylinder, ShellQuad4 | 29,884 | 0.0328 | 1.83 | 1.12 | 1.64 | 200 MiB / 209 MiB | +1.20 % |
| Cylinder, ShellQuad4 | 98,724 | 0.0582 | 6.84 | 3.28 | 2.08 | 546 MiB / 570 MiB | +0.53 % |
| Cylinder, ShellQuad4 | 299,772 | 0.136 | 23.4 | 10.0 | 2.34 | 1.60 GiB / 1.65 GiB | +0.35 % |
| Cylinder, ShellQuad4 | 999,844 | 0.392 | 92.6 | 37.4 | 2.48 | 5.29 GiB / 5.18 GiB | +0.28 % |
| Cylinder, ShellQuad4 | 2,003,968 | 0.766 | 206 | 80.8 | 2.56 | 10.80 GiB / 10.56 GiB | +0.26 % |
| Wing box, ShellQuad4 | 10,440 | 0.0258 | 0.430 | 0.307 | 1.40 | 110 MiB / 132 MiB | – |
| Wing box, ShellQuad4 | 24,240 | 0.0308 | 1.06 | 0.575 | 1.84 | 195 MiB / 202 MiB | – |
| Wing box, ShellQuad4 | 100,200 | 0.0594 | 5.07 | 2.32 | 2.19 | 695 MiB / 709 MiB | – |
| Wing box, ShellQuad4 | 282,120 | 0.122 | 16.6 | 6.65 | 2.50 | 1.92 GiB / 1.95 GiB | – |
| Wing box, ShellQuad4 | 1,028,400 | 0.399 | 85.1 | 32.1 | 2.65 | 6.76 GiB / 6.59 GiB | – |
| Wing box, ShellQuad4 | 1,931,400 | 0.751 | 162 | 70.8 | 2.29 | 9.80 GiB / 9.81 GiB | – |
| Block, SolidHexa | 10,752 | 0.0301 | 0.842 | 0.391 | 2.15 | 166 MiB / 175 MiB | +0.39 % |
| Block, SolidHexa | 29,040 | 0.0446 | 2.40 | 0.914 | 2.62 | 440 MiB / 464 MiB | +0.34 % |
| Block, SolidHexa | 92,160 | 0.0977 | 11.5 | 3.89 | 2.95 | 1.59 GiB / 1.63 GiB | +0.30 % |
| Block, SolidHexa | 317,952 | 0.300 | 77.2 | 23.6 | 3.27 | 7.15 GiB / 6.97 GiB | +0.28 % |
| Block, SolidHexa | 999,600 | – | over budget | over budget | – | – / – | – |

- Square plate, ShellQuad4: first factor against the thin-plate value 4π²D/(a² N).
- Cylinder, ShellQuad4: first factor against Sanders' shell theory (end diaphragms).
- Wing box, ShellQuad4: no reference (skin panel buckling between ribs and spars).
- Block, SolidHexa: first factor against the column with shear (Engesser).
