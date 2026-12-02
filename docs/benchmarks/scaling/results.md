# Solver scaling

Performance figures of O_o_Solver: the wall time and the peak memory of linear statics, normal modes and linear buckling against the number of degrees of freedom of a model, on one thread and on several threads of one machine.

- Machine: 12th Gen Intel(R) Core(TM) i5-12400F, 6 cores, 12 logical cores, 32 GiB of memory, Windows-11-10.0.26200-SP0.
- Software: oo-solver 0.2.12, oo-model 0.2.4, Python 3.13.3; element formulation: the solver's default. Note: the sources that follow version 0.2.12 (a development build of the package); the six runs of the block of a million degrees of freedom measured again on 2026-12-02.
- Measured on 2026-12-01T19:51:05+00:00.

Times in seconds. *Read + snapshot*: reading the deck and building the solver's model (one thread). *1 thread*, *12 threads*: the wall time of the analysis. *Peak memory*: the peak resident memory of the process, 1 thread / 12 threads. *Check*: the relative difference from the model's reference value.

*Over budget*: the solver stopped the run with a message naming what it needed, because the factorisation needed more than the memory budget of the run, which is the memory free when the run starts (15.6 to 15.7 GB on this machine).

## Linear statics

| Model | DOF | Read + snapshot | 1 thread | 12 threads | Speed-up | Peak memory | Check |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Square plate, ShellQuad4 | 9,720 | 0.0277 | 0.0802 | 0.0556 | 1.44 | 85 MiB / 91 MiB | +0.14 % |
| Square plate, ShellQuad4 | 29,610 | 0.0357 | 0.280 | 0.147 | 1.91 | 155 MiB / 168 MiB | +0.08 % |
| Square plate, ShellQuad4 | 98,688 | 0.0599 | 1.03 | 0.416 | 2.48 | 425 MiB / 445 MiB | +0.06 % |
| Square plate, ShellQuad4 | 301,728 | 0.138 | 3.44 | 1.20 | 2.87 | 1.24 GiB / 1.27 GiB | +0.05 % |
| Square plate, ShellQuad4 | 1,000,008 | 0.417 | 14.0 | 4.27 | 3.29 | 4.08 GiB / 4.11 GiB | +0.05 % |
| Square plate, ShellQuad4 | 2,006,238 | 0.825 | 32.2 | 9.68 | 3.33 | 8.49 GiB / 8.50 GiB | +0.05 % |
| Cylinder, ShellQuad4 | 9,576 | 0.0253 | 0.0778 | 0.0534 | 1.46 | 82 MiB / 93 MiB | -0.10 % |
| Cylinder, ShellQuad4 | 29,884 | 0.0325 | 0.276 | 0.145 | 1.90 | 161 MiB / 169 MiB | -0.04 % |
| Cylinder, ShellQuad4 | 98,724 | 0.0583 | 0.986 | 0.405 | 2.44 | 432 MiB / 461 MiB | -0.02 % |
| Cylinder, ShellQuad4 | 299,772 | 0.134 | 3.42 | 1.18 | 2.89 | 1.24 GiB / 1.26 GiB | -0.01 % |
| Cylinder, ShellQuad4 | 999,844 | 0.487 | 14.3 | 4.49 | 3.19 | 4.07 GiB / 4.12 GiB | -0.01 % |
| Cylinder, ShellQuad4 | 2,003,968 | 0.813 | 33.5 | 9.87 | 3.39 | 8.37 GiB / 8.45 GiB | -0.01 % |
| Wing box, ShellQuad4 | 10,440 | 0.0242 | 0.0841 | 0.0555 | 1.52 | 91 MiB / 102 MiB | -0.29 % |
| Wing box, ShellQuad4 | 24,240 | 0.0291 | 0.210 | 0.103 | 2.04 | 154 MiB / 163 MiB | -0.26 % |
| Wing box, ShellQuad4 | 100,200 | 0.0564 | 0.956 | 0.361 | 2.65 | 522 MiB / 545 MiB | -0.23 % |
| Wing box, ShellQuad4 | 282,120 | 0.118 | 3.11 | 0.961 | 3.24 | 1.42 GiB / 1.45 GiB | -0.22 % |
| Wing box, ShellQuad4 | 1,028,400 | 0.411 | 15.1 | 4.14 | 3.65 | 5.09 GiB / 5.10 GiB | -0.22 % |
| Wing box, ShellQuad4 | 1,931,400 | 0.723 | 33.3 | 8.70 | 3.83 | 9.67 GiB / 9.69 GiB | -0.22 % |
| Block, SolidHexa | 10,752 | 0.0309 | 0.182 | 0.0764 | 2.38 | 129 MiB / 144 MiB | -0.99 % |
| Block, SolidHexa | 29,040 | 0.0458 | 0.603 | 0.225 | 2.68 | 321 MiB / 343 MiB | -0.92 % |
| Block, SolidHexa | 92,160 | 0.0964 | 2.85 | 0.867 | 3.29 | 1.15 GiB / 1.20 GiB | -0.88 % |
| Block, SolidHexa | 317,952 | 0.299 | 20.2 | 5.15 | 3.93 | 5.20 GiB / 5.31 GiB | -0.85 % |
| Block, SolidHexa | 999,600 | – | over budget | over budget | – | – / – | – |

- Square plate, ShellQuad4: centre deflection against Navier's thin-plate series.
- Cylinder, ShellQuad4: mean radial displacement at mid-length against the membrane value p R²/(E t).
- Wing box, ShellQuad4: mean tip deflection against Timoshenko beam theory (bending + shear of the webs).
- Block, SolidHexa: mean end deflection against Timoshenko beam theory (Cowper's shear coefficient).

## Normal modes (first 10)

| Model | DOF | Read + snapshot | 1 thread | 12 threads | Speed-up | Peak memory | Check |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Square plate, ShellQuad4 | 9,720 | 0.0238 | 0.293 | 0.278 | 1.05 | 110 MiB / 118 MiB | -0.12 % |
| Square plate, ShellQuad4 | 29,610 | 0.0323 | 0.807 | 0.579 | 1.39 | 229 MiB / 243 MiB | -0.06 % |
| Square plate, ShellQuad4 | 98,688 | 0.0551 | 3.02 | 1.42 | 2.12 | 667 MiB / 681 MiB | -0.04 % |
| Square plate, ShellQuad4 | 301,728 | 0.125 | 10.6 | 3.61 | 2.94 | 1.95 GiB / 1.98 GiB | -0.03 % |
| Square plate, ShellQuad4 | 1,000,008 | 0.380 | 43.4 | 13.7 | 3.16 | 6.51 GiB / 6.52 GiB | -0.03 % |
| Square plate, ShellQuad4 | 2,006,238 | 0.793 | 121 | 52.7 | 2.29 | 11.16 GiB / 11.18 GiB | -0.03 % |
| Cylinder, ShellQuad4 | 9,576 | 0.0244 | 0.264 | 0.243 | 1.09 | 109 MiB / 125 MiB | -0.04 % |
| Cylinder, ShellQuad4 | 29,884 | 0.0318 | 0.927 | 0.665 | 1.39 | 233 MiB / 248 MiB | -0.01 % |
| Cylinder, ShellQuad4 | 98,724 | 0.0570 | 4.29 | 2.07 | 2.07 | 665 MiB / 688 MiB | +0.01 % |
| Cylinder, ShellQuad4 | 299,772 | 0.135 | 12.1 | 4.30 | 2.82 | 1.96 GiB / 2.00 GiB | +0.01 % |
| Cylinder, ShellQuad4 | 999,844 | 0.428 | 57.4 | 19.6 | 2.93 | 6.47 GiB / 6.38 GiB | +0.01 % |
| Cylinder, ShellQuad4 | 2,003,968 | 0.758 | 115 | 50.2 | 2.28 | 11.28 GiB / 11.30 GiB | +0.01 % |
| Wing box, ShellQuad4 | 10,440 | 0.0242 | 0.357 | 0.333 | 1.07 | 121 MiB / 139 MiB | -0.57 % |
| Wing box, ShellQuad4 | 24,240 | 0.0302 | 0.864 | 0.636 | 1.36 | 223 MiB / 234 MiB | -0.59 % |
| Wing box, ShellQuad4 | 100,200 | 0.0573 | 4.21 | 2.13 | 1.98 | 820 MiB / 830 MiB | -0.60 % |
| Wing box, ShellQuad4 | 282,120 | 0.120 | 13.2 | 4.84 | 2.72 | 2.26 GiB / 2.29 GiB | -0.61 % |
| Wing box, ShellQuad4 | 1,028,400 | 0.411 | 60.7 | 20.3 | 2.99 | 7.98 GiB / 7.80 GiB | -0.61 % |
| Wing box, ShellQuad4 | 1,931,400 | 0.802 | 142 | 61.6 | 2.30 | 11.31 GiB / 11.33 GiB | -0.61 % |
| Block, SolidHexa | 10,752 | 0.0297 | 0.333 | 0.188 | 1.77 | 178 MiB / 187 MiB | +0.63 % |
| Block, SolidHexa | 29,040 | 0.0442 | 1.20 | 0.529 | 2.27 | 479 MiB / 506 MiB | +0.60 % |
| Block, SolidHexa | 92,160 | 0.0972 | 6.45 | 2.30 | 2.81 | 1.72 GiB / 1.78 GiB | +0.58 % |
| Block, SolidHexa | 317,952 | 0.300 | 48.3 | 15.6 | 3.10 | 7.60 GiB / 7.42 GiB | +0.56 % |
| Block, SolidHexa | 999,600 | – | over budget | over budget | – | – / – | – |

- Square plate, ShellQuad4: first frequency against the thin-plate value π/a² √(D/ρt).
- Cylinder, ShellQuad4: first frequency against Sanders' shell theory (end diaphragms).
- Wing box, ShellQuad4: first frequency against a Timoshenko beam with the ribs' mass spread along the span.
- Block, SolidHexa: first frequency against a Timoshenko beam.

## Linear buckling (first factor)

| Model | DOF | Read + snapshot | 1 thread | 12 threads | Speed-up | Peak memory | Check |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Square plate, ShellQuad4 | 9,720 | 0.0234 | 0.266 | 0.178 | 1.49 | 106 MiB / 113 MiB | -0.08 % |
| Square plate, ShellQuad4 | 29,610 | 0.0328 | 0.877 | 0.450 | 1.95 | 215 MiB / 228 MiB | -0.07 % |
| Square plate, ShellQuad4 | 98,688 | 0.0572 | 3.25 | 1.33 | 2.44 | 620 MiB / 628 MiB | -0.06 % |
| Square plate, ShellQuad4 | 301,728 | 0.124 | 11.6 | 4.16 | 2.78 | 1.80 GiB / 1.83 GiB | -0.06 % |
| Square plate, ShellQuad4 | 1,000,008 | 0.381 | 59.3 | 15.7 | 3.78 | 6.02 GiB / 6.03 GiB | -0.06 % |
| Square plate, ShellQuad4 | 2,006,238 | 0.772 | 115 | 50.2 | 2.29 | 10.17 GiB / 10.18 GiB | -0.06 % |
| Cylinder, ShellQuad4 | 9,576 | 0.0239 | 0.538 | 0.455 | 1.18 | 104 MiB / 118 MiB | +3.09 % |
| Cylinder, ShellQuad4 | 29,884 | 0.0329 | 1.87 | 1.20 | 1.56 | 218 MiB / 232 MiB | +1.20 % |
| Cylinder, ShellQuad4 | 98,724 | 0.0577 | 6.85 | 3.44 | 1.99 | 616 MiB / 637 MiB | +0.53 % |
| Cylinder, ShellQuad4 | 299,772 | 0.129 | 23.1 | 10.3 | 2.23 | 1.81 GiB / 1.85 GiB | +0.35 % |
| Cylinder, ShellQuad4 | 999,844 | 0.387 | 89.9 | 36.6 | 2.46 | 5.97 GiB / 5.88 GiB | +0.28 % |
| Cylinder, ShellQuad4 | 2,003,968 | 0.794 | 211 | 94.0 | 2.24 | 10.28 GiB / 10.30 GiB | +0.26 % |
| Wing box, ShellQuad4 | 10,440 | 0.0243 | 0.438 | 0.337 | 1.30 | 117 MiB / 140 MiB | – |
| Wing box, ShellQuad4 | 24,240 | 0.0305 | 1.12 | 0.640 | 1.75 | 212 MiB / 224 MiB | – |
| Wing box, ShellQuad4 | 100,200 | 0.0572 | 5.20 | 2.46 | 2.12 | 770 MiB / 785 MiB | – |
| Wing box, ShellQuad4 | 282,120 | 0.122 | 16.7 | 6.77 | 2.47 | 2.12 GiB / 2.16 GiB | – |
| Wing box, ShellQuad4 | 1,028,400 | 0.417 | 85.2 | 33.2 | 2.57 | 7.47 GiB / 7.33 GiB | – |
| Wing box, ShellQuad4 | 1,931,400 | 0.777 | 167 | 73.5 | 2.27 | 10.50 GiB / 10.51 GiB | – |
| Block, SolidHexa | 10,752 | 0.0292 | 0.814 | 0.386 | 2.11 | 165 MiB / 176 MiB | +0.39 % |
| Block, SolidHexa | 29,040 | 0.0457 | 2.34 | 0.869 | 2.69 | 441 MiB / 465 MiB | +0.34 % |
| Block, SolidHexa | 92,160 | 0.100 | 11.2 | 3.55 | 3.15 | 1.60 GiB / 1.64 GiB | +0.30 % |
| Block, SolidHexa | 317,952 | 0.297 | 74.8 | 21.9 | 3.42 | 7.17 GiB / 7.01 GiB | +0.28 % |
| Block, SolidHexa | 999,600 | – | over budget | over budget | – | – / – | – |

- Square plate, ShellQuad4: first factor against the thin-plate value 4π²D/(a² N).
- Cylinder, ShellQuad4: first factor against Sanders' shell theory (end diaphragms).
- Wing box, ShellQuad4: no reference (skin panel buckling between ribs and spars).
- Block, SolidHexa: first factor against the column with shear (Engesser).
