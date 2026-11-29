# ch08_nl3d — 3-D fully nonlinear BEM wave basin (Chapter 8)

| File | Content |
|:---|:---|
| NL3D.f90 | constant panels on bilinear quadrilaterals, image bottom, semi-Lagrangian free surface, RK4, segmented piston paddles at the mean position with Taylor correction, ν(η−η̄) beach |
| nlbem3d.py | Python version (class Basin) |
| case_basin05.nml, case_basin025.nml, case_flume025.nml | cases of Table 8-1 |
| case_test025.nml | 10 steps only, to estimate the time per step |
| build_intel.bat | Windows, Intel Fortran + MKL |
| expected/ | output of case_test025.nml |

```
gfortran -O3 -march=native -fopenmp NL3D.f90 -o NL3D -lopenblas
./NL3D case_basin05.nml
```

With the reference BLAS (`-llapack -lblas`) case_test025 (N = 4 160) takes about 9 s per step; OpenBLAS or MKL is much faster.

## Input (namelist &basin)

| Variable | Meaning | Default |
|:---|:---|:---:|
| Lx, Wy, h | basin length, width, depth (m) | 20, 10, 1 |
| nx, ny, nz | free-surface cells in x, y; vertical layers on the walls | 40, 20, 4 |
| Tp, Sstk | period (s); paddle amplitude S = s0/2 (m) | 2, 0.05 |
| theta_deg | wave direction (snake phase) | 20 |
| seg_y0, seg_y1 | paddle extent; negative = full width | −1, −1 |
| xd, alpha | beach start (m); strength | 14, 1 |
| ramp | start-up ramp (periods) | 3 |
| dt, tend | time step, end time (s) | 0.05, 30 |
| paddle_corr, damp2, seam | Taylor correction (8-27); ν(η−η̄) beach; seam flux (8-29) | 1, 1, 1 |
| save_every, ngauge, gx, gy, out | snapshot interval; gauges; output prefix | |

Output: out_log.txt, out_gauges.dat, out_etac.dat (η along y = W/2 every step), out_snap.dat (η field every save_every steps, ny rows × nx columns).

中文說明：見書中附錄 A.8。
