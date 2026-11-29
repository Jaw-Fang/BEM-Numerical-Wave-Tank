# ch07_snaketd — 3-D time-domain BEM basin with a snake wavemaker (Chapter 7)

| File | Content |
|:---|:---|
| SnakeTD.f90 | linear |
| SnakeTD2_R1.f90 | linear + second-order perturbation, seam flux of segmented paddles (IYTERM = 1), second-order control X2 |
| lapack_mini.f90 | the LAPACK routines needed, for use without a LAPACK library |
| bem7.py | Python version of the same algorithm with a JSON input |
| examples/basin20x10.json | 20 m × 10 m basin, 6 paddles, θ = 20°, 20 s (about 3 s of CPU time) |

Image Green function (flat bottom), constant rectangular elements, one LU factorisation, RK4.

```
gfortran -O3 -fopenmp SnakeTD2_R1.f90 lapack_mini.f90 -o SnakeTD2_R1
gfortran -O3 -fopenmp SnakeTD2_R1.f90 -llapack -lblas -o SnakeTD2_R1
ifx /O3 /Qopenmp /Qmkl SnakeTD2_R1.f90
```

All parameters are in module SNAKEPAR (LX, LY, H, DX, NZ, NPAD, BPAD, YPAD0, TW, THETA, APAD, TRAMP, DT, TEND, gauges GXP/GYP, beach XD0, ALPHA, YDW); recompile after a change. X2RE, X2IM default to the theoretical value for T = 3 s, θ = 20°, APAD = 0.05 m (from so3m.py). The default 100 m × 30 m basin (N = 14 080) needs about 3.5 GB of memory.
Output: SNAKE2_LOG.TXT, SNAKE2_GAUGE1.DAT, SNAKE2_GAUGE2.DAT (η1, η2 at the gauges), SNAKE2_SNAP_xxx.DAT (x, y, η1, η2, η1+η2).

## bem7.py

```
python3 bem7.py examples/basin20x10.json        # -> basin20x10.npz
```

Keys: LX LY H DX NZ T A (paddle amplitude) npad b ypad0 theta (or lam) motion ('progressive' A sin(ωt−λy) or 'standing' A cos λy cos ωt) tend nt (steps per period) tramp order2 ycoef (1 with seam flux) X2 xd0 yd alpha na gx gy snap out.
The npz file holds the gauge time series, first and second harmonic complex amplitudes of the whole free surface and the snapshots.

中文說明：見書中附錄 A.7。
