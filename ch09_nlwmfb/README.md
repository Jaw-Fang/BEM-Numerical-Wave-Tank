# ch09_nlwmfb — moored floating body in a fully nonlinear flume (Chapter 9)

| File | Content |
|:---|:---|
| NLWM_FB.F90 | NLWM R2.2 flume + 3-DOF rectangular body, tension-only moorings (optional chain Morison force), active absorption, second-order control |
| wm2nd_mod.f90 | second-order theory module (same file as ch02_theory2d) |
| nlwmfb.py | Python prototype |
| examples/*.nml, zero_target.txt | target_T4 (empty flume), moored_T4, forced_heave_T4, decay_heave |
| expected/ | decay_heave.nml with TEND = 3 s |

```
gfortran -c wm2nd_mod.f90
gfortran -O3 -fno-realloc-lhs -cpp NLWM_FB.F90 wm2nd_mod.o -o nlwmfb
gfortran -O3 -fno-realloc-lhs -cpp -DLAPACK NLWM_FB.F90 wm2nd_mod.o -llapack -lblas -o nlwmfb
./nlwmfb moored_T4.nml
```

The mesh is generated from the namelists (&FLUME, &BODY, &MOOR, &ABSORB; Table A-4 of the book).
Active absorption needs a target surface elevation, so each condition is run twice: (1) without the body (target_T4.nml, IBODY = 0), which writes eta_m.txt; (2) with the body (moored_T4.nml), TARGET pointing to that eta_m.txt. Both runs must have the same free-surface mesh near the paddle. Forced heave and free decay use zero_target.txt.
Output in OUTDIR: dataf9.txt, body.txt (t, XG, ZG, rotation, velocities, pressure forces, line tensions, Morison forces, iterations), paddle.txt, eta_m.txt.

中文說明：見書中附錄 A.9。
