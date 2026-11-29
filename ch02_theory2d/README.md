# ch02_theory2d — second-order wavemaker theory in a flume (Chapter 2)

| File | Content |
|:---|:---|
| so2.py | eigenfunction solution with analytic depth integrals: first order, bound and free second harmonics, set-down, return current, second-order control X2 |
| wm2nd_mod.f90 | module WM2ND, an independent implementation of the same theory (used by NLWM and NLWM_FB) |
| wm2nd_main.f90, wm2nd.inp | stand-alone driver and its input |
| wm2nd.py | Python port of wm2nd_mod.f90 (same results to all printed digits) |
| expected/ | output of the example below |

## so2.py

```python
from so2 import Wavemaker2
w = Wavemaker2(h=3.0, T=4.0, s0=0.4, kind='flap', N=160)   # s0 = stroke; kind = 'piston' or 'flap'
print(w.A1, abs(w.A2B), abs(w.A2F), abs(w.X2opt))
eta1 = w.eta1(x); eta2 = w.eta2(x)                          # complex amplitudes, time factor e^{-iωt}
```

Book values (Tables 2-1, 2-2): a1 = 104.95 mm, |a2B| = 5.056 mm, |a2F| = 4.027 mm, |X2| = 2.969 mm. The free wave converges like 1/N; Section 2.8 extrapolates N and 2N.

## WM2ND

```
gfortran -O2 wm2nd_mod.f90 wm2nd_main.f90 -o wm2nd
./wm2nd                      # reads wm2nd.inp
```

wm2nd.inp (free format): (1) H T S IWM NMODE (S = s0/2, IWM 1 piston / 2 flap); (2) X1 X2 DX of the amplitude profile; (3) NG and the NG gauge positions; (4) T1 T2 DTOUT of the time series.
Output: wm2nd_out.txt (far-field a1, bound and free a2, beat length, X2, and a1(x), a2(x) with phases), wm2nd_ts.txt (steady-state η1+η2 at the gauges).
With NMODE = 80 the example gives a1 = 0.104950, a2 bound = 0.005056, a2 free = 0.004024, |X2| = 0.0029668 m.

中文說明：見書中附錄 A.3。
