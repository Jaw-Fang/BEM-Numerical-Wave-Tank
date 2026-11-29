# ch04_05_nlwm — fully nonlinear BEM flume NLWM R2.2 (Chapters 4, 5)

| File | Content |
|:---|:---|
| NLWM_R2_2.FOR | fully nonlinear 2-D flume, piston or flap wavemaker, numerical beach (IABS), second-order control (ICTRL) |
| wm2nd_mod.f90 | second-order theory module (same file as ch02_theory2d) |
| slnpd_lapack.f | replacement of subroutine SLNPD that calls LAPACK DGESV |
| mk.py | inserts array sizes, control parameters and gauge positions into NLWM_R2_2.FOR and compiles |
| mkcase.py | dataf.txt for a rectangular flume with a uniform mesh |
| ana.py, ana2.py | harmonic analysis, incident / reflected separation, bound / free second-harmonic decomposition |
| linfd.py, linmap.py | linear frequency-domain BEM of the flume with the beach (Section 5.3), design map of Table 5-3 / Fig. 5-3 |
| examples/dataf_T4_flap_200m.txt | T = 4 s, h = 3 m, flap, N = 736 |
| expected/dataf9_NDT60.txt | first 60 steps of that example (mk.py ... NDT=60) |

## Compile and run

```
gfortran -c wm2nd_mod.f90
gfortran -O3 NLWM_R2_2.FOR wm2nd_mod.o -o nlwm          # built-in Gauss elimination
./nlwm                                                  # needs dataf.txt in the working directory
```

For large N delete subroutine SLNPD from NLWM_R2_2.FOR and link `slnpd_lapack.f -llapack -lblas` (or `-lopenblas`). mk.py does all of this:

```
python3 mk.py run1 examples/dataf_T4_flap_200m.txt IABS=1 IDAMP=2 gauges=5,10,15,20
cd run1 ; ./nlwm
```

keys: IWM ICTRL IQUAD IABS ABSL ALPHA IDAMP NSMO NDT, gauges=x1,x2,... (or ng= dxg=), lp=0 (built-in solver), LIBS="-lopenblas". The array sizes are taken from dataf.txt.

## Control parameters (start of the main program)

| Parameter | Meaning | Default |
|:---|:---|:---:|
| IWM | 1 piston, 2 flap (hinged at the bottom) | 2 |
| NRAMP | start-up ramp (periods) | 1 |
| IRIGID | diagonal of H from the rigid-body mode (1) or π (0) | 0 |
| TOL, MAXIT | tolerance and maximum number of the geometry iteration | 1e-5, 100 |
| NSMO | five-point smoothing every NSMO steps; 0 none | 0 |
| XLW | free-surface length following the wavemaker horizontally (m) | 3 |
| ITHEO, NMTH | 1: second-order theory at the gauges (dataf9t.txt); number of modes | 1, 80 |
| ICTRL | 1: second-order paddle control (4-18), X2 from WM2ND (or x2.txt if present) | 0 |
| IQUAD | quadratic term of the dynamic condition: 1 implicit, 2 extrapolated | 1 |
| IABS, ABSL, ALPHA | numerical beach on/off; length / L; strength (5-2) | 1, 2, 1 |
| IDAMP | beach damping (Table 5-4): 0 ν(η, Φ), 1 Φ only, 2 ν(η−η̄), 3 η̄ averaged over one period | 2 |
| NG, XG | gauges (nearest free-surface node) | 4; 5, 10, 15, 20 m |

## Input dataf.txt

```
N  N1  N2  N3  N4          (5I5) total; paddle, free-surface, end-wall, bottom elements
IRBC                       (I5)  0
B1(1..N1)                  (10I5) paddle element numbers
B2(1..N2)                  (10I5) free-surface element numbers
X(i)  Y(i)   i = 1..N      (2F10.4) nodes: from (0,0) down the paddle, along the bottom, up the end wall, back along the free surface
HD  TT  S  GVT             (4F10.4) depth, period, paddle amplitude S = s0/2, gravity
NDT  DT  NOUT              (free format) steps, time step, profile output every NOUT steps
```

`python3 mkcase.py dir L dx nwall h T S dt tend nout` writes such a file.

## Output

dataf9.txt: t, paddle displacement, η at the gauges, change of the cross-sectional area (volume check); dataf9t.txt: second-order theory at the gauges; dataf2.txt: profiles; dataf6.txt: iteration log.
Post-processing: `python3 ana.py dataf9.txt T h t0 t1`, `python3 ana2.py dataf9.txt`.

中文說明：見書中附錄 A.5。
