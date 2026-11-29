# ch03_wm2nd_td — linear and second-order time-domain BEM flume (Chapter 3)

| File | Content |
|:---|:---|
| WM2ND_TD.FOR | first- and second-order perturbation problems in the still-water domain, one LU factorisation for both orders; piston or flap, optional second-order control X2 |
| MESHGEN2.FOR, mesh.in | mesh generator (graded mesh) writing dataf.txt |
| mk3.py | writes dataf.txt (same graded mesh, full precision), sets the array sizes in WM2ND_TD.FOR and compiles it |
| ana3.py | fits bound and free second harmonics to dataf11.txt (Eq. 3-12) |

```
gfortran -O2 -std=legacy WM2ND_TD.FOR -o wm2nd_td          # array sizes in the PARAMETER statement
gfortran -O2 -std=legacy MESHGEN2.FOR -o meshgen && ./meshgen   # mesh.in -> dataf.txt
```

or, in one step,

```
python3 mk3.py run_G6 XL=50 HD=1 NX=800 NV=40 RG=1.1 T=2 S=0.02 NPER=100 IWM=1
cd run_G6 ; ./wm
```

keys of mk3.py: XL HD NX NV RG T S NPER (steps per period) NSTEP TRAM IWM; the compiler is taken from the environment variable FC (default gfortran).

mesh.in:

```
XL  HD  NX  NV  RG       flume length, depth, horizontal and vertical element numbers, grading ratio
TT  S   GVT              period, paddle amplitude S = s0/2, gravity
NDT DT  NOUT             number of steps, time step, profile output every NOUT steps
TRAMP TW1 TW2            ramp (periods), harmonic analysis window TW1 < t <= TW2
NHIST                    number of gauges
XHIST(1) ... XHIST(NHIST)
```

An optional last line of dataf.txt gives IWM X2R X2I (1 piston / 2 flap; real and imaginary parts of X2 in m).
Output: dataf9.txt, dataf10.txt (η1, η2 at the gauges); dataf11.txt (harmonic analysis of every free-surface element); dataf2.txt (listing and profiles); dataf12.txt, dataf13.txt (paddle forcing terms, Section 3.4).

中文說明：見書中附錄 A.4。
