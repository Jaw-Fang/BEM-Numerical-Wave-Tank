# ch10_tube — membrane-tube numerical flume (Chapter 10, Section 10.11)

| File | Content |
|:---|:---|
| bem2d.py | 2-D constant-element BEM, analytic integrals |
| struct2d.py | two-node tension-only elements, lumped masses, depth-dependent internal pressure, static equilibrium and tangent stiffness |
| tube.py, flumecase.py | membrane ring, top cable and 60° legs; Lo Example 9 Froude-scaled (λ = 5.08) to the h = 3 m flume |
| nwt.py | linear time-domain flume with generation / absorption zones; modes flex, rigid, fixed, empty, lo |
| nwt2.py | interior liquid by an interior BEM, constant cross-section, Newmark integration |
| runcase2.py, runcase3.py | period sweeps of the linear flume |
| anal.py | harmonic analysis, group velocity |
| FNPF/fnpf.py, FNPF/runfn.py | fully nonlinear flume coupled with the tube |

```
python3 runcase3.py part npart          # e.g. 0 4 ... 3 4 in parallel; results in res3/*.json, npz3/*.npz
cd FNPF ; python3 runfn.py D T flex|rigid H dtfac=80     # results in resF/, npzF/
```

D tube diameter, T period, H wave height, Δt = T/dtfac. A deformable-tube linear case takes about 1.5–3.5 min, a fully nonlinear case about 25–30 min.
In the json files: surge, heave, roll = |ξ|/a and |ξ3|/(ka); deform = r.m.s. normal deformation / a; Tleg = leg tension amplitude / a; Kr, Kt reflection and transmission; wn the lowest three wet natural frequencies.

中文說明：見書中附錄 A.11。
