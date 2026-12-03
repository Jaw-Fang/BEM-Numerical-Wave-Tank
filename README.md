# BEM-Numerical-Wave-Tank

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24768129.svg)](https://doi.org/10.5281/zenodo.24768129)

Companion programs for the book

> Jaw-Fang Lee (李兆芳), *Boundary Element Simulation of Nonlinear Wave Generation and Moored Floating Structures*, 2026.

The programs compute second-order wavemaker theory and simulate wave generation in a two-dimensional flume and a three-dimensional basin with the boundary element method (BEM): linear and second-order time-domain BEM, fully nonlinear BEM, a moored floating body in a fully nonlinear flume, and a cable / membrane structure (membrane tube) in a numerical flume. Appendix A of the book describes every program; the parameters of every case in the book are listed in Appendix D.

本儲存庫為上述書籍的隨書程式。各程式的使用說明見書中附錄 A，各章案例的參數見附錄 D。

## Folders

| Folder | Programs | Language | Chapter |
|:---|:---|:---|:---:|
| [ch02_theory2d](ch02_theory2d) | so2.py; WM2ND module (wm2nd_mod.f90, wm2nd_main.f90, wm2nd.py) | Python, Fortran 90 | 2 |
| [ch03_wm2nd_td](ch03_wm2nd_td) | WM2ND_TD.FOR, MESHGEN2.FOR, mk3.py, ana3.py | Fortran 77, Python | 3 |
| [ch04_05_nlwm](ch04_05_nlwm) | NLWM_R2_2.FOR, wm2nd_mod.f90, slnpd_lapack.f; mk.py, mkcase.py, linfd.py, linmap.py, ana.py, ana2.py | Fortran 77, Python | 4, 5 |
| [ch06_07_theory3d](ch06_07_theory3d) | so3.py, so3m.py | Python | 6, 7 |
| [ch07_snaketd](ch07_snaketd) | SnakeTD.f90, SnakeTD2_R1.f90, lapack_mini.f90, bem7.py | Fortran 90, Python | 7 |
| [ch08_nl3d](ch08_nl3d) | NL3D.f90, nlbem3d.py, namelist cases | Fortran 90, Python | 8 |
| [ch09_nlwmfb](ch09_nlwmfb) | NLWM_FB.F90, wm2nd_mod.f90, nlwmfb.py, namelist cases | Fortran 90, Python | 9 |
| [ch10_alo](ch10_alo) | input examples for the cable / membrane FE program ALO (source not included) | — | 10 |
| [ch10_tube](ch10_tube) | membrane-tube numerical flume: bem2d.py, struct2d.py, tube.py, nwt.py, nwt2.py, FNPF/fnpf.py, ... | Python | 10 |

Each folder has its own README with the files, the compile commands and a short example. Folders named `expected` hold the output of the short examples, for comparison.

## Requirements

* **Fortran**: gfortran (tested with 13 and 14) or Intel Fortran (ifx). LAPACK / BLAS (OpenBLAS or MKL) is recommended for the programs that solve a dense system every time step (NLWM, NLWM_FB, NL3D, SnakeTD2_R1); NLWM and NLWM_FB also contain a built-in Gauss elimination, and SnakeTD2_R1 can be linked with the supplied `lapack_mini.f90`.
  * Windows: install MSYS2 (UCRT64) and run
    `pacman -S mingw-w64-ucrt-x86_64-gcc-fortran mingw-w64-ucrt-x86_64-openblas`
  * Linux: e.g. `sudo apt install gfortran liblapack-dev libopenblas-dev`
* **Python** 3.10 or later with NumPy and SciPy (Matplotlib for plots).

All source files are UTF-8 (some comments are in Chinese).

## Conventions

The programs follow the book: velocity **u** = −∇Φ, *z* upward with the still-water level at *z* = 0, flat bottom at *z* = −*h*, wavemaker at *x* = 0, waves travelling in +*x*. Inside the Fortran BEM codes the fundamental solution is ln(1/*r*) (not divided by 2π, free term π); the results are the same.

## Quick check

```
cd ch02_theory2d
gfortran -O2 wm2nd_mod.f90 wm2nd_main.f90 -o wm2nd
./wm2nd            # a1 = 0.104950, a2 bound = 0.005056, a2 free = 0.004024 (amplitudes, m)
```

## How to cite

Please cite the book. A citable archive of this repository (DOI) is provided through Zenodo; see the copyright page of the book and [CITATION.cff](CITATION.cff).

## License

[MIT](LICENSE) © 2026 Jaw-Fang Lee
