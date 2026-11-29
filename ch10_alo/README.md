# ch10_alo — input examples for the cable / membrane program ALO (Chapter 10)

ALO is the nonlinear finite-element program for cable and membrane structures of

> Lo, A., 1982. Nonlinear dynamic analysis of cable and membrane structures. Ph.D. dissertation, Oregon State University, Corvallis, OR.

**The ALO source code is not included in this repository.** Only the input files of the book's examples are given, so that readers who have the program can reproduce the results of Chapter 10. The input cards are described in the dissertation.

Notes (Section 10.5 of the book):
* compile with `gfortran -std=legacy -O1 -fno-automatic -finit-local-zero -w`; the last two options are needed (local variables keep their values and start from zero, as with the original compiler);
* copy an input file to PUTIN and run the program; results are written to PUTOUT;
* set the first I2 field of the element card to 1 to print element tensions;
* with KODSOL = 3, 4 gravity is input as nodal point loads;
* dynamic runs: first KODSOL = 1 for the static equilibrium, then copy the final nodal displacements of PUTOUT into the initial-displacement cards of KODSOL = 4 (IGSFLG = 1); in the step4 files below this has already been done.

| Input file | Content | Section |
|:---|:---|:---:|
| CABW_PUTIN.txt | initial shape of a cable under its own weight, compared with the elastic catenary | 10.6 |
| Ex8_step1, Ex8_step4 | Lo (1982) Example 8: release of a single-point moored buoy | 10.7 |
| A_buoy_step1, A_buoy_step4 | Case A: submerged buoy on a single line | 10.8 |
| B_catenary_step1, B_catenary_step4 | Case B: catenary fixed at both ends | 10.9 |
| Ex9_step1, Ex9_step4, Ex9_eigen | Lo (1982) Example 9: submerged liquid-filled membrane tube (statics, waves, natural frequencies) | 10.10 |

中文說明：本資料夾只放輸入範例與說明，不含 ALO 原始程式。見書中第 10 章 10.5 節與附錄 A.10。
