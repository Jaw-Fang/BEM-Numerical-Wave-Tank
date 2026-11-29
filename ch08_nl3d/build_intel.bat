@echo off
rem Compile NL3D.f90 with Intel Fortran (ifx) + MKL (parallel) + OpenMP
call "C:\Program Files (x86)\Intel\oneAPI\setvars.bat" intel64 >nul
cd /d "%~dp0"
ifx /O3 /Qmkl:parallel /Qopenmp NL3D.f90 /Fe:NL3D.exe
if errorlevel 1 (echo === compile FAILED ===) else (echo === NL3D.exe OK ===)
pause
