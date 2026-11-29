"""mk3.py rundir key=val ...  : build dataf.txt (graded mesh like MESHGEN2, full precision) and compile WM2ND_TD.FOR
example: python3 mk3.py run_G6 XL=50 HD=1 NX=800 NV=40 RG=1.1 T=2 S=0.02 NPER=100 IWM=1
then: cd run_G6 ; ./wm   (FC=compiler name may be given in the environment, default gfortran)
keys: XL HD NX NV RG T S NPER(steps/period) NSTEP TRAMP TW1 TW2 GAUGES(comma) IWM X2R X2I NOUT"""
import sys, os, subprocess, numpy as np
d = sys.argv[1]; kv = dict(a.split('=') for a in sys.argv[2:])
f = lambda k, dflt: float(kv.get(k, dflt))
XL, HD = f('XL', 50), f('HD', 1); NX, NV = int(f('NX', 800)), int(f('NV', 40)); RG = f('RG', 1.1)
T, S = f('T', 2), f('S', 0.02); NPER = int(f('NPER', 100)); DT = T/NPER
NSTEP = int(f('NSTEP', 21*NPER)); TRAMP = f('TRAMP', 3); TW1, TW2 = f('TW1', 16*T), f('TW2', 21*T)
G = [float(x) for x in kv.get('GAUGES', '1,3,5,8,12,16').split(',')]
IWM = int(f('IWM', 1)); X2R, X2I = f('X2R', 0), f('X2I', 0); NOUT = int(f('NOUT', 100000))
DX, DY = XL/NX, HD/NV
xs = [0.0]
if RG > 1 and DY < DX:
    sz = DY
    while sz < DX and xs[-1]+sz < XL:
        xs.append(xs[-1]+sz); sz *= RG
ng = len(xs)-1
nu = max(1, round((XL-xs[ng])/DX)); dxu = (XL-xs[ng])/nu
xs += [xs[ng]+i*dxu for i in range(1, nu+1)]; xs[-1] = XL
NH = len(xs)-1; N = 2*(NH+NV)
os.makedirs(d, exist_ok=True)
L = []
L.append('%5d%5d%5d%5d%5d' % (N, NV, NH, NV, NH)); L.append('%5d' % 0)
def i5(v): return [''.join('%5d' % x for x in v[i:i+10]) for i in range(0, len(v), 10)]
L += i5([2*NH+NV+i for i in range(1, NV+1)]); L += i5([NH+NV+i for i in range(1, NH+1)])
for i in range(1, NH+1): L.append('%.12f %.12f' % (xs[i-1], -HD))
for i in range(1, NV+1): L.append('%.12f %.12f' % (XL, -HD+(i-1)*DY))
for i in range(1, NH+1): L.append('%.12f %.12f' % (xs[NH-i+1], 0.0))
for i in range(1, NV+1): L.append('%.12f %.12f' % (0.0, -(i-1)*DY))
L.append('%.12f %.12f %.12f 9.81' % (HD, T, S)); L.append('%d %.14e %d' % (NSTEP, DT, NOUT))
L.append('%.6f %.10f %.10f' % (TRAMP, TW1, TW2)); L.append('%d' % len(G)); L.append(' '.join('%.6f' % x for x in G))
L.append('%d %.14e %.14e' % (IWM, X2R, X2I))
open(d+'/dataf.txt', 'w').write('\n'.join(L)+'\n')
nt = N+10; nf = NH+10; ns = NV+10
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'WM2ND_TD.FOR'), encoding='utf-8').read()
src = src.replace('PARAMETER(NT1=1701,NT=1700,NF=820,NS=100,NG=20)', 'PARAMETER(NT1=%d,NT=%d,NF=%d,NS=%d,NG=20)' % (nt+1, nt, nf, ns))
src = src.replace('PARAMETER(NFW=1000)', 'PARAMETER(NFW=%d)' % max(nf, ns))
open(d+'/wm.f', 'w', encoding='utf-8').write(src)
r = subprocess.run([os.environ.get('FC', 'gfortran'), '-O2', '-std=legacy', '-o', os.path.join(d, 'wm'), os.path.join(d, 'wm.f')], capture_output=True, text=True)
if r.returncode: print(r.stderr[-2000:]); sys.exit(1)
open(d+'/info.txt', 'w').write(repr(dict(kv=kv, N=N, NH=NH, NG=ng, DX=DX, DY=DY, DXU=dxu, DT=DT)))
print(d, 'N', N, 'NH', NH, 'graded', ng, 'dxu %.4f' % dxu)
