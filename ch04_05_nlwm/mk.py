"""mk.py rundir dataf.txt key=val ...
Copy dataf.txt to rundir, insert the control parameters and the gauge positions into
NLWM_R2_2.FOR (array sizes taken from dataf.txt), and compile the executable rundir/nlwm.

keys : IWM ICTRL IQUAD IABS ABSL ALPHA IDAMP NSMO NDT
       gauges=x1,x2,...      or   ng=...  dxg=...   (gauges at dxg, 2*dxg, ...)
       lp=1 (default) solve with LAPACK DGESV (slnpd_lapack.f, -llapack -lblas);
       lp=0 use the built-in Gauss elimination
       LIBS="-lopenblas"     linker flags for LAPACK (default "-llapack -lblas")
example: python3 mk.py run1 examples/dataf_T4_flap_200m.txt IABS=0 gauges=5,10,15,20
         cd run1 ; ./nlwm
The compiler is gfortran unless FC is set in the environment."""
import sys, os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
FC = os.environ.get('FC', 'gfortran')
d, fin = sys.argv[1], sys.argv[2]; kv = dict(a.split('=', 1) for a in sys.argv[3:])
os.makedirs(d, exist_ok=True)
L = open(fin).read().split('\n')
N, N1, N2, N3, N4 = [int(L[0][5*i:5*i+5]) for i in range(5)]
if 'NDT' in kv:                       # line after "HD TT S G": NDT DT NOUT
    i = [k for k in range(len(L)) if len(L[k]) >= 40 and k > N][0]
    t = L[i+1]; L[i+1] = '%5d' % int(kv['NDT'])+t[5:]
open(os.path.join(d, 'dataf.txt'), 'w').write('\n'.join(L))
src = open(os.path.join(HERE, 'NLWM_R2_2.FOR')).read()
xs = [float(v) for v in kv['gauges'].split(',')] if 'gauges' in kv else \
     ([float(kv['dxg'])*(k+1) for k in range(int(kv['ng']))] if 'ng' in kv else [5., 10., 15., 20.])
ng = len(xs)
old = 'PARAMETER(NT1=737,NT=736,NF=360,NS=8,NGMAX=20)'; assert old in src
src = src.replace(old, 'PARAMETER(NT1=%d,NT=%d,NF=%d,NS=%d,NGMAX=%d)' % (N+1, N, N2, max(N1, N3), max(ng, 1)))
old = "      NG=4\n      XG(1)=5.D0\n      XG(2)=10.D0\n      XG(3)=15.D0\n      XG(4)=20.D0\n"; assert old in src
src = src.replace(old, "      NG=%d\n" % ng+''.join("      XG(%d)=%.4fD0\n" % (k+1, x) for k, x in enumerate(xs)))
for key, default in [('IWM', '2'), ('ICTRL', '0'), ('IQUAD', '1'), ('IABS', '1'), ('NSMO', '0'), ('IDAMP', '2')]:
    if key in kv:
        s = "      %s=%s\n" % (key, default); assert s in src, key
        src = src.replace(s, "      %s=%s\n" % (key, kv[key]), 1)
for key, default in [('ABSL', '2.D0'), ('ALPHA', '1.D0')]:
    if key in kv:
        s = "      %s=%s\n" % (key, default); assert s in src, key
        src = src.replace(s, "      %s=%sD0\n" % (key, kv[key]), 1)
extra = []
if kv.get('lp', '1') == '1':
    a = src.index('C-SUB SLNPD'); b = src.index('C-SUB OUTPUT'); src = src[:a]+src[b:]
    extra = [os.path.join(HERE, 'slnpd_lapack.f')]+kv.get('LIBS', '-llapack -lblas').split()
open(os.path.join(d, 'src.f'), 'w').write(src)
mod = os.path.join(d, 'wm2nd_mod.o')
r = subprocess.run([FC, '-O3', '-c', os.path.join(HERE, 'wm2nd_mod.f90'), '-o', mod, '-J', d], capture_output=True, text=True)
if r.returncode: print(r.stderr[-1500:]); sys.exit(1)
r = subprocess.run([FC, '-O3', '-w', '-I', d, os.path.join(d, 'src.f'), mod]+extra+['-o', os.path.join(d, 'nlwm')], capture_output=True, text=True)
print(d, 'N =', N, ' NG =', ng, ' compile return code', r.returncode, r.stderr[-1500:])
