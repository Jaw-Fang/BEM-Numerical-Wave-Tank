"""Second-harmonic analysis: BEM vs WM2ND, bound/free decomposition."""
import numpy as np, ana, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ch02_theory2d'))
from wm2nd import WM2
T, h, S = 4.0, 3.0, 0.2
w = 2*np.pi/T
TH = WM2(h, T, S, 2, 80)
K = TH.KF0


def theory(xs):
    E = np.array([TH.cmplx(x) for x in xs])
    return E[:, 0], E[:, 1]


def decomp(f, t0, t1, xmin=8.0, xmax=1e9, refl=True):
    d, xs = ana.load(f)
    mean, A = ana.harm(d, t0, t1, w)
    sel = (xs >= xmin) & (xs <= xmax)
    s1 = ana.sep1(xs[sel], A[0, sel], ana.kdisp(w, h))
    s2 = ana.sep2(xs[sel], A[1, sel], 2*s1['k'], K, refl)
    return dict(xs=xs, A=A, s1=s1, s2=s2, mean=mean)


if __name__ == '__main__':
    print('WM2ND: a1=%.5f a2bound=%.6f a2free=%.6f' % (abs(TH.ETA1FAR), abs(TH.ETA2B), abs(TH.ETA2F)))
    import sys
    f200 = sys.argv[1]   # dataf9.txt of the 200 m, T = 4 s case (Section 4.7)
    r = decomp(f200, 40, 56, refl=False)
    print('L200 t=40-56 : bound %.5f free %.5f  res %.4f' % (abs(r['s2']['b']), abs(r['s2']['f']), r['s2']['res']))
    r = decomp(f200, 40, 56, refl=True)
    print('L200 t=40-56 (+refl): bound %.5f free %.5f refl %.5f res %.4f' % (abs(r['s2']['b']), abs(r['s2']['f']), abs(r['s2']['r']), r['s2']['res']))
