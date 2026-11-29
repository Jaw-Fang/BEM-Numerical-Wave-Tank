"""Analysis of NLWM dataf9.txt:  harmonic amplitudes, incident/reflected separation,
second-harmonic decomposition (bound 2k / free K / reflected free)."""
import numpy as np
from scipy.optimize import minimize_scalar
G = 9.81


def load(f):
    d = np.loadtxt(f, comments='#')
    xs = np.array(open(f).readline().split('=')[1].split(), float)
    return d, xs


def harm(d, t0, t1, w, nh=3):
    """complex amplitudes A_n(x) with eta = sum Re{A_n exp(-i n w t)}  (A = a + i b)"""
    m = (d[:, 0] >= t0-1e-9) & (d[:, 0] <= t1+1e-9); t = d[m, 0]
    cols = [np.ones_like(t)]
    for n in range(1, nh+1): cols += [np.cos(n*w*t), np.sin(n*w*t)]
    A = np.column_stack(cols)
    c = np.linalg.lstsq(A, d[m][:, 2:-1], rcond=None)[0]
    return c[0], np.array([c[2*n-1]+1j*c[2*n] for n in range(1, nh+1)])   # mean, (nh, ngauge)


def kdisp(w, h):
    k = w*w/G
    for _ in range(200): k = w*w/G/np.tanh(k*h)
    return k


def sep1(x, A1, k0):
    """A1(x) = aI e^{ikx} + aR e^{-ikx};  k fitted within +-4% of linear k0"""
    def fit(k):
        M = np.column_stack([np.exp(1j*k*x), np.exp(-1j*k*x)])
        c, *_ = np.linalg.lstsq(M, A1, rcond=None)
        return c, np.linalg.norm(M@c-A1)
    r = minimize_scalar(lambda k: fit(k)[1], bounds=(0.96*k0, 1.04*k0), method='bounded', options={'xatol': 1e-7})
    c, res = fit(r.x)
    return dict(k=r.x, aI=abs(c[0]), aR=abs(c[1]), Kr=abs(c[1])/abs(c[0]), res=res/np.linalg.norm(A1))


def sep2(x, A2, kb, K, refl=True):
    """A2(x) = b e^{i kb x} + f e^{iKx} (+ r e^{-iKx})"""
    cols = [np.exp(1j*kb*x), np.exp(1j*K*x)] + ([np.exp(-1j*K*x)] if refl else [])
    M = np.column_stack(cols)
    c, *_ = np.linalg.lstsq(M, A2, rcond=None)
    return dict(b=c[0], f=c[1], r=(c[2] if refl else 0), res=np.linalg.norm(M@c-A2)/np.linalg.norm(A2))


def analyse(f, T, h, t0, t1, xmin=6.0, xmax=1e9):
    d, xs = load(f); w = 2*np.pi/T
    mean, A = harm(d, t0, t1, w)
    sel = (xs >= xmin) & (xs <= xmax)
    s1 = sep1(xs[sel], A[0, sel], kdisp(w, h))
    H = 2*np.abs(A[0])                     # local first-harmonic wave height
    Hs = H[sel]
    return dict(xs=xs, A=A, mean=mean, s1=s1, Hvar=(Hs.max()-Hs.min())/(Hs.max()+Hs.min()),
                Hmean=Hs.mean(), area=d[-1, -1], t=d[:, 0], d=d)


if __name__ == '__main__':
    import sys
    # usage: python3 ana.py dataf9.txt T h t0 t1
    f, T, h, t0, t1 = sys.argv[1], *map(float, sys.argv[2:6])
    for c in (f,):
        if True:
            r = analyse(c, T, h, t0, t1)
            s = r['s1']
            print(f"{c:20s} t={t0}-{t1}: Kr={s['Kr']:.4f} aI={s['aI']:.4f} k/k0={s['k']/kdisp(2*np.pi/T,h):.4f} res={s['res']:.4f}  H var=±{100*r['Hvar']:.2f}%")
