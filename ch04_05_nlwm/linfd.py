"""Linear frequency-domain BEM of the flume with the numerical beach (same G,H analytic
integrals and midpoint collocation as NLWM).  e^{-iwt}, u=+grad phi.
  damped FS:   (d/dt+nu) eta = phi_z ,  (d/dt+nu) phi = -g eta
            => phi_z = (w + i nu)^2 / g * phi ,  eta = phi_z/(nu - i w)
  flap:  xi = Re{X f(z) e^{-iwt}},  X=-S (BEM convention), outward normal -x: q = i w X f
"""
import numpy as np
G = 9.81


def geom(L, dx, nw, h):
    nf = int(round(L/dx)); pts = []
    for i in range(nw): pts.append((0.0, -h*i/nw))
    for i in range(nf): pts.append((L*i/nf, -h))
    for i in range(nw): pts.append((L, -h+h*i/nw))
    for i in range(nf): pts.append((L-L*i/nf, 0.0))
    P = np.array(pts); X = np.r_[P[:, 0], P[0, 0]]; Y = np.r_[P[:, 1], P[0, 1]]
    kind = np.r_[np.zeros(nw), np.ones(nf), 2*np.ones(nw), 3*np.ones(nf)].astype(int)  # 0 paddle 1 bottom 2 wall 3 FS
    return X, Y, kind


def fmat(X, Y):
    N = len(X)-1
    XM = (X[:-1]+X[1:])/2; YM = (Y[:-1]+Y[1:])/2
    xp = XM[:, None]; yp = YM[:, None]
    x1 = X[None, :-1]; y1 = Y[None, :-1]; x2 = X[None, 1:]; y2 = Y[None, 1:]
    SL = np.sqrt((x2-x1)**2+(y2-y1)**2); tx = (x2-x1)/SL; ty = (y2-y1)/SL
    s1 = (x1-xp)*tx+(y1-yp)*ty; s2 = (x2-xp)*tx+(y2-yp)*ty
    d = ((x1-xp)*(y2-yp)-(x2-xp)*(y1-yp))/SL
    big = np.abs(d) > 1e-12*SL; dd = np.where(big, d, 1.0)
    with np.errstate(divide='ignore', invalid='ignore'):
        Hm = np.where(big, -(np.arctan(s2/dd)-np.arctan(s1/dd)), 0.0)
        FG = lambda s: 0.5*s*np.log(s*s+dd*dd)-s+dd*np.arctan(s/dd)
        FG0 = lambda s: np.where(s != 0, s*np.log(np.abs(np.where(s != 0, s, 1.0)))-s, 0.0)
        Gm = np.where(big, -(FG(s2)-FG(s1)), -(FG0(s2)-FG0(s1)))
    i = np.arange(N); ax = (X[1:]-X[:-1])/2; ay = (Y[1:]-Y[:-1])/2; sr = np.sqrt(ax*ax+ay*ay)
    Gm[i, i] = 2*sr*(np.log(1/sr)+1); Hm[i, i] = np.pi
    return Gm, Hm, XM, YM


SIGN = None


def calib():
    """sign s in  Hm phi = s Gm q  (test with phi=x+2y on a box)"""
    X, Y, kind = geom(10, 0.25, 12, 3.0)
    Gm, Hm, XM, YM = fmat(X, Y)
    nx = (Y[1:]-Y[:-1]); ny = -(X[1:]-X[:-1]); ln = np.hypot(nx, ny); nx /= ln; ny /= ln   # normal for this ordering
    phi = XM+2*YM; q = nx+2*ny
    r1 = np.linalg.norm(Hm@phi-Gm@q); r2 = np.linalg.norm(Hm@phi+Gm@q)
    # also check which normal orientation is outward: FS normal should be +y
    fs = kind == 3
    return (1 if r1 < r2 else -1), min(r1, r2)/np.linalg.norm(Hm@phi), ny[fs].mean()


def solve(T, h, S, L, dx, absl, alpha, nw=8, iwm=2, Ltank_from_wall=True):
    w = 2*np.pi/T
    k = w*w/G
    for _ in range(300): k = w*w/G/np.tanh(k*h)
    WL = 2*np.pi/k
    X, Y, kind = geom(L, dx, nw, h)
    Gm, Hm, XM, YM = fmat(X, Y)
    XD0 = L-absl*WL
    nu = np.where((kind == 3) & (XM > XD0), alpha*w*((XM-XD0)/(L-XD0))**2, 0.0)
    a = np.where(kind == 3, (w+1j*nu)**2/G, 0.0)
    f = (YM+h)/h if iwm == 2 else np.ones_like(YM)
    b = np.where(kind == 0, 1j*w*(-S)*f, 0.0)
    s = SIGN
    M = Hm-s*Gm*a[None, :]
    phi = np.linalg.solve(M.astype(complex), s*Gm@b)
    fs = kind == 3
    eta = a[fs]*phi[fs]/(nu[fs]-1j*w)
    return XM[fs][::-1], eta[::-1], k, WL, XD0


SIGN, rel, nyfs = calib()

if __name__ == '__main__':
    print('sign', SIGN, 'rel residual', rel, 'FS normal y', nyfs)
    import ana
    for absl, al in ((2, 0.0), (2, 1.0), (1, 0.5), (1, 1), (1, 2)):
        x, e, k, WL, XD0 = solve(4.0, 3.0, 0.2, 100.0, 100/360, absl, al)
        m = (x > 6) & (x < 30)
        s1 = ana.sep1(x[m], e[m], k)
        print(f'ABSL={absl} ALPHA={al}: aI={s1["aI"]:.5f}  Kr={s1["Kr"]:.4f}  k/k0={s1["k"]/k:.4f}')
