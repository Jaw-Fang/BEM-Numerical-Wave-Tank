"""
Second-order directional (oblique / snake) wavemaker theory in a basin (Book 3, Ch.6).
Generalizes so2.py (Ch.2) to a paddle motion  xi1 = Re{ (s0/2) f(z) exp(i(lam*y - w t)) },  lam = K sin(theta).
Conventions: u = -grad Phi, z up, paddle at x = 0, waves -> +x; eigenfunctions Z_n = cos k_n(z+h)/cos k_n h.
x-decay rates  kap_n = sqrt(k_n^2 + lam^2)  (kap_0 = -i K cos(theta)),  2w free modes kap2_l = sqrt(k2_l^2 + 4 lam^2).
Second-order paddle condition (3D):  -Phi2_x = xi2_t + xi1 Phi1_xx - xi1_y Phi1_y - xi1_z Phi1_z   at x = 0.
"""
import numpy as np, sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ch02_theory2d'))
from so2 import roots, Ic, Is, I1, Icc, Isc, I1cc, g

def kap_of(k, lam):
    """x-decay rate with outgoing/decaying branch"""
    k = np.asarray(k, complex); out = np.sqrt(k**2 + lam**2 + 0j)
    # progressive (k^2 negative real): choose -i*sqrt(K^2-lam^2) if K>lam, else +real decay
    out = np.where(out.real < -1e-14, -out, out)
    prog = np.abs(out.real) < 1e-12
    out = np.where(prog & (out.imag > 0), -out, out)
    return out

class Directional2:
    def __init__(self, h, T, s0, theta_deg=0.0, kind='flap', N=80, M=None, X2=0.0, terms='full'):
        self.h, self.T, self.s0, self.kind, self.N = h, T, s0, kind, N
        w = self.w = 2*np.pi/T; self.varpi = w*w/g; vp = self.varpi
        M = M or N
        k = self.k = roots(w, h, N); self.K = -k[0].imag
        self.theta = np.radians(theta_deg); lam = self.lam = self.K*np.sin(self.theta)
        kap = self.kap = kap_of(k, lam)
        ck = np.cos(k*h); self.ck = ck
        Nn = 0.5*(h + np.sin(2*k*h)/(2*k))
        Fn = Ic(k, h) if kind == 'piston' else I1(k, h)/h
        self.fprime = 0.0 if kind == 'piston' else 1.0/h
        self.C = -1j*w*(s0/2)*Fn*ck/(kap*Nn)
        self.A1 = w/g*abs(self.C[0])
        # ---- 2w ----
        km, kn = k[:, None], k[None, :]; am, an = kap[:, None], kap[None, :]
        Cm, Cn = self.C[:, None], self.C[None, :]
        E = 2*(am*an - lam**2) + 3*vp**2 + kn**2
        self.Mmn = am*an - lam**2 + 3*vp**2
        sx = am + an                                        # x-decay of pair
        alp = np.sqrt(sx**2 - 4*lam**2 + 0j)                # vertical wavenumber of particular solution
        self.sx2, self.alp2 = sx, alp
        Q = (-1j*w/2)*E*Cm*Cn
        self.D2 = Q/(-4*w*w*np.cos(alp*h) - g*alp*np.sin(alp*h))
        k2 = self.k2 = roots(2*w, h, M); self.K2 = -k2[0].imag
        kap2 = self.kap2 = kap_of(k2, 2*lam)
        ck2 = np.cos(k2*h); N2 = 0.5*(h + np.sin(2*k2*h)/(2*k2))
        ycoef = {'no_y':0.0,'thesis':-lam**2}.get(terms, lam**2)            # -xi_y Phi_y term (missing in some codes)
        def proj_R(q, mean=False):
            q = np.asarray(q, complex)[:, None]
            t1 = Icc(k[None, :], q, h) if kind == 'piston' else I1cc(k[None, :], q, h)/h
            t2 = Isc(k[None, :], q, h)*self.fprime
            coef = (k**2 if mean else kap**2 + ycoef)[None, :]
            return (s0/4)*np.sum(self.C[None, :]*(coef*t1 + k[None, :]*t2)/ck[None, :], axis=1)
        self.proj_R = proj_R
        sxf, Df, alf = sx.ravel(), self.D2.ravel(), alp.ravel()
        P2 = np.array([np.sum(-sxf*Df*Icc(alf, q, h)) for q in k2])
        rhs = proj_R(k2) + P2
        Fq = Ic(k2, h) if kind == 'piston' else I1(k2, h)/h
        self.G2coef = (-2j*w*Fq)*ck2/(kap2*N2)
        self.C2f0 = rhs*ck2/(kap2*N2)
        self.free_propagates = self.K2 > 2*lam
        self.theta2 = np.degrees(np.arcsin(min(1.0, 2*lam/self.K2)))
        self.set_X2(X2)
        self.A2B = -(1/(4*g))*self.Mmn[0, 0]*self.C[0]**2 + (-2j*w/g)*self.D2[0, 0]*np.cos(alp[0, 0]*h)
        self.G2 = (-2j*w/g)*self.G2coef[0]
        self.X2opt = -((-2j*w/g)*self.C2f0[0])/self.G2 if self.free_propagates else 0.0
        # ---- mean ----
        kb = np.conj(kap); kbm = kb[:, None]
        lb = kbm + an
        X = (1j*w/2)*an*lb
        Fbar = X*np.conj(Cm)*Cn; Fbar[0, 0] = 0.0
        ls = np.where(np.abs(lb) < 1e-12, 1.0, lb)
        Db = -Fbar/(g*ls*np.sin(ls*h)); Db[0, 0] = 0.0
        self.lamb, self.Db = lb, Db
        mu = np.arange(M)*np.pi/h; self.mu = mu
        lbf, Dbf = lb.ravel(), Db.ravel()
        pb = proj_R(mu.astype(complex), mean=True) + np.array([np.sum(-lbf*Dbf*Icc(lbf, qq, h)) for qq in mu])
        self.D0 = -np.real(pb[0])/h
        self.Dmu = np.zeros(M); self.Dmu[1:] = np.real(pb[1:])/(mu[1:]*h/2)
        self.Ur = -self.D0
    def set_X2(self, X2):
        self.X2 = X2; self.C2f = self.C2f0 + X2*self.G2coef
        self.A2F = (-2j*self.w/g)*self.C2f[0]
    # complex amplitudes along x at y = 0 (multiply by exp(i lam y) / exp(2 i lam y))
    def eta1(self, x):
        x = np.atleast_1d(x)[:, None]
        return (-1j*self.w/g)*np.sum(self.C*np.exp(-self.kap*x), axis=1)
    def eta2(self, x, part='all'):
        x = np.atleast_1d(x)[:, None]; w = self.w; h = self.h
        sx = self.sx2.ravel(); D = self.D2.ravel(); Mm = self.Mmn.ravel(); al = self.alp2.ravel()
        CC = (self.C[:, None]*self.C[None, :]).ravel()
        es = (-2j*w/g)*np.sum(D*np.cos(al*h)*np.exp(-sx*x), axis=1) - (1/(4*g))*np.sum(Mm*CC*np.exp(-sx*x), axis=1)
        ef = (-2j*w/g)*np.sum(self.C2f*np.exp(-self.kap2*x), axis=1)
        return {'s': es, 'f': ef, 'all': es+ef}[part]
    def flux_stokes(self, x):
        x = np.atleast_1d(x)[:, None]
        e1 = (-1j*self.w/g)*self.C*np.exp(-self.kap*x); u1 = (self.kap*self.C)*np.exp(-self.kap*x)
        return 0.5*np.real(np.sum(np.conj(e1), axis=1)*np.sum(u1, axis=1))
    def flux_mean(self, x):
        x = np.atleast_1d(x)[:, None]; h = self.h
        lb = self.lamb.ravel(); Db = self.Db.ravel()
        return np.real(np.sum(lb*Db*Ic(lb, h)*np.exp(-lb*x), axis=1)) - self.D0*h
    def setdown(self, x, B=0.0):
        x = np.atleast_1d(x)[:, None]
        kb = np.conj(self.kap)[:, None]; kn = self.kap[None, :]
        Mt = kb*kn + self.lam**2 - self.varpi**2
        CC = np.conj(self.C)[:, None]*self.C[None, :]
        val = np.real(np.sum((Mt*CC).ravel()*np.exp(-(kb+kn).ravel()*x), axis=1))
        return -val/(4*g) - B/g
