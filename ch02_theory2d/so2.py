"""
Second-order wavemaker theory in a flume (book Ch.2), Liu (2002) eigenfunction form.
Conventions (book): u = -grad Phi, z up, SWL z=0, bottom z=-h, paddle at x=0, waves -> +x,
time factor e^{-i w t}.  Paddle  xi1 = Re{ (s0/2) f(z) e^{-iwt} },  xi2 = Re{ X2 f(z) e^{-2iwt} }.
Eigenfunctions  Z_n(z) = cos k_n(z+h)/cos k_n h,  w^2 = -g k_n tan k_n h,  k_0 = -iK.
All depth integrals analytic (s = z+h in [0,h]).
"""
import numpy as np
from scipy.optimize import brentq
g = 9.81

def roots(w, h, N):
    """k_0=-iK, k_n real (n>=1) of w^2 = -g k tan kh"""
    K = brentq(lambda k: w*w - g*k*np.tanh(k*h), 1e-12, max(50/h, 10*w*w/g))
    ks = [-1j*K]
    for n in range(1, N):
        a, b = ((n-0.5)*np.pi+1e-9)/h, (n*np.pi-1e-9)/h
        ks.append(brentq(lambda q: w*w + g*q*np.tan(q*h), a, b))
    return np.array(ks, complex)

# ---- elementary integrals over s in [0,h] (c complex, array) ----
def _small(c, h): return np.abs(c*h) < 1e-6
def Ic(c, h):   # int cos(cs)
    c = np.asarray(c, complex); sm = _small(c, h); cc = np.where(sm, 1, c)
    return np.where(sm, h*(1-(c*h)**2/6), np.sin(cc*h)/cc)
def Is(c, h):   # int sin(cs)
    c = np.asarray(c, complex); sm = _small(c, h); cc = np.where(sm, 1, c)
    return np.where(sm, c*h*h/2, (1-np.cos(cc*h))/cc)
def I1(c, h):   # int s cos(cs)
    c = np.asarray(c, complex); sm = _small(c, h); cc = np.where(sm, 1, c)
    return np.where(sm, h*h/2*(1-(c*h)**2/4), h*np.sin(cc*h)/cc + (np.cos(cc*h)-1)/cc**2)
def Icc(a, b, h):  return 0.5*(Ic(a+b, h)+Ic(a-b, h))
def Isc(a, b, h):  return 0.5*(Is(a+b, h)+Is(a-b, h))     # int sin(as) cos(bs)
def I1cc(a, b, h): return 0.5*(I1(a+b, h)+I1(a-b, h))     # int s cos(as) cos(bs)

class Wavemaker2:
    def __init__(self, h, T, s0, kind='flap', N=80, X2=0.0, M=None):
        self.h, self.T, self.s0, self.kind, self.N = h, T, s0, kind, N
        w = self.w = 2*np.pi/T
        self.varpi = w*w/g
        M = M or N                     # number of 2w / mean free modes
        k = self.k = roots(w, h, N)
        ck = np.cos(k*h); self.ck = ck
        # ---------- first order ----------
        Nn = 0.5*(h + np.sin(2*k*h)/(2*k))                       # int cos^2
        if kind == 'piston':
            Fn = Ic(k, h)
        else:
            Fn = I1(k, h)/h
        self.fprime = 0.0 if kind == 'piston' else 1.0/h
        # -Phi_x(0,z) = xi_t = -iw (s0/2) f  ;  -Phi_x = sum k_n C_n Z_n
        self.C = -1j*w*(s0/2)*Fn*ck/(k*Nn)
        self.K = k[0].imag*-1
        self.A1 = w/g*abs(self.C[0])
        # ---------- second order, 2w ----------
        km, kn = k[:, None], k[None, :]
        Cm, Cn = self.C[:, None], self.C[None, :]
        E = 2*km*kn + 3*self.varpi**2 + kn**2
        self.Mmn = km*kn + 3*self.varpi**2
        lam = km + kn
        Q = (-1j*w/2)*E*Cm*Cn                                  # -4w^2 P + g P_z = Q e^{-lam x}
        self.lam2 = lam
        self.D2 = Q/(-4*w*w*np.cos(lam*h) - g*lam*np.sin(lam*h))   # P = D cos(lam s) e^{-lam x}
        k2 = self.k2 = roots(2*w, h, M)
        self.K2 = -k2[0].imag
        ck2 = np.cos(k2*h)
        N2 = 0.5*(h + np.sin(2*k2*h)/(2*k2))
        # paddle forcing R(z) = (s0/4) sum C_n [k_n^2 f Z_n + k_n f' S_n]  (+ particular part)
        def proj_R(q):   # int R(s) cos(q s) ds  (without particular part), q array
            q = np.asarray(q, complex)[:, None]
            if kind == 'piston':
                t1 = Icc(k[None, :], q, h)
            else:
                t1 = I1cc(k[None, :], q, h)/h
            t2 = Isc(k[None, :], q, h)*self.fprime
            return (s0/4)*np.sum(self.C[None, :]*(k[None, :]**2*t1 + k[None, :]*t2)/ck[None, :], axis=1)
        self.proj_R = proj_R
        # particular part: Phi2s_x(0,s) = sum -lam D cos(lam s)
        lamf, Df = lam.ravel(), self.D2.ravel()
        P2 = np.array([np.sum(-lamf*Df*Icc(lamf, q, h)) for q in k2])
        rhs = proj_R(k2) + P2
        # paddle 2nd-order motion: -Phi_x += xi2_t = -2iw X2 f
        Fq = Ic(k2, h) if kind == 'piston' else I1(k2, h)/h
        self.G2coef = (-2j*w*Fq)*ck2/(k2*N2)      # C2f per unit X2
        self.C2f0 = rhs*ck2/(k2*N2)               # -Phi_x = sum k C Z  -> C = int(rhs Z)/(k int Z^2)
        self.set_X2(X2)
        # far-field amplitudes
        self.A2B = -(1/(4*g))*self.Mmn[0, 0]*self.C[0]**2 + (-2j*w/g)*self.D2[0, 0]*np.cos(lam[0, 0]*h)
        self.G2 = (-2j*w/g)*self.G2coef[0]        # free progressive 2w amp per unit X2
        self.X2opt = -((-2j*w/g)*self.C2f0[0])/self.G2
        # ---------- mean (time-independent) part ----------
        kb = np.conj(k)
        kbm = kb[:, None]
        lamb = kbm + kn
        X = (1j*w/2)*kn*lamb                                   # g phibar_z = Re sum X Cb_m C_n e^{-lamb x}
        Fbar = X*np.conj(Cm)*Cn
        Fbar[0, 0] = 0.0
        lsafe = np.where(np.abs(lamb) < 1e-12, 1.0, lamb)
        Db = -Fbar/(g*lsafe*np.sin(lsafe*h)); Db[0, 0] = 0.0
        self.lamb, self.Db = lamb, Db                          # phibar_s = Re sum Db cos(lamb s) e^{-lamb x}
        mu = np.arange(M)*np.pi/h; self.mu = mu
        # mean paddle forcing: Rbar(s) = Re{ (s0/4) sum C_n[...] }  ; minus particular: -phis_x(0)=Re sum lamb Db cos
        lbf, Dbf = lamb.ravel(), Db.ravel()
        def proj_bar(q):
            r1 = proj_R(q)
            r2 = np.array([np.sum(-lbf*Dbf*Icc(lbf, qq, h)) for qq in np.atleast_1d(q)])
            return (r1 + r2)          # take real part after (q real)
        pb = proj_bar(mu.astype(complex))
        # -phibar_f_x(0,s) = Re{pb-series}: n=0 mode phi = D0 x  -> -D0 = (1/h) Re pb[0]
        self.D0 = -np.real(pb[0])/h
        self.Dmu = np.zeros(M)
        self.Dmu[1:] = np.real(pb[1:])/(mu[1:]*h/2)            # -phi_x = sum mu D cos(mu s) e^{-mu x}
        self.Ur = -self.D0                                     # far-field mean (return) current
    def set_X2(self, X2):
        self.X2 = X2
        self.C2f = self.C2f0 + X2*self.G2coef
        self.A2F = (-2j*self.w/g)*self.C2f[0]
    # ---- fields ----
    def eta1(self, x):
        x = np.atleast_1d(x)[:, None]
        return (-1j*self.w/g)*np.sum(self.C*np.exp(-self.k*x), axis=1)
    def eta2(self, x, part='all'):
        """complex 2w amplitude of eta2 at z=0"""
        x = np.atleast_1d(x)[:, None]; w = self.w; h = self.h
        lam = self.lam2.ravel(); D = self.D2.ravel(); Mm = self.Mmn.ravel()
        CC = (self.C[:, None]*self.C[None, :]).ravel()
        es = (-2j*w/g)*np.sum(D*np.cos(lam*h)*np.exp(-lam*x), axis=1) - (1/(4*g))*np.sum(Mm*CC*np.exp(-lam*x), axis=1)
        ef = (-2j*w/g)*np.sum(self.C2f*np.exp(-self.k2*x), axis=1)
        return {'s': es, 'f': ef, 'all': es+ef}[part]
    def flux_stokes(self, x):
        """<eta1 u1> at z=0 (per unit rho)"""
        x = np.atleast_1d(x)[:, None]
        e1 = (-1j*self.w/g)*self.C*np.exp(-self.k*x)           # modes of eta1
        u1 = (self.k*self.C)*np.exp(-self.k*x)                # u = -Phi_x = sum k C e
        return 0.5*np.real(np.sum(np.conj(e1), axis=1)*np.sum(u1, axis=1))
    def flux_mean(self, x):
        """int_{-h}^0 ubar dz,  ubar = -phibar_x"""
        x = np.atleast_1d(x)[:, None]; h = self.h
        lb = self.lamb.ravel(); Db = self.Db.ravel()
        # -d/dx [Db cos(lb s) e^{-lb x}] = lb Db cos e ; int cos = Ic(lb)
        fs = np.real(np.sum(lb*Db*Ic(lb, h)*np.exp(-lb*x), axis=1))
        # free: phi = D0 x + sum Dmu cos(mu s) e^{-mu x}; int cos(mu s) = 0 for n>=1
        return fs - self.D0*h
    def setdown(self, x, B=0.0):
        """mean level, Bernoulli constant B (B=0: same constant as still water)"""
        x = np.atleast_1d(x)[:, None]
        kb = np.conj(self.k)[:, None]; kn = self.k[None, :]
        Mt = kb*kn - self.varpi**2
        CC = np.conj(self.C)[:, None]*self.C[None, :]
        lamb = (kb+kn).ravel()
        val = np.real(np.sum((Mt*CC).ravel()*np.exp(-lamb*x), axis=1))
        return -val/(4*g) - B/g
    def paddle_residual(self):
        """L2 relative residual of 2w paddle condition reconstructed from modes"""
        h = self.h; s = np.linspace(0, h, 2001); z = s-h
        f = np.ones_like(s) if self.kind == 'piston' else s/h
        Zc = np.cos(np.outer(s, self.k))/self.ck
        Zs = np.sin(np.outer(s, self.k))/self.ck
        R = (self.s0/4)*((Zc*self.k**2*f[:, None] + Zs*self.k*self.fprime) @ self.C)
        P = np.cos(np.outer(s, self.lam2.ravel())) @ (-self.lam2.ravel()*self.D2.ravel())
        rhs = R + P - 2j*self.w*self.X2*f
        rec = (np.cos(np.outer(s, self.k2))/np.cos(self.k2*h)) @ (self.k2*self.C2f)
        return np.sqrt(np.trapezoid(abs(rec-rhs)**2, s)/np.trapezoid(abs(rhs)**2, s))

def stokes2(K, A, h):
    return K*A*A/4*np.cosh(K*h)*(2+np.cosh(2*K*h))/np.sinh(K*h)**3
def biesel(K, h, kind):
    if kind == 'piston':
        return 2*(np.cosh(2*K*h)-1)/(np.sinh(2*K*h)+2*K*h)
    return 4*np.sinh(K*h)/(K*h)*(K*h*np.sinh(K*h)-np.cosh(K*h)+1)/(np.sinh(2*K*h)+2*K*h)

def _ubar(self, x, z):
    """Eulerian mean horizontal velocity  ubar = -phibar_x  at (x,z) (scalar x, array z)"""
    s = np.asarray(z) + self.h
    lb = self.lamb.ravel(); Db = self.Db.ravel()
    us = np.real(np.cos(np.outer(s, lb)) @ (lb*Db*np.exp(-lb*x)))
    uf = np.cos(np.outer(s, self.mu)) @ (self.mu*self.Dmu*np.exp(-self.mu*x)) - self.D0
    return us + uf
Wavemaker2.ubar = _ubar
