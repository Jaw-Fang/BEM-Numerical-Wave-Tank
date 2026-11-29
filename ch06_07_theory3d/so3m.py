"""
Second-order (2w) wavemaker theory for a paddle motion that is a sum of same-frequency directional components
    xi1 = Re{ sum_j (s_j/2) f(z) exp(i(lam_j y - w t)) }          (Book 3, Ch.7 reference solution)
e.g. a full-width snake in a walled channel, xi = (s0/2) f cos(lam y) cos(w t)  ->  comps [(s0/2, +lam), (s0/2, -lam)].
Each y-wavenumber Lam = lam_j + lam_l of the products is solved as in so3.py (Ch.6):
  E_mn = 2(kap_m kap_n - lam_m lam_n) + 3 varpi^2 + k_n^2,  M_mn = kap_m kap_n - lam_m lam_n + 3 varpi^2,
  alpha_mn = sqrt((kap_m+kap_n)^2 - Lam^2),
  paddle 2w forcing  1/2 (s_j/2) C_ln [ (kap_ln^2 + c_y lam_j lam_l) f Z_n + k_n f' S_n ],  c_y = 1 (complete), 0 (no -xi_y Phi_y term).
Only the 2w part (mean terms not included).  Conventions as so2/so3: u = -grad Phi, e^{-i w t}.
"""
import numpy as np, sys
import os
_d = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_d, '..', 'ch02_theory2d')); sys.path.insert(0, _d)
from so2 import roots, Ic, Is, I1, Icc, Isc, I1cc, g
from so3 import kap_of


class Multi2:
    def __init__(self, h, T, comps, kind='piston', N=80, M=None, cy=1.0, X2=None):
        self.h, self.T, self.kind = h, T, kind
        w = self.w = 2*np.pi/T; vp = w*w/g
        M = M or N
        k = self.k = roots(w, h, N); self.K = -k[0].imag
        ck = np.cos(k*h); Nn = 0.5*(h + np.sin(2*k*h)/(2*k))
        Fn = Ic(k, h) if kind == 'piston' else I1(k, h)/h
        fp = 0.0 if kind == 'piston' else 1.0/h
        self.comps = [(complex(s), float(l)) for s, l in comps]
        nc = len(self.comps)
        self.kapj = [kap_of(k, l) for s, l in self.comps]
        self.Cj = [-1j*w*(s/2)*Fn*ck/(kp*Nn) for (s, l), kp in zip(self.comps, self.kapj)]
        # flattened first-order modes
        KK = np.tile(k, nc); KAP = np.concatenate(self.kapj); LAM = np.repeat([l for s, l in self.comps], N)
        CC = np.concatenate(self.Cj); JJ = np.repeat(np.arange(nc), N)
        k2 = self.k2 = roots(2*w, h, M); self.K2 = -k2[0].imag
        ck2 = np.cos(k2*h); N2 = 0.5*(h + np.sin(2*k2*h)/(2*k2))
        Fq = Ic(k2, h) if kind == 'piston' else I1(k2, h)/h
        lams = sorted({round(a + b, 12) for (_, a) in self.comps for (_, b) in self.comps})
        self.groups = {}
        for Lam in lams:
            sel = np.isclose(LAM[:, None] + LAM[None, :], Lam, atol=1e-10)
            mi, ni = np.nonzero(sel)
            am, an, km, kn = KAP[mi], KAP[ni], KK[mi], KK[ni]
            lm, ln = LAM[mi], LAM[ni]
            E = 2*(am*an - lm*ln) + 3*vp**2 + kn**2
            Mm = am*an - lm*ln + 3*vp**2
            sx = am + an; alp = np.sqrt(sx**2 - Lam**2 + 0j)
            D = (-1j*w/2)*E*CC[mi]*CC[ni]/(-4*w*w*np.cos(alp*h) - g*alp*np.sin(alp*h))
            kap2 = kap_of(k2, Lam)
            # paddle projection on Z2_q
            Rq = np.zeros(M, complex)
            for j, (sj, lj) in enumerate(self.comps):
                for l, (sl, ll) in enumerate(self.comps):
                    if not np.isclose(lj + ll, Lam, atol=1e-10): continue
                    q = k2.astype(complex)[:, None]
                    t1 = Icc(k[None, :], q, h) if kind == 'piston' else I1cc(k[None, :], q, h)/h
                    t2 = Isc(k[None, :], q, h)*fp
                    coef = (self.kapj[l]**2 + cy*lj*ll)[None, :]
                    Rq += 0.5*(sj/2)*np.sum(self.Cj[l][None, :]*(coef*t1 + k[None, :]*t2)/ck[None, :], axis=1)
            P2 = np.array([np.sum(-sx*D*Icc(alp, q, h)) for q in k2])
            G2coef = (-2j*w*Fq)*ck2/(kap2*N2)
            C2f0 = (Rq + P2)*ck2/(kap2*N2)
            prop = self.K2 > abs(Lam)
            G2 = (-2j*w/g)*G2coef[0]
            X2opt = -((-2j*w/g)*C2f0[0])/G2 if prop else 0.0
            self.groups[Lam] = dict(mi=mi, ni=ni, D=D, Mm=Mm, sx=sx, alp=alp, CmCn=CC[mi]*CC[ni], kap2=kap2,
                                    C2f0=C2f0, G2coef=G2coef, C2f=C2f0.copy(), X2opt=X2opt, G2=G2, prop=prop,
                                    theta2=np.degrees(np.arcsin(min(1.0, abs(Lam)/self.K2))))
        if X2 is not None: self.set_X2(X2)

    def set_X2(self, X2):
        """X2: dict Lam -> complex amplitude of xi2 = Re{X2 f exp(i(Lam y - 2 w t))}; 'opt' -> cancel every free wave"""
        for Lam, G in self.groups.items():
            x2 = G['X2opt'] if X2 == 'opt' else X2.get(Lam, 0.0)
            G['X2'] = x2; G['C2f'] = G['C2f0'] + x2*G['G2coef']

    def eta1(self, x, y=0.0):
        x = np.atleast_1d(x)[:, None]
        return sum((-1j*self.w/g)*np.sum(C*np.exp(-kp*x), axis=1)*np.exp(1j*l*y)
                   for (s, l), C, kp in zip(self.comps, self.Cj, self.kapj))

    def eta2_group(self, Lam, x, part='all'):
        G = self.groups[Lam]; x = np.atleast_1d(x)[:, None]; w, h = self.w, self.h
        es = (-2j*w/g)*np.sum(G['D']*np.cos(G['alp']*h)*np.exp(-G['sx']*x), axis=1) \
            - (1/(4*g))*np.sum(G['Mm']*G['CmCn']*np.exp(-G['sx']*x), axis=1)
        ef = (-2j*w/g)*np.sum(G['C2f']*np.exp(-G['kap2']*x), axis=1)
        return {'s': es, 'f': ef, 'all': es + ef}[part]

    def eta2(self, x, y=0.0, part='all'):
        return sum(self.eta2_group(L, x, part)*np.exp(1j*L*y) for L in self.groups)

    def bound_far(self, Lam):
        """far-field bound amplitude (progressive x progressive pairs only)"""
        G = self.groups[Lam]; N = len(self.k); sel = (G['mi'] % N == 0) & (G['ni'] % N == 0)
        w, h = self.w, self.h
        return np.sum(((-2j*w/g)*G['D']*np.cos(G['alp']*h) - (1/(4*g))*G['Mm']*G['CmCn'])[sel])


if __name__ == '__main__':
    from so3 import Directional2
    h, T, s0 = 1.0, 3.0, 0.1
    for th in [0, 20, 40]:
        for kind in ['piston', 'flap']:
            a = Directional2(h, T, s0, th, kind, N=60)
            lam = a.lam
            m = Multi2(h, T, [(s0, lam)], kind, N=60)
            Lm = round(2*lam, 12)
            x = np.array([0.0, 0.3, 2.0, 10.0])
            d1 = np.abs(m.eta1(x) - a.eta1(x)).max(); d2 = np.abs(m.eta2_group(Lm, x) - a.eta2(x)).max()
            m2 = Multi2(h, T, [(s0/2, lam), (s0/2, lam)], kind, N=60)
            d3 = np.abs(m2.eta2(x) - a.eta2(x)*1).max()
            print(f'{kind} th={th}: |d eta1|={d1:.1e} |d eta2|={d2:.1e} split={d3:.1e} X2opt {abs(m.groups[Lm]["X2opt"]):.4e} vs {abs(a.X2opt):.4e}')
