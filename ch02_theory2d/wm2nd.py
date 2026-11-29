"""Python port of wm2nd_mod.f90 (WM2ND, analytic depth integrals) incl. WM2CTRL.
BEM convention: DISP = -S cos(wt) -> X = -S.   xi = Re{X f(z) e^{-iwt}}
"""
import numpy as np
GRAV = 9.81
CI = 1j


class WM2:
    def __init__(s, H, T, S, IWM=2, NM=80):
        s.HD = H; s.OMEGA = 2*np.pi/T; s.XAMP = -S; s.KIND = IWM; s.NM = NM
        s.KK = s.roots(s.OMEGA, NM); s.KF = s.roots(2*s.OMEGA, NM)
        KK, KF, HD, w = s.KK, s.KF, H, s.OMEGA
        s.CC = np.array([-CI*w*s.XAMP*s.IF_COSH(k)/(CI*k*s.ICC(k, k)) for k in KK])
        CH = np.cosh(KK*HD); SH = np.sinh(KK*HD)
        KM = KK[:, None]+KK[None, :]
        F = CI*w*s.CC[:, None]*s.CC[None, :]*(KK[:, None]*KK[None, :]*(SH[:, None]*SH[None, :]-CH[:, None]*CH[None, :])
                                               - 0.5*KK[None, :]**2*CH[:, None]/CH[None, :])
        D = GRAV*KM*np.sinh(KM*HD)-4*w**2*np.cosh(KM*HD)
        s.AB = F/D
        fp = 0.0 if IWM == 1 else 1.0/HD
        BF = np.zeros(NM, complex)
        for l in range(NM):
            sv = np.sum(0.5*s.XAMP*s.CC*KK*(KK*s.IFCC(KK, KF[l])+fp*s.ISC(KK, KF[l])))
            sv -= np.sum(CI*KM*s.AB*s.ICC(KM, KF[l]))
            BF[l] = sv/(CI*KF[l]*s.ICC(KF[l], KF[l]))
        s.BF = BF
        s.K0 = KK[0].real; s.KF0 = KF[0].real
        s.ETA1FAR = CI*w/GRAV*s.CC[0]*CH[0]
        P1X = CI*KK[0]*s.CC[0]*CH[0]; P1Z = KK[0]*s.CC[0]*SH[0]
        s.ETA2B = -(1/GRAV)*(-2*CI*w*s.AB[0, 0]*np.cosh(2*KK[0]*HD)+0.25*(P1X**2+P1Z**2)-0.5*CI*w*s.ETA1FAR*P1Z)
        s.ETA2F = -(1/GRAV)*(-2*CI*w*BF[0]*np.cosh(KF[0]*HD))

    # ---------- roots (bisection identical in spirit to Fortran) ----------
    def roots(s, W, N):
        h = s.HD; a = max(W*W/GRAV, W/np.sqrt(GRAV*h))
        for _ in range(100):
            fa = W*W-GRAV*a*np.tanh(a*h); b = -GRAV*(np.tanh(a*h)+a*h/np.cosh(a*h)**2)
            da = -fa/b; a += da
            if abs(da) < 1e-15*a: break
        K = [a+0j]
        for n in range(1, N):
            lo = (n-0.5)*np.pi/h+1e-13; hi = n*np.pi/h-1e-13
            f = lambda q: W*W+GRAV*q*np.tan(q*h)
            flo = f(lo)
            for _ in range(200):
                c = 0.5*(lo+hi); fc = f(c)
                if flo*fc <= 0: hi = c
                else: lo, flo = c, fc
                if hi-lo < 1e-14*c: break
            K.append(CI*0.5*(lo+hi))
        return np.array(K, complex)

    # ---------- analytic integrals over s=z+h in [0,h] ----------
    def J0C(s, c):
        c = np.asarray(c, complex); h = s.HD; sm = np.abs(c*h) < 1e-8; cc = np.where(sm, 1, c)
        return np.where(sm, h*(1+(c*h)**2/6), np.sinh(cc*h)/cc)

    def J0S(s, c):
        c = np.asarray(c, complex); h = s.HD; sm = np.abs(c*h) < 1e-8; cc = np.where(sm, 1, c)
        return np.where(sm, c*h**2/2, (np.cosh(cc*h)-1)/cc)

    def J1C(s, c):
        c = np.asarray(c, complex); h = s.HD; sm = np.abs(c*h) < 1e-6; cc = np.where(sm, 1, c)
        return np.where(sm, h**2/2+c**2*h**4/8, h*np.sinh(cc*h)/cc-(np.cosh(cc*h)-1)/cc**2)

    def ICC(s, a, b): return 0.5*(s.J0C(a+b)+s.J0C(a-b))
    def ISC(s, a, b): return 0.5*(s.J0S(a+b)+s.J0S(a-b))
    def IFCC(s, a, b): return s.ICC(a, b) if s.KIND == 1 else 0.5*(s.J1C(a+b)+s.J1C(a-b))/s.HD
    def IF_COSH(s, a): return s.J0C(a) if s.KIND == 1 else s.J1C(a)/s.HD

    def ctrl(s):
        """WM2CTRL: X2 such that xi2 = Re{X2 f e^{-2iwt}} cancels the free 2nd harmonic"""
        w, K = s.OMEGA, s.KF[0]
        G2 = (2*CI*w/GRAV)*np.cosh(K*s.HD)*(-2*w)*s.IF_COSH(K)/(K*s.ICC(K, K))
        return complex(-s.ETA2F/G2)

    def cmplx(s, x):
        E = np.exp(CI*s.KK*x); h = s.HD
        P1 = np.sum(s.CC*np.cosh(s.KK*h)*E); P1X = np.sum(CI*s.KK*s.CC*np.cosh(s.KK*h)*E)
        P1Z = np.sum(s.KK*s.CC*np.sinh(s.KK*h)*E)
        KM = s.KK[:, None]+s.KK[None, :]
        PHI2 = np.sum(s.BF*np.cosh(s.KF*h)*np.exp(CI*s.KF*x))+np.sum(s.AB*np.cosh(KM*h)*np.exp(CI*KM*x))
        E1 = CI*s.OMEGA/GRAV*P1
        E2 = -(1/GRAV)*(-2*CI*s.OMEGA*PHI2+0.25*(P1X**2+P1Z**2)-0.5*CI*s.OMEGA*E1*P1Z)
        return E1, E2


if __name__ == '__main__':
    r = WM2(3.0, 4.0, 0.2, 2, 80)
    print('a1=%.5f a2b=%.6f a2f=%.6f  X2=%s |X2|=%.5f' % (abs(r.ETA1FAR), abs(r.ETA2B), abs(r.ETA2F), r.ctrl(), abs(r.ctrl())))
