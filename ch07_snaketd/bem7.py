"""
Book 3, Ch.7: time-domain 3D BEM basin with a segmented (snake) piston wavemaker, first and second order.
Python version of the algorithm of SnakeTD.f90 / SnakeTD2_R1.f90:
  image Green function (flat bottom), constant rectangular elements, one LU factorisation -> free-surface DtN,
  RK4 in time, damping zones nu*(eta, phi), second order by Stokes perturbation sharing the same operator.
Changes for the book (2026-11-22):
  * general paddle layout: paddles of width b over y in [ypad0, ypad0 + npad*b] (full width -> walled channel)
  * paddle motion 'standing' X1 = A R(t) cos(lam y_m) cos(w t)  or 'progressive' X1 = A R(t) sin(w t - lam (y_m - y_c))
  * second-order paddle condition with the -xi_y phi_y term (ycoef = 1) as joint fluxes between paddles
  * second-order paddle control X2 = R^2 Re{ sum_Lam X2_Lam exp(i(Lam y - 2 w t)) }   (u = +grad phi in this code)
  * harmonic analysis of the whole free surface over the last NA periods; saved to npz
usage: python3 bem7.py config.json
"""
import numpy as np, scipy.linalg as sla, sys, time, json
from scipy.spatial import cKDTree

GRAV = 9.81


def disp(w, H):
    kh = w*w*H/GRAV
    for _ in range(200): kh = w*w*H/GRAV/np.tanh(kh)
    return kh/H


def run(P):
    t0 = time.time()
    LX, LY, H, DX, NZ = P['LX'], P['LY'], P['H'], P['DX'], P['NZ']
    T = P['T']; w = 2*np.pi/T; K = disp(w, H)
    NPAD, BPAD, YPAD0 = P['npad'], P['b'], P['ypad0']
    lam = P['lam'] if 'lam' in P else K*np.sin(np.radians(P['theta']))
    APAD = P['A']; motion = P.get('motion', 'standing')
    TRAMP = P.get('tramp', 3*T); DT = T/P.get('nt', 20); TEND = P['tend']
    order2 = P.get('order2', True); ycoef = P.get('ycoef', 1.0)
    X2 = {float(k): complex(*v) for k, v in P.get('X2', {}).items()}     # Lam -> complex (u=-grad phi convention)
    XD0, YD, ALPHA = P.get('xd0', 0.0), P.get('yd', 0.0), P.get('alpha', 1.0)
    log = lambda s: print(f'[{time.time()-t0:6.0f}s] {s}', flush=True)
    log(f"T={T} Kh={K*H:.4f} L={2*np.pi/K:.3f} lam={lam:.4f} theta={np.degrees(np.arcsin(min(1, lam/K))):.2f} DX={DX} NZ={NZ}")
    # ---------------- mesh ----------------
    NXF, NYF = int(round(LX/DX)), int(round(LY/DX)); DZ = H/NZ
    C = []; E1 = []; E2 = []; NRM = []; GRP = []; PAD = []
    def add(c, e1, e2, n, gp, p=-1):
        C.append(c); E1.append(e1); E2.append(e2); NRM.append(n); GRP.append(gp); PAD.append(p)
    for i in range(NXF):
        for j in range(NYF):
            add(((i+.5)*DX, (j+.5)*DX, 0.), (DX/2, 0, 0), (0, DX/2, 0), (0, 0, 1), 0)
    for j in range(NYF):
        yc = (j+.5)*DX; p = int((yc-YPAD0)//BPAD) if YPAD0 < yc < YPAD0+NPAD*BPAD else -1
        for k in range(NZ):
            add((0., yc, -(k+.5)*DZ), (0, DX/2, 0), (0, 0, DZ/2), (-1, 0, 0), 2 if p >= 0 else 1, p)
    for j in range(NYF):
        for k in range(NZ): add((LX, (j+.5)*DX, -(k+.5)*DZ), (0, DX/2, 0), (0, 0, DZ/2), (1, 0, 0), 1)
    for i in range(NXF):
        for k in range(NZ): add(((i+.5)*DX, 0., -(k+.5)*DZ), (DX/2, 0, 0), (0, 0, DZ/2), (0, -1, 0), 1)
    for i in range(NXF):
        for k in range(NZ): add(((i+.5)*DX, LY, -(k+.5)*DZ), (DX/2, 0, 0), (0, 0, DZ/2), (0, 1, 0), 1)
    C, E1, E2, NRM = map(np.array, (C, E1, E2, NRM)); GRP = np.array(GRP); PAD = np.array(PAD)
    N = len(C); FS = np.where(GRP == 0)[0]; WL = np.where(GRP > 0)[0]; WM = np.where(GRP == 2)[0]
    NF = len(FS); AREA = 4*np.linalg.norm(E1, axis=1)*np.linalg.norm(E2, axis=1)
    log(f"N={N} (FS {NF}, walls {len(WL)}, paddle elements {len(WM)})")
    # ---------------- quadrature & assembly ----------------
    def rule(nsub, ng):
        x, wg = np.polynomial.legendre.leggauss(ng); s = []; t = []; ww = []
        for a in range(nsub):
            for b in range(nsub):
                sa = -1+(2*a+1)/nsub; sb = -1+(2*b+1)/nsub
                for i in range(ng):
                    for j in range(ng):
                        s.append(sa+x[i]/nsub); t.append(sb+x[j]/nsub); ww.append(wg[i]*wg[j]/nsub**2)
        return np.array(s), np.array(t), np.array(ww)
    FAR = rule(1, 2); NEAR = rule(4, 3)
    A = np.empty((N, N), order='F'); B = np.empty((N, NF+len(WM)), order='F')
    s, t_, wq = FAR
    CH = max(1, int(3.0e6/(N*4)))
    for i0 in range(0, N, CH):
        rows = np.arange(i0, min(N, i0+CH))
        Q = C[None, :, None, :]+s[None, None, :, None]*E1[None, :, None, :]+t_[None, None, :, None]*E2[None, :, None, :]
        W = wq[None, None, :]*(AREA/4)[None, :, None]; n = NRM[None, :, None, :]
        Pi = C[rows][:, None, None, :]; Pm = Pi*np.array([1, 1, -1])+np.array([0, 0, -2*H])
        D = Q-Pi; r = np.sqrt((D*D).sum(-1)); Dm = Q-Pm; rm = np.sqrt((Dm*Dm).sum(-1))
        with np.errstate(divide='ignore', invalid='ignore'):
            G = (W*(1/r+1/rm)).sum(-1)/(4*np.pi)
            Hm = (W*(-(D*n).sum(-1)/r**3-(Dm*n).sum(-1)/rm**3)).sum(-1)/(4*np.pi)
        A[np.ix_(rows, FS)] = -G[:, FS]; A[np.ix_(rows, WL)] = Hm[:, WL]
        B[rows, :NF] = Hm[:, FS]; B[rows, NF:] = G[:, WM]
    log("far assembly")
    tree = cKDTree(C); pairs = tree.query_pairs(3*DX, output_type='ndarray'); pairs = np.vstack([pairs, pairs[:, ::-1]])
    Cm = C*np.array([1, 1, -1])+np.array([0, 0, -2*H]); ip = cKDTree(Cm).query_ball_tree(tree, 3*DX)
    ip = np.array([(i, j) for i, l in enumerate(ip) for j in l], dtype=int).reshape(-1, 2)
    pairs = np.unique(np.vstack([pairs, ip, np.c_[np.arange(N), np.arange(N)]]), axis=0)
    colpos = np.full(N, -1); colpos[FS] = np.arange(NF); wmpos = np.full(N, -1); wmpos[WM] = np.arange(len(WM))
    s, t_, wq = NEAR
    for c0 in range(0, len(pairs), 4000):
        pr = pairs[c0:c0+4000]; I = pr[:, 0]; J = pr[:, 1]
        Q = C[J][:, None, :]+s[None, :, None]*E1[J][:, None, :]+t_[None, :, None]*E2[J][:, None, :]
        Wt = wq[None, :]*(AREA[J]/4)[:, None]; n = NRM[J][:, None, :]
        Pp = C[I][:, None, :]; Pm = Pp*np.array([1, 1, -1])+np.array([0, 0, -2*H])
        D = Q-Pp; r = np.sqrt((D*D).sum(-1)); Dm = Q-Pm; rm = np.sqrt((Dm*Dm).sum(-1))
        sf = (I == J)
        with np.errstate(divide='ignore', invalid='ignore'):
            Gd = np.where(sf[:, None], 0., Wt/r).sum(-1); Gi = (Wt/rm).sum(-1)
            Hd = np.where(sf[:, None], 0., Wt*(-(D*n).sum(-1))/r**3).sum(-1); Hi = (Wt*(-(Dm*n).sum(-1))/rm**3).sum(-1)
        a = np.linalg.norm(E1[J], axis=1); b = np.linalg.norm(E2[J], axis=1); d = np.sqrt(a*a+b*b)
        Gs = 4*(a*np.log((b+d)/a)+b*np.log((a+d)/b))
        G = (np.where(sf, Gs, Gd)+Gi)/(4*np.pi); Hk = (Hd+Hi)/(4*np.pi)+np.where(sf, 0.5, 0.)
        f = GRP[J] == 0
        A[I[f], J[f]] = -G[f]; B[I[f], colpos[J[f]]] = Hk[f]
        A[I[~f], J[~f]] = Hk[~f]
        m = GRP[J] == 2; B[I[m], NF+wmpos[J[m]]] = G[m]
    log(f"near assembly ({len(pairs)} pairs)")
    lu = sla.lu_factor(A, overwrite_a=True, check_finite=False); del A
    X = sla.lu_solve(lu, B, overwrite_b=True, check_finite=False); del lu, B
    X0W = np.where(np.isclose(C[:, 0], 0.0) & (GRP > 0))[0]
    Pw = np.ascontiguousarray(X[X0W, :NF]); Pq = np.ascontiguousarray(X[X0W, NF:])
    Wfs = np.ascontiguousarray(X[FS, NF:]); assert np.array_equal(FS, np.arange(NF)); Mfs = X[:NF, :NF]; del X
    import gc; gc.collect()
    log("LU + DtN")
    # ---------------- paddles ----------------
    padloc = np.array([np.where(X0W == e)[0][0] for e in WM])
    ypc = YPAD0+(np.arange(NPAD)+.5)*BPAD; yc0 = YPAD0+NPAD*BPAD/2
    pidx = PAD[WM]                                    # paddle index of each paddle element
    if motion == 'standing':
        amp1 = APAD*np.cos(lam*ypc)                   # X1_m = amp1_m R cos(w t)
        ph1 = np.zeros(NPAD)
    else:
        amp1 = APAD*np.ones(NPAD); ph1 = lam*(ypc-yc0)   # X1_m = A R sin(w t - ph)
    def ramp(t):
        if t < TRAMP:
            a = np.pi/TRAMP
            return .5*(1-np.cos(a*t)), .5*a*np.sin(a*t), .5*a*a*np.cos(a*t)
        return 1., 0., 0.
    def paddle(t):   # per paddle
        R, R1, R2 = ramp(t)
        if motion == 'standing':
            c = np.cos(w*t); s_ = np.sin(w*t)
            return amp1*R*c, amp1*(R1*c-R*w*s_), amp1*(R2*c-2*R1*w*s_-R*w*w*c)
        s_ = np.sin(w*t-ph1); c = np.cos(w*t-ph1)
        return amp1*R*s_, amp1*(R1*s_+R*w*c), amp1*(R2*s_+2*R1*w*c-R*w*w*s_)
    # X2 given in the book convention (u=-grad phi, xi2 = Re{X2 e^{i(Lam y - 2wt)}}); displacement is convention-free
    def x2t(t):
        if not X2: return np.zeros(NPAD)
        R, R1, _ = ramp(t); out = np.zeros(NPAD)
        for Lam, Xh in X2.items():
            E = Xh*np.exp(1j*(Lam*(ypc if motion == 'standing' else ypc-yc0)-2*w*t))
            out += 2*R*R1*E.real + R*R*(2*w*(E*(-1j))).real
        return out
    # joints for the -xi_y phi_y term: between consecutive paddles and at the ends of the wavemaker
    yj = YPAD0+np.arange(NPAD+1)*BPAD
    jl = np.r_[-1, np.arange(NPAD)]; jr = np.r_[np.arange(NPAD), -1]            # paddle left/right of joint
    jwall = (np.isclose(yj, 0) | np.isclose(yj, LY))                            # joint on a side wall -> no term
    # FD of phi on the x=0 wall grid along y at joint positions (between cells)
    jcell = np.round(yj/DX).astype(int)                                          # cell boundary index
    XD = XD0
    xf = C[FS, 0]; yf = C[FS, 1]
    NU = np.where((XD > 0) & (xf > XD), ALPHA*w*((xf-XD)/(LX-XD))**2, 0.0)
    if YD > 0:
        NUY = np.where(yf < YD, ALPHA*w*((YD-yf)/YD)**2, 0.0)+np.where(yf > LY-YD, ALPHA*w*((yf-(LY-YD))/YD)**2, 0.0)
        NU = np.maximum(NU, NUY)
    def d1(f, h, ax): return np.gradient(f, h, axis=ax, edge_order=2)
    def d2(f, h, ax):
        f = np.moveaxis(f, ax, 0); g_ = np.empty_like(f)
        g_[1:-1] = (f[2:]-2*f[1:-1]+f[:-2])/h**2
        g_[0] = (2*f[0]-5*f[1]+4*f[2]-f[3])/h**2; g_[-1] = (2*f[-1]-5*f[-2]+4*f[-3]-f[-4])/h**2
        return np.moveaxis(g_, 0, ax)
    DG = {}
    PZZ = P.get('pzz', 'poly')
    PWS = 1.0 if P.get('pw_bug', False) else -1.0     # original SnakeTD2 used +Pw (sign error)
    zc = -(np.arange(NZ)+.5)*DZ
    DZZ = np.zeros((NZ, NZ+1))     # phi_zz at cell centres from cell values and phi_z(0) (phi_z(-h) = 0)
    for k in range(NZ):
        rows = []; cols = []
        for m in range(NZ):
            if abs(m-k) <= 2: rows.append([(zc[m]-zc[k])**p for p in range(5)]); cols.append(m)
        if k <= 1: rows.append([p*(0-zc[k])**(p-1) if p > 0 else 0.0 for p in range(5)]); cols.append(NZ)
        if k >= NZ-2: rows.append([p*(-H-zc[k])**(p-1) if p > 0 else 0.0 for p in range(5)]); cols.append(-1)
        V = np.array(rows); deg = min(5, len(rows)); V = V[:, :deg]
        wts = np.linalg.pinv(V)[2]*2.0 if deg > 2 else np.zeros(len(rows))
        for c_, wv in zip(cols, wts):
            if c_ >= 0: DZZ[k, c_] += wv           # width over which a joint flux is spread
    def rhs(t, p1, e1, p2, e2):
        X1p, Xtp, Xttp = paddle(t)
        X1 = X1p[pidx]; qw1 = -Xtp[pidx]; qw1t = -Xttp[pidx]
        p1t = -GRAV*e1-NU*p1
        if not order2:
            q1 = -Mfs@p1+Wfs@qw1
            return p1t, q1-NU*e1, None, None
        Q = Mfs@np.column_stack([p1, p1t, p2])
        q1 = -Q[:, 0]+Wfs@qw1; q1t = -Q[:, 1]+Wfs@qw1t
        pw = (PWS*Pw@p1+Pq@qw1).reshape(NYF, NZ)
        if PZZ == 'fd':
            pzz = d2(pw, DZ, 1)
        else:   # polynomial in z through the NZ cell values with phi_z(-h) = 0 and phi_z(0) = q_FS (extrapolated to x = 0)
            qtop = 1.5*q1.reshape(NXF, NYF)[0]-0.5*q1.reshape(NXF, NYF)[1]
            pzz = pw@DZZ[:, :NZ].T + qtop[:, None]*DZZ[:, NZ][None, :]
        pxx = -(d2(pw, DX, 0)+pzz).ravel()[padloc]
        qw2 = X1*pxx - x2t(t)[pidx]
        if ycoef:
            # phi_y at joints (cell faces): (pw[j]-pw[j-1])/DX, per layer
            ok = (jcell > 0) & (jcell < NYF) & ~jwall
            py = np.zeros((NPAD+1, NZ))
            py[ok] = (pw[jcell[ok]]-pw[jcell[ok]-1])/DX
            Xl = np.where(jl >= 0, X1p[np.clip(jl, 0, None)], 0.0); Xr = np.where(jr >= 0, X1p[np.clip(jr, 0, None)], 0.0)
            Fj = -(Xr-Xl)[:, None]*py                     # joint flux per unit z: -[xi] phi_y  (= -xi_y phi_y dy)
            # spread half of each joint flux on the paddle on either side
            add_ = np.zeros((NPAD, NZ))
            m_ = jl >= 0; add_[jl[m_]] += 0.5*Fj[m_]
            m_ = jr >= 0; add_[jr[m_]] += 0.5*Fj[m_]
            layer = (np.arange(len(WM)) % NZ)              # paddle elements ordered (y, z)
            qw2 = qw2 + ycoef*add_[pidx, layer]/BPAD
        q2 = -Q[:, 2]+Wfs@qw2
        DG['pw'] = pw; DG['qw2'] = qw2; DG['q1'] = q1; DG['q1t'] = q1t
        Pp = p1.reshape(NXF, NYF); Ee = e1.reshape(NXF, NYF)
        px, py_ = d1(Pp, DX, 0), d1(Pp, DX, 1); ex, ey = d1(Ee, DX, 0), d1(Ee, DX, 1)
        lap = d2(Pp, DX, 0)+d2(Pp, DX, 1)
        divF = (ex*px+ey*py_+Ee*lap).ravel()
        grad2 = (px*px+py_*py_).ravel()+q1*q1
        DG['divF'] = divF; DG['dyn'] = -0.5*grad2-e1*q1t
        return p1t, q1-NU*e1, -GRAV*e2-0.5*grad2-e1*q1t-NU*p2, q2-divF-NU*e2
    # ---------------- RK4 ----------------
    z = np.zeros(NF); S = [z.copy(), z.copy(), z.copy(), z.copy()]
    NA = P.get('na', 2); nst = int(round(TEND/DT)); nrec = int(round(NA*T/DT))
    gx = np.array(P.get('gx', [])); gy = np.array(P.get('gy', []))
    gid = [int(np.argmin((xf-x)**2+(yf-y)**2)) for x, y in zip(gx, gy)]; SN = []
    ts = []; g1 = []; g2 = []; rec = []; vol = []; dg = []
    t = 0.
    for n in range(nst+1):
        if any(abs(t-sv) < DT/2 for sv in P.get('snap', [])): SN.append((t, S[1].copy()))
        ts.append(t); g1.append(S[1][gid].copy()); g2.append(S[3][gid].copy() if order2 else np.zeros(len(gid)))
        vol.append(S[1].sum()*DX*DX)
        if n >= nst-nrec: rec.append((S[1].copy(), S[3].copy()))
        if n == nst:
            if order2: rhs(t, *S); dg.append({k: v.copy() for k, v in DG.items()})
            break
        if order2:
            k1 = rhs(t, *S)
            if n >= nst-nrec: dg.append({k: v.copy() for k, v in DG.items()})
            k2 = rhs(t+DT/2, *[s_+DT/2*k for s_, k in zip(S, k1)])
            k3 = rhs(t+DT/2, *[s_+DT/2*k for s_, k in zip(S, k2)]); k4 = rhs(t+DT, *[s_+DT*k for s_, k in zip(S, k3)])
            S = [s_+DT/6*(a+2*b+2*c+d) for s_, a, b, c, d in zip(S, k1, k2, k3, k4)]
        else:
            f = lambda tt, p, e: rhs(tt, p, e, None, None)[:2]
            k1 = f(t, S[0], S[1]); k2 = f(t+DT/2, S[0]+DT/2*k1[0], S[1]+DT/2*k1[1])
            k3 = f(t+DT/2, S[0]+DT/2*k2[0], S[1]+DT/2*k2[1]); k4 = f(t+DT, S[0]+DT*k3[0], S[1]+DT*k3[1])
            S[0] = S[0]+DT/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); S[1] = S[1]+DT/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
        t = (n+1)*DT
        if not all(np.isfinite(s_).all() for s_ in S): log(f"UNSTABLE at t={t}"); break
        if (n+1) % 200 == 0: log(f"t={t:.1f} max|eta1|={np.abs(S[1]).max():.4f} max|eta2|={np.abs(S[3]).max():.5f}")
    log("time stepping done")
    R1 = np.array([r[0] for r in rec]); R2 = np.array([r[1] for r in rec])
    tt = np.array(ts[-len(rec):]); E1w = np.exp(1j*w*tt); E2w = np.exp(2j*w*tt)
    tr = lambda f: f[:-1].sum(0)/(len(f)-1)
    # complex amplitudes in the e^{-i w t} convention: eta = Re{c e^{-i w t}}
    c1 = 2*tr(R1*E1w[:, None]); c2 = 2*tr(R2*E2w[:, None]); m2 = tr(R2)
    out = dict(snapT=np.array([u for u,_ in SN]), snaps=np.array([v for _,v in SN]) if SN else np.zeros(0), xc=xf, yc=yf, NXF=NXF, NYF=NYF, c1=c1, c2=c2, m2=m2, ts=np.array(ts), g1=np.array(g1), g2=np.array(g2),
               gx=gx, gy=gy, vol=np.array(vol), K=K, lam=lam, T=T, H=H, DX=DX, NZ=NZ, A=APAD, cpu=time.time()-t0,
               N=N, NF=NF, cfg=json.dumps(P))
    if order2 and dg:
        for key in dg[0]:
            arr = np.array([d[key] for d in dg])
            out['h1_'+key] = 2*tr(arr*E1w.reshape((-1,)+(1,)*(arr.ndim-1)))
            out['h2_'+key] = 2*tr(arr*E2w.reshape((-1,)+(1,)*(arr.ndim-1)))
        out['padloc'] = padloc; out['NYF'] = NYF
    np.savez(P['out'], **out)
    log(f"saved {P['out']}")
    return out


if __name__ == '__main__':
    run(json.load(open(sys.argv[1])))
