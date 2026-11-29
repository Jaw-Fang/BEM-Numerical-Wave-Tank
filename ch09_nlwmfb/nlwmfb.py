"""NLWM-FB : fully nonlinear BEM flume (R2.3 algorithm, flap wavemaker, numerical beach)
+ freely floating / fixed / forced rectangular body (3 DOF) with taut tension-only spring moorings
+ active absorption at the wavemaker.

Same discretisation and conventions as NLWM R2.x (u = -grad phi, constant elements, collocation at
element midpoints, analytic G/H, Zakharov FS conditions, trapezoidal implicit time stepping with
geometric iteration, ALE free-surface nodes).

Body coupling (implicit, mode decomposition in increment form):
  BIE in increments  H (phi^n + dphi) = G q^{n+1};  on the body  q^{n+1} = -V_p^{n+1}.n_f
  => dphi = dphi_0 + sum_j V_j^{n+1} Psi_j   (4 right-hand sides, same matrix)
  body momentum (trapezoidal):  M (V^{n+1}-V^n) = dt/2 (F^n + F^{n+1})
  pressure p = rho (phi_t - |grad phi|^2/2 - g z),  phi_t = dphi/dt|mesh - V_mesh.grad phi,
  dphi/dt|mesh^{n+1} = -FID^n + 2 dphi/dt   ->  the dphi part is solved implicitly (added-mass term).
"""
import numpy as np, sys, os, time, json, argparse

GV = 9.81; RHO = 1000.0; PI = np.pi


def kdisp(w, h):
    k = w*w/GV
    for _ in range(300): k = w*w/GV/np.tanh(k*h)
    return k


def fmat(X, Y, N):
    XM = (X[:N]+X[1:N+1])/2; YM = (Y[:N]+Y[1:N+1])/2
    xp = XM[:, None]; yp = YM[:, None]
    x1 = X[None, :N]; y1 = Y[None, :N]; x2 = X[None, 1:N+1]; y2 = Y[None, 1:N+1]
    SL = np.sqrt((x2-x1)**2+(y2-y1)**2); tx = (x2-x1)/SL; ty = (y2-y1)/SL
    s1 = (x1-xp)*tx+(y1-yp)*ty; s2 = (x2-xp)*tx+(y2-yp)*ty
    d = ((x1-xp)*(y2-yp)-(x2-xp)*(y1-yp))/SL
    big = np.abs(d) > 1e-12*SL
    dd = np.where(big, d, 1.0)
    with np.errstate(divide='ignore', invalid='ignore'):
        Hm = np.where(big, -(np.arctan(s2/dd)-np.arctan(s1/dd)), 0.0)
        FG = lambda s: 0.5*s*np.log(s*s+dd*dd)-s+dd*np.arctan(s/dd)
        FG0 = lambda s: np.where(s != 0, s*np.log(np.abs(np.where(s != 0, s, 1.0)))-s, 0.0)
        Gm = np.where(big, -(FG(s2)-FG(s1)), -(FG0(s2)-FG0(s1)))
    i = np.arange(N)
    ax = (X[1:N+1]-X[:N])/2; ay = (Y[1:N+1]-Y[:N])/2; sr = np.sqrt(ax*ax+ay*ay)
    Gm[i, i] = 2*sr*(np.log(1/sr)+1); Hm[i, i] = PI
    return Gm, Hm


def graded(a, b, dx_near, dx_far, near_at, Lnear=4.0, Ltr=4.0):
    """node coordinates from a to b; fine spacing within Lnear of the end 'near_at' ('a' or 'b')"""
    L = abs(b-a)
    if near_at is None:
        n = int(round(L/dx_far)); return np.linspace(a, b, n+1)
    s = [0.0]
    while s[-1] < L:
        q = s[-1]; f = min(max((q-Lnear)/Ltr, 0), 1); s.append(q+dx_near+(dx_far-dx_near)*f)
    s = np.array(s); s = s*L/s[-1]
    if near_at == 'a': return a+np.sign(b-a)*s
    return b-np.sign(b-a)*s[::-1]


class Flume:
    def __init__(s, c):
        s.c = c
        h = c['h']; s.h = h; s.T = c['T']; s.S = c['S']; s.dt = c['dt']
        s.w = 2*PI/s.T; s.k = kdisp(s.w, h); s.WL = 2*PI/s.k
        s.body = c.get('body', 'none')            # none | fixed | free | forced
        s.Ltot = c['Lwork']+c['absl']*s.WL if c.get('Ltot') is None else c['Ltot']
        s.XD0 = s.Ltot-c['absl']*s.WL
        s.build_mesh()

    # ------------------------------------------------------------------ mesh
    def build_mesh(s):
        c = s.c; h = s.h; nw = c.get('nw', 8)
        P = []; seg = {}
        def add(name, xs, zs):
            i0 = len(P)
            for i in range(len(xs)-1): P.append((xs[i], zs[i]))
            seg[name] = np.arange(i0, len(P))
        add('P', np.zeros(nw+1), np.linspace(0, -h, nw+1)*np.r_[np.ones(nw+1)])     # paddle (top -> bottom)
        xb = c['xbot'](s.Ltot) if callable(c.get('xbot')) else np.linspace(0, s.Ltot, c['nbot']+1)
        add('B', xb, -h+0*xb)
        add('W', s.Ltot+np.zeros(nw+1), np.linspace(-h, 0, nw+1))
        if s.body == 'none':
            xf = c['xfs'](0, s.Ltot)
            add('F', xf[::-1], 0*xf)
            s.FSEG = [seg['F']]
        else:
            B = c['B']; d = c['d']; b = B/2; xc = c['xc']; s.b, s.d, s.xc = b, d, xc
            xr = c['xfs'](xc+b, s.Ltot, near='a')
            add('FR', xr[::-1], 0*xr)
            # body right wall (waterline -> corner), bottom (right -> left), left wall (corner -> waterline)
            fw = 0.5*(1-np.cos(PI*np.linspace(0, 1, c['nwb']+1)))
            fb = 0.5*(1-np.cos(PI*np.linspace(0, 1, c['nbb']+1)))
            s.fw = fw; s.fb = fb
            add('BR', xc+b+0*fw, 0-d*fw)
            add('BB', xc+b-B*fb, -d+0*fb)
            add('BL', xc-b+0*fw, -d+d*fw)
            xl = c['xfs'](0, xc-b, near='b')
            add('FL', xl[::-1], 0*xl)
            s.FSEG = [seg['FR'], seg['FL']]
            s.BODY = np.r_[seg['BR'], seg['BB'], seg['BL']]
        P.append(P[0])
        P = np.array(P); s.N = len(P)-1
        s.X = P[:, 0].copy(); s.Y = P[:, 1].copy(); s.X0 = s.X.copy()
        s.seg = seg; s.EP = seg['P']; s.EW = seg['W']
        s.F = np.concatenate(s.FSEG); s.NF = len(s.F)
        s.XM = (s.X[:s.N]+s.X[1:])/2; s.YM = (s.Y[:s.N]+s.Y[1:])/2
        # neighbours for the x-derivative along the FS (one-sided at segment ends)
        ia = []; ib = []; off = 0
        for sg in s.FSEG:
            n = len(sg); r = np.arange(n)+off
            ia += list(np.r_[r[0], r[:-2], r[-2]]); ib += list(np.r_[r[1], r[2:], r[-1]]); off += n
        s.ia = np.array(ia); s.ib = np.array(ib)

    # ------------------------------------------------------------------ helpers
    def wfun(s, xx, XL):
        return np.where((XL > 0) & (xx < XL), 0.5*(1+np.cos(PI*xx/XL)), 0.0)

    def parea(s):
        xs = s.X[:s.N]; ys = s.Y[:s.N]; return 0.5*np.sum(xs*np.roll(ys, -1)-np.roll(xs, -1)*ys)


def run(c):
    fl = Flume(c); h = fl.h; N = fl.N; DT = fl.dt; SIGMA = fl.w; S = fl.S; TT = fl.T
    X, Y, X0 = fl.X, fl.Y, fl.X0
    F = fl.F; NF = fl.NF; EP = fl.EP; EW = fl.EW
    N1 = len(EP); N3 = len(EW)
    XLW = c.get('XLW', 3.0); XLB = c.get('XLB', 3.0); TOL = c.get('TOL', 1e-5); MAXIT = 100
    IABS = c.get('iabs', 1); ALPHA = c.get('alpha', 1.0); XEND = fl.Ltot; XD0 = fl.XD0
    TRAMP = c.get('nramp', 1)*TT
    body = fl.body
    outd = c['out']; os.makedirs(outd, exist_ok=True)
    # ---- body data
    if body != 'none':
        b, d, xc = fl.b, fl.d, fl.xc
        BODY = fl.BODY; BR, BB, BL = fl.seg['BR'], fl.seg['BB'], fl.seg['BL']
        Mb = c['M']; IG = c['IG']
        MM = np.diag([Mb, Mb, IG])
        pose = np.array([xc, 0.0, 0.0])+np.array(c.get('pose0', [0, 0, 0]))   # XG, ZG, theta (G = CG, at SWL centre at rest)
        Vb = np.array(c.get('V0', [0, 0, 0]), float)
        moor = c.get('moor')
        if moor:
            AN = [np.array([xc-b-(h-d), -h]), np.array([xc+b+(h-d), -h])]
            FLd = [np.array([-b, -d]), np.array([b, -d])]      # body-fixed fairleads (rel. to G)
            ell = (h-d)*np.sqrt(2); T0 = moor['T0']; kk = moor['k']; ell0 = ell-T0/kk
    # ---- absorption
    ABSORB = c.get('absorb', None)
    if ABSORB:
        tgt = np.loadtxt(ABSORB['target'])                 # t, eta_m (no-body/no-reflection run)
        ABA, ABB = ABSORB.get('A', 0.0), ABSORB.get('B', 0.0)
    Xc = 0.0; Uc = 0.0; etac_prev = 0.0; etac = 0.0; hist = []
    # ---- arrays (FS arrays 0..NF-1 in F order)
    FI = np.zeros(N); FID = np.zeros(N); DPHI = np.zeros(N)
    ET = np.zeros(NF); ETD = np.zeros(NF); DETA = np.zeros(NF); ZETP = np.zeros(NF); UM = np.zeros(NF)
    KSID = np.zeros(N1)
    AREA0 = fl.parea()
    XG = c.get('gauges', [2.0*k for k in range(1, 16)])
    Fstart = F                                         # start nodes of FS elements
    NODG = [Fstart[np.argmin(np.abs(X[Fstart]-xg))] for xg in XG]
    NODM = F[-1]                                       # absorption measuring node (first FS node off the paddle)
    st = dict(DISPC=0.0)

    # ---------------------------------------------------------------- geometry
    def body_nodes(pose_, ywlR, ywlL):
        """set body nodes (and waterline nodes) for pose and waterline elevations; return waterline x"""
        XGb, ZGb, th = pose_; cs, sn = np.cos(th), np.sin(th)
        def glob(xi, ze): return XGb+xi*cs-ze*sn, ZGb+xi*sn+ze*cs
        zeR = (ywlR-ZGb-b*sn)/cs; zeL = (ywlL-ZGb+b*sn)/cs
        # right wall: nodes BR[0] (waterline) ... BR[-1], then corner = BB[0]
        ze = zeR+(-d-zeR)*fl.fw[:-1]; xg_, zg_ = glob(b+0*ze, ze); X[BR] = xg_; Y[BR] = zg_
        xi = b-2*b*fl.fb[:-1]; xg_, zg_ = glob(xi, -d+0*xi); X[BB] = xg_; Y[BB] = zg_
        ze = -d+(zeL+d)*fl.fw[:-1]; xg_, zg_ = glob(-b+0*ze, ze); X[BL] = xg_; Y[BL] = zg_
        xwL, zwL = glob(-b, zeL)                           # waterline left node = BL[-1]+1
        X[BL[-1]+1] = xwL; Y[BL[-1]+1] = zwL
        return X[BR[0]], xwL

    def geom(E, DISP, VEL, pose_=None, Vb_=None):
        """free-surface Y from element elevations E, wavemaker, body, ALE positions, UM"""
        # FS node elevations per segment
        off = 0; ends = []
        for sg in fl.FSEG:
            n = len(sg); e = E[off:off+n]
            Y[sg[1:]] = (e[1:]+e[:-1])/2
            Y[sg[0]] = 1.5*e[0]-0.5*e[1]
            Y[sg[-1]+1] = 1.5*e[-1]-0.5*e[-2]
            ends.append((sg[0], sg[-1]+1)); off += n
        Y[0] = Y[N]
        # paddle nodes
        for i in range(1, N1): Y[i] = -h+(Y[0]+h)*(N1-i)/N1
        for k in range(0, N1): X[k] = X0[k]+DISP*(Y[k]+h)/h
        X[N] = X[0]
        # end wall
        w0 = EW[0]
        for i in range(1, N3): Y[w0+i] = -h+(Y[w0+N3]+h)*i/N3
        # body (waterline nodes and body nodes)
        if body != 'none':
            ywlR = Y[fl.seg['FR'][-1]+1]; ywlL = Y[fl.seg['FL'][0]]
            xwR, xwL = body_nodes(pose_, ywlR, ywlL)
            DXR = xwR-(xc+b); DXL = xwL-(xc-b)
            XGb, ZGb, th = pose_
            uR = Vb_[0]-Vb_[2]*(ywlR-ZGb); uL = Vb_[0]-Vb_[2]*(ywlL-ZGb)
        # FS node x (ALE): wavemaker part + body part
        Fs = F
        X[Fs] = X0[Fs]+DISP*fl.wfun(X0[Fs]-X0[N], XLW)
        W1 = fl.wfun(X0[Fs]-X0[N], XLW); W2 = fl.wfun(X0[Fs+1]-X0[N], XLW)
        W2 = np.where(Fs+1 == N, (Y[0]+h)/h, W2)
        um_p = VEL*0.5*(W1+W2); um_b = np.zeros(NF)
        if body != 'none':
            FR, FL = fl.seg['FR'], fl.seg['FL']
            wR1 = fl.wfun(np.abs(X0[FR]-(xc+b)), XLB); wR2 = fl.wfun(np.abs(X0[FR+1]-(xc+b)), XLB)
            X[FR] += DXR*wR1
            wL1 = fl.wfun(np.abs(X0[FL]-(xc-b)), XLB); wL2 = fl.wfun(np.abs(X0[FL+1]-(xc-b)), XLB)
            X[FL[1:]] += DXL*wL1[1:]
            X[FL[0]] = xwL
            nR = len(FR)
            um_b[:nR] = uR*0.5*(wR1+wR2); um_b[nR:] = uL*0.5*(wL1+wL2)
        X[N] = X[0]
        fl.XM[:] = (X[:N]+X[1:])/2; fl.YM[:] = (Y[:N]+Y[1:])/2
        return um_p, um_b

    # ---------------------------------------------------------------- body helpers
    def normals():
        dX = X[1:]-X[:N]; dY = Y[1:]-Y[:N]; ds = np.hypot(dX, dY)
        return dY/ds, -dX/ds, ds                       # outward (out of fluid)

    def body_modes(pose_):
        nx, nz, ds = normals(); k = BODY
        xm, zm = fl.XM[k], fl.YM[k]
        e = [np.ones_like(xm), 0*xm], [0*xm, np.ones_like(xm)], [-(zm-pose_[1]), xm-pose_[0]]
        q = [-(ex*nx[k]+ez*nz[k]) for ex, ez in e]        # q for unit V_j (u=-grad phi: q = -V.n_f)
        Nf = np.array([nx[k]*ds[k], nz[k]*ds[k], ((xm-pose_[0])*nz[k]-(zm-pose_[1])*nx[k])*ds[k]])  # generalised n_f ds
        return np.array(q), Nf, nx[k], nz[k], ds[k]

    def tangential(phi_body):
        """phi_s along body contour (direction of element ordering), per face"""
        out = np.zeros(len(BODY)); off = 0
        for sg in (BR, BB, BL):
            n = len(sg); p = phi_body[off:off+n]
            sm = np.cumsum(np.r_[0, np.hypot(np.diff(fl.XM[sg]), np.diff(fl.YM[sg]))])
            out[off:off+n] = np.gradient(p, sm); off += n
        return out

    def mooring(pose_):
        Fm = np.zeros(3); Tl = []
        if not moor: return Fm, [0, 0]
        XGb, ZGb, th = pose_; cs, sn = np.cos(th), np.sin(th)
        for A, f in zip(AN, FLd):
            P = np.array([XGb+f[0]*cs-f[1]*sn, ZGb+f[0]*sn+f[1]*cs])
            v = A-P; l = np.hypot(*v); e = v/l
            T_ = kk*(l-ell0) if l > ell0 else 0.0
            Fv = T_*e; r = P-np.array([XGb, ZGb])
            Fm += np.array([Fv[0], Fv[1], r[0]*Fv[1]-r[1]*Fv[0]]); Tl.append(T_)
        return Fm, Tl

    def body_force_rest(phi_new, FIDold, q_b, pose_, Vb_, Vmesh):
        """F_p^{n+1} excluding the 2 dphi/dt term : rho int (-FID^n - Vmesh.grad phi - |grad phi|^2/2 - g z) n_f ds"""
        _, Nf, nx, nz, ds = body_modes(pose_)
        ps = tangential(phi_new[BODY])
        tx, tz = -nz, nx                                     # tangent consistent with element direction? (dX,dY)/ds
        dX = X[BODY+1]-X[BODY]; dY = Y[BODY+1]-Y[BODY]; tx, tz = dX/ds, dY/ds
        gx = q_b*nx+ps*tx; gz = q_b*nz+ps*tz                 # grad phi
        pr = (-FIDold[BODY]-(Vmesh[:, 0]*gx+Vmesh[:, 1]*gz)-0.5*(gx*gx+gz*gz)-GV*fl.YM[BODY])
        return RHO*(Nf@pr), Nf

    # ---------------------------------------------------------------- interior potential / Morison
    def phi_interior(P, phi, q):
        """phi(p) = (1/2pi)[sum theta_pj phi_j - sum I_pj q_j]  (same kernels as fmat)"""
        x1 = X[:N]; y1 = Y[:N]; x2 = X[1:N+1]; y2 = Y[1:N+1]
        SL = np.hypot(x2-x1, y2-y1); tx = (x2-x1)/SL; ty = (y2-y1)/SL
        out = []
        for xp, yp in P:
            s1 = (x1-xp)*tx+(y1-yp)*ty; s2 = (x2-xp)*tx+(y2-yp)*ty
            dd = ((x1-xp)*(y2-yp)-(x2-xp)*(y1-yp))/SL
            th = np.arctan(s2/dd)-np.arctan(s1/dd)
            FG = lambda s_: 0.5*s_*np.log(s_*s_+dd*dd)-s_+dd*np.arctan(s_/dd)
            out.append((th@phi-(FG(s2)-FG(s1))@q)/(2*PI))
        return np.array(out)

    def grad_interior(P, phi, q, dl=1e-4):
        P = np.asarray(P); g = np.zeros_like(P)
        for j, e in enumerate(([dl, 0], [0, dl])):
            g[:, j] = (phi_interior(P+e, phi, q)-phi_interior(P-e, phi, q))/(2*dl)
        return g

    MOR = c.get('morison')
    if MOR and body != 'none' and moor:
        gx_, gw_ = np.polynomial.legendre.leggauss(MOR.get('npts', 8))
        sfr = 0.05+0.9*(gx_+1)/2; swt = 0.9*gw_/2         # fractions along line from anchor
        mor_state = dict(u_prev=None)

    def fairlead_pos(pose_):
        XGb, ZGb, th = pose_; cs, sn = np.cos(th), np.sin(th)
        return [np.array([XGb+f[0]*cs-f[1]*sn, ZGb+f[0]*sn+f[1]*cs]) for f in FLd]

    def morison(pose_, Vb_, phi, q, Ab_):
        """normal Morison load on each straight chain, fairlead share -> generalised body force"""
        Fm = np.zeros(3); info = []
        PF = fairlead_pos(pose_); XGb, ZGb, _ = pose_
        pts = []; geo = []
        for A, P in zip(AN, PF):
            v = P-A; l = np.hypot(*v); t = v/l; nn = np.array([-t[1], t[0]])
            for f in sfr: pts.append(A+f*v)
            geo.append((A, P, l, t, nn))
        u = -grad_interior(pts, phi, q)                        # u = -grad phi
        if mor_state['u_prev'] is None: mor_state['u_prev'] = u.copy()
        ud = (u-mor_state['u_prev'])/DT; mor_state['u_prev'] = u.copy()
        dn, Deq, CD, CM, CA = MOR['d'], MOR['Deq'], MOR['CD'], MOR['CM'], MOR['CA']
        Aeq = PI*Deq**2/4; m = len(sfr)
        for i, (A, P, l, t, nn) in enumerate(geo):
            r = P-np.array([XGb, ZGb])
            vP = np.array([Vb_[0]-Vb_[2]*r[1], Vb_[1]+Vb_[2]*r[0]]); aP = np.array([Ab_[0]-Ab_[2]*r[1], Ab_[1]+Ab_[2]*r[0]])
            un = u[i*m:(i+1)*m]@nn; udn = ud[i*m:(i+1)*m]@nn
            vn = sfr*(vP@nn); an = sfr*(aP@nn)                  # line velocity varies linearly from the anchor
            fn = RHO*CM*Aeq*udn-RHO*CA*Aeq*an+0.5*RHO*CD*dn*np.abs(un-vn)*(un-vn)
            Rf = l*np.sum(swt*fn*sfr)                          # fairlead share of the normal load
            Fv = Rf*nn
            Fm += np.array([Fv[0], Fv[1], r[0]*Fv[1]-r[1]*Fv[0]])
            info.append(l*np.sum(swt*fn))
        return Fm, info

    # ---------------------------------------------------------------- wavemaker
    def wavemaker(T):
        if T < TRAMP: R = 0.5*(1-np.cos(PI*T/TRAMP)); DR = 0.5*PI/TRAMP*np.sin(PI*T/TRAMP)
        else: R, DR = 1.0, 0.0
        if c.get('paddle_off'): R, DR = 0.0, 0.0
        DISP = -S*R*np.cos(SIGMA*T); VEL = S*(R*SIGMA*np.sin(SIGMA*T)-DR*np.cos(SIGMA*T))
        if c.get('x2') is not None:                    # ICTRL = 1 : second-order control (as NLWM CALV)
            X2R, X2I = c['x2'].real, c['x2'].imag
            C2 = X2R*np.cos(2*SIGMA*T)+X2I*np.sin(2*SIGMA*T)
            C2D = 2*SIGMA*(-X2R*np.sin(2*SIGMA*T)+X2I*np.cos(2*SIGMA*T))
            DISP = DISP+R*R*C2; VEL = VEL+2*R*DR*C2+R*R*C2D
        return DISP, VEL

    # ---------------------------------------------------------------- output
    f9 = open(outd+'/dataf9.txt', 'w')
    f9.write('# T, WAVEMAKER TOP DISP, ETA AT X='+''.join('%10.4f' % X[k] for k in NODG)+'\n')
    f9.write('#   ... LAST COLUMN = (DOMAIN AREA - INITIAL)\n')
    fb = open(outd+'/body.txt', 'w') if body != 'none' else None
    if fb: fb.write('# t XG ZG theta U W Omega Fpx Fpz Mp T1 T2 FmorX FmorZ FmorM Nmor1 Nmor2 iters\n')
    fa = open(outd+'/paddle.txt', 'w'); fa.write('# t DISP VEL eta_m Xc Uc\n')
    json.dump({k: v for k, v in c.items() if not callable(v)}, open(outd+'/config.json', 'w'), indent=1, default=str)

    # initial geometry
    Vb_now = Vb.copy() if body != 'none' else None
    pose_now = pose.copy() if body != 'none' else None
    geom(ET, 0.0, 0.0, pose_now, Vb_now)
    if body != 'none':
        Fp0, _ = body_force_rest(FI, FID, np.zeros(len(BODY)), pose_now, Vb_now, np.zeros((len(BODY), 2)))
        Fm0, Tl0 = mooring(pose_now)
        Fn = Fp0+Fm0+np.array([0, -Mb*GV, 0])        # total force at time n (static check)
        print('static force imbalance (N/m, N):', Fn)
        Fn_tot = Fn.copy()
        REL = c.get('release')                     # smooth release of an initially displaced body
        Fhold0 = -Fn.copy() if REL else np.zeros(3)
        def hold(t):
            if not REL or t >= REL: return 0*Fhold0
            return Fhold0*(1-0.5*(1-np.cos(PI*t/REL)))
        Fn_tot = Fn+Fhold0
    t0 = time.time(); itertot = 0; NDT = c['ndt']; Fmor = np.zeros(3)
    forced = c.get('forced')
    for IJ in range(1, NDT+1):
        T = IJ*DT
        DISP, VEL = wavemaker(T)
        if ABSORB and T > DT:
            DISP += Xc; VEL += Uc
        DETA[:] = ETD*DT; DPHI[:] = FID*DT
        Vnew = posen = None
        if body != 'none':
            pose_old = pose_now.copy(); V_old = Vb_now.copy()
            XMb_old = np.c_[fl.XM[BODY], fl.YM[BODY]].copy()
            if body == 'fixed': Vnew = np.zeros(3)
            elif body == 'forced': Vnew = forced(T)
            else: Vnew = V_old.copy()
            posen = pose_old+DT/2*(V_old+Vnew)
        um_p, um_b = geom(ET, DISP, VEL, posen if body != 'none' else None, Vnew if body != 'none' else None)
        UM[:] = um_p+um_b
        ITER = 0
        while True:
            ITER += 1
            Gm, Hm = fmat(X, Y, N)
            # wavemaker (Neumann)
            dx = -(X[EP+1]-X[EP]); dy = Y[EP+1]-Y[EP]; ds = np.sqrt(dx*dx+dy*dy)
            if ITER == 1: KSID[:] = VEL*(fl.YM[EP]+h)/h      # as NLWM (CALV, once per step)
            RHS = -(Gm[:, EP]*(dy/ds*KSID)).sum(1)
            RHS -= Hm@FI
            # kinematic
            K = F; dx = -(X[K+1]-X[K]); dy = Y[K+1]-Y[K]; ds = np.sqrt(dx*dx+dy*dy); etax = -dy/dx
            NU = np.zeros(NF)
            if IABS == 1:
                xm = fl.XM[K]; NU = np.where(xm > XD0, ALPHA*SIGMA*((xm-XD0)/(XEND-XD0))**2, 0.0)
            RHS += Gm[:, K]@(dx/ds*(ETD+UM*etax-NU*ET))
            Gk = Gm[:, K]*(dx/ds*(2/DT+NU))
            # dynamic
            en2 = (dx/ds)**2
            RK = -ds*(2/DT+NU)
            FIS = FI+DPHI
            PX = (FIS[F[fl.ib]]-FIS[F[fl.ia]])/(fl.XM[F[fl.ib]]-fl.XM[F[fl.ia]])
            QS = -ETD+2*DETA/DT-etax*(PX+UM)
            FD = (-FID[K]-GV*ET+0.5*en2*QS*QS-0.5*PX*PX-UM*PX-2*en2*QS*DETA/DT)*ds+NU*FI[K]*ds
            RL = (GV-2*en2*QS/DT)*ds
            Hm[:, K] -= Gk*(RK/RL)
            RHS -= Gk@(FD/RL)
            if body != 'none':
                qm, Nf, nxb, nzb, dsb = body_modes(posen)
                Rm = Gm[:, BODY]@qm.T                       # N x 3 (unit body velocities)
                sol = np.linalg.solve(Hm, np.c_[RHS, Rm])
                d0 = sol[:, 0]; Psi = sol[:, 1:]
                if body == 'free':
                    # implicit momentum:  M (V - Vo) = dt/2 (Fn + F_rest + rho Nf (2 dphi/dt))
                    Vmesh = (np.c_[fl.XM[BODY], fl.YM[BODY]]-XMb_old)/DT
                    phi_new = FI+d0+Psi@Vnew
                    q_b = qm.T@Vnew
                    Fr, _ = body_force_rest(phi_new, FID, q_b, posen, Vnew, Vmesh)
                    Fm, Tl = mooring(posen)
                    Fext = Fr+Fm+np.array([0, -Mb*GV, 0])+Fmor+hold(T)
                    Aimp = MM-RHO*(Nf@Psi[BODY])          # 'added mass' of the increment formulation
                    rhs = MM@V_old+DT/2*(Fn_tot+Fext)+RHO*(Nf@d0[BODY])
                    Vit = np.linalg.solve(Aimp, rhs)
                    dV = np.abs(Vit-Vnew).max(); Vnew = Vit
                    posen = pose_old+DT/2*(V_old+Vnew)
                else:
                    dV = 0.0
                FK = d0+Psi@Vnew
            else:
                FK = np.linalg.solve(Hm, RHS); dV = 0.0
            # UPDSOL
            ZET = (FD-RK*FK[K])/RL
            if ITER > 10: ZET = 0.5*(ZET+ZETP)
            ZETMAX = np.abs(ZET).max(); DIFMAX = np.abs(ZET-ZETP).max() if ITER > 1 else 0.0
            ZETP[:] = ZET; DETA[:] = ZET
            ETDZZ = -ETD+2*ZET/DT; ETZZ = ET+ZET
            DPHI[:] = FK
            _, um_b = geom(ETZZ, DISP, VEL, posen if body != 'none' else None, Vnew if body != 'none' else None)
            UM[:] = um_p+um_b
            if IJ == 1 and c.get('dump1'): print(' it', ITER, DIFMAX, ZETMAX)
            ICONV = 0
            if ITER > 1 and DIFMAX <= TOL*max(ZETMAX, 1e-12) and dV <= 1e-6: ICONV = 1
            if ITER >= 100 and DIFMAX <= 1e-3*max(ZETMAX, 1e-12): ICONV = 1
            if ICONV == 1: break
            if ITER >= MAXIT: print('NO CONVERGENCE', IJ, DIFMAX, dV); f9.close(); sys.exit(1)
        itertot += ITER
        if IJ == 1 and c.get('dump1'): np.savetxt(c['dump1'], np.c_[np.arange(N), FK, fl.XM, fl.YM]); print('ITER step1', ITER)
        ETD[:] = ETDZZ; ET[:] = ETZZ
        FI += FK; FID[:] = -FID+2*FK/DT
        DAREA = fl.parea()-AREA0
        f9.write('%9.4f' % T+''.join('%15.6E' % v for v in [X[0]-X0[0]]+[Y[k] for k in NODG]+[DAREA])+'\n')
        if body != 'none':
            # forces at n+1 with final values (pressure force using FID^{n+1})
            qm, Nf, nxb, nzb, dsb = body_modes(posen)
            Vmesh = (np.c_[fl.XM[BODY], fl.YM[BODY]]-XMb_old)/DT
            q_b = qm.T@Vnew
            Fp, _ = body_force_rest(FI, -FID, q_b, posen, Vnew, Vmesh)      # -(-FID) = +FID
            Fm, Tl = mooring(posen)
            minfo = [0.0, 0.0]
            if MOR and moor:
                # full q at n+1 for the interior representation
                qf = np.zeros(N)
                dxp = -(X[EP+1]-X[EP]); dyp = Y[EP+1]-Y[EP]; qf[EP] = -(dyp/np.hypot(dxp, dyp))*KSID
                K = F; dxk = -(X[K+1]-X[K]); dyk = Y[K+1]-Y[K]; dsk = np.hypot(dxk, dyk); etx = -dyk/dxk
                NUf = np.where(fl.XM[K] > XD0, ALPHA*SIGMA*((fl.XM[K]-XD0)/(XEND-XD0))**2, 0.0) if IABS == 1 else 0*ET
                qf[K] = dxk/dsk*(-ETD+UM*etx-NUf*ET)
                qf[BODY] = qm.T@Vnew
                Fmor, minfo = morison(posen, Vnew, FI, qf, (Vnew-V_old)/DT)
            Fn_tot = Fp+Fm+np.array([0, -Mb*GV, 0])+Fmor+hold(T)
            pose_now = posen; Vb_now = Vnew
            fb.write('%9.4f' % T+''.join('%15.6E' % v for v in list(posen)+list(Vnew)+list(Fp)+list(Tl)+list(Fmor)+list(minfo))+' %d\n' % ITER)
        # active absorption (for next step)
        etam = Y[NODM]
        if ABSORB and ABSORB.get('mode') == 'harm':
            # harmonic absorption: fit eta_c over the last period (mean + m = 1..nh), absorb each harmonic
            # with its own linear transfer 1/D(m w); evaluate the harmonic model at the next time level
            et_t = np.interp(T, tgt[:, 0], tgt[:, 1]); hist.append((T, etam-et_t))
            Wp = ABSORB.get('Tfit', TT)
            if T >= Wp-1e-9:
                hh = np.array(hist[-int(round(Wp/DT)):]); tt_ = hh[:, 0]
                Mx = [np.ones_like(tt_)]+[f(m*SIGMA*tt_) for m in range(1, len(ABSORB['Dinv'])+1) for f in (np.cos, np.sin)]
                cf = np.linalg.lstsq(np.column_stack(Mx), hh[:, 1], rcond=None)[0]
                tn = T+DT; Uc = 0.0; Xc = 0.0
                for m, zi in enumerate(ABSORB['Dinv'], start=1):
                    Em = cf[2*m-1]+1j*cf[2*m]; Um = -zi*Em
                    Uc += (Um*np.exp(-1j*m*SIGMA*tn)).real; Xc += (Um/(-1j*m*SIGMA)*np.exp(-1j*m*SIGMA*tn)).real
                ramp = min(1.0, (T-Wp)/Wp+DT/Wp) if ABSORB.get('ramp', True) else 1.0
                Uc *= ramp; Xc *= ramp
        elif ABSORB:
            et_t = np.interp(T, tgt[:, 0], tgt[:, 1])
            etac_prev = etac; etac = etam-et_t
            detac = (etac-etac_prev)/DT
            Uc_new = -(ABA*etac-ABB/SIGMA*detac)
            Xc = Xc+DT/2*(Uc+Uc_new)-DT/ABSORB.get('tau', 1e9)*Xc; Uc = Uc_new
        fa.write('%9.4f %14.6E %14.6E %14.6E %14.6E %14.6E\n' % (T, DISP, VEL, etam, Xc, Uc))
        if IJ % 100 == 0:
            print(f'step {IJ} t={T:.2f} it/step {itertot/IJ:.2f} ({time.time()-t0:.0f}s)', flush=True)
    f9.close(); fa.close()
    if fb: fb.close()
    print('done', time.time()-t0)
