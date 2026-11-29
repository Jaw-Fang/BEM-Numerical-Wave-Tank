"""
nlbem3d.py -- 3D fully nonlinear potential-flow BEM wave basin (Book 3, Ch.8 feasibility)
Conventions (book): u = -grad Phi, z up, SWL z = 0, flat bottom z = -h (image source, not meshed).
Basin 0<x<Lx, 0<y<W. Paddles on x = 0 (segments along y, piston), other walls reflecting.
Constant panels on bilinear (curved) quadrilaterals; collocation at parametric centre.
Integral equation: c Phi_i + int Phi dG/dn dS = int G q dS, G = 1/(4 pi r) + image, q = dPhi/dn (outward).
Free surface: semi-Lagrangian, nodes move vertically (x,y fixed); unknowns eta, Phi~ at cell centres.
   eta_t   = -q sqrt(1+|grad eta|^2)                         - nu*eta
   Phi~_t  = g eta + 1/2 |grad Phi|^2 + Phi_z eta_t(kin)     - nu*Phi~
Paddle: kept at mean position x = 0; dPhi/dn = xi_t + xi*Phi_xx - xi_y*Phi_y (Taylor correction, 2nd order;
   the last term is the seam flux of segmented paddles, Ch.7 (7-14), added 2026-11-27),
   Phi_xx = -(Phi_yy + Phi_zz) from the paddle potential of the previous stage.
Time integration: RK4.
"""
import numpy as np, time, sys
from scipy.linalg import lu_factor, lu_solve

g = 9.81
FOURPI = 4*np.pi
# Gauss rules on [-1,1]
def gl(n):
    x, w = np.polynomial.legendre.leggauss(n); return x, w
G2 = gl(2); G8 = gl(8); G6 = gl(6)

class Basin:
    def __init__(s, Lx, W, h, nx, ny, nz, T, S, theta_deg=0.0, nseg=None, seg_y=(None, None),
                 xd=None, alpha=1.0, ramp=3.0, paddle_corr=True, near_fac=2.5, seam=True):
        s.Lx, s.W, s.h, s.nx, s.ny, s.nz = Lx, W, h, nx, ny, nz
        s.dx, s.dy = Lx/nx, W/ny
        s.T, s.S = T, S; s.w = 2*np.pi/T
        from scipy.optimize import brentq
        s.K = brentq(lambda k: s.w**2 - g*k*np.tanh(k*h), 1e-9, 100)
        s.theta = np.radians(theta_deg); s.ramp = ramp*T
        s.xd, s.alpha = xd, alpha; s.paddle_corr = paddle_corr; s.near_fac = near_fac; s.seam = seam
        s.xc = (np.arange(nx)+0.5)*s.dx; s.yc = (np.arange(ny)+0.5)*s.dy
        # paddle segments = wall columns on x=0 between seg_y
        y0, y1 = seg_y; y0 = 0 if y0 is None else y0; y1 = W if y1 is None else y1
        s.pad_on = (s.yc > y0) & (s.yc < y1)
        X, Y = np.meshgrid(s.xc, s.yc, indexing='ij')
        s.nu = np.zeros((nx, ny))
        if xd is not None:
            s.nu = np.where(X > xd, alpha*s.w*((X-xd)/(Lx-xd))**2, 0.0)
        s.build_topology()

    # ---------------- geometry ----------------
    def node_eta(s, eta):
        """corner-node elevations from cell-centre eta (linear extrapolation at walls)"""
        e = np.pad(eta, 1, mode='edge')
        e[0, :] = 2*e[1, :]-e[2, :]; e[-1, :] = 2*e[-2, :]-e[-3, :]
        e[:, 0] = 2*e[:, 1]-e[:, 2]; e[:, -1] = 2*e[:, -2]-e[:, -3]
        return 0.25*(e[:-1, :-1]+e[1:, :-1]+e[:-1, 1:]+e[1:, 1:])   # (nx+1, ny+1)

    def build_topology(s):
        nx, ny, nz = s.nx, s.ny, s.nz
        s.nfs = nx*ny
        s.walls = []   # (name, ncol, normal sign info)
        # order: FS, x0 wall (paddle), xL wall, y0 wall, yW wall
        s.nx0 = ny*nz; s.nxL = ny*nz; s.ny0 = nx*nz; s.nyW = nx*nz
        s.N = s.nfs+s.nx0+s.nxL+s.ny0+s.nyW
        s.i_x0 = s.nfs; s.i_xL = s.i_x0+s.nx0; s.i_y0 = s.i_xL+s.nxL; s.i_yW = s.i_y0+s.ny0

    def panels(s, eta):
        """return corner array P (N,4,3) ordered so that (P1-P0)x(P3-P0) points outward"""
        nx, ny, nz, h = s.nx, s.ny, s.nz, s.h
        en = s.node_eta(eta)
        xs = np.arange(nx+1)*s.dx; ys = np.arange(ny+1)*s.dy
        P = np.zeros((s.N, 4, 3))
        # free surface: normal +z  -> corners counter-clockwise seen from above
        I, J = np.meshgrid(np.arange(nx), np.arange(ny), indexing='ij'); I = I.ravel(); J = J.ravel()
        k = 0
        for a, (di, dj) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))):
            P[:s.nfs, a, 0] = xs[I+di]; P[:s.nfs, a, 1] = ys[J+dj]; P[:s.nfs, a, 2] = en[I+di, J+dj]
        def wall(i0, col_xy, top, order):
            # col_xy: (ncol+1, 2) horizontal node coords along wall; top: (ncol+1,) elevations
            ncol = len(top)-1
            c = np.arange(ncol); L = np.arange(nz)
            C, Lr = np.meshgrid(c, L, indexing='ij'); C = C.ravel(); Lr = Lr.ravel()
            def z(ci, li): return -h + li/nz*(h+top[ci])
            pts = [(C, Lr), (C+1, Lr), (C+1, Lr+1), (C, Lr+1)]
            if order < 0: pts = pts[::-1]
            for a, (ci, li) in enumerate(pts):
                P[i0:i0+ncol*nz, a, 0] = col_xy[ci, 0]; P[i0:i0+ncol*nz, a, 1] = col_xy[ci, 1]
                P[i0:i0+ncol*nz, a, 2] = z(ci, li)
        # x=0 wall, outward -x ; columns along y
        wall(s.i_x0, np.c_[np.zeros(ny+1), ys], en[0, :], -1)
        wall(s.i_xL, np.c_[np.full(ny+1, s.Lx), ys], en[-1, :], +1)
        wall(s.i_y0, np.c_[xs, np.zeros(nx+1)], en[:, 0], +1)
        wall(s.i_yW, np.c_[xs, np.full(nx+1, s.W)], en[:, -1], -1)
        return P

    @staticmethod
    def bilinear(P, u, v):
        """points, tangents for parametric (u,v) in [-1,1]^2; P (...,4,3); u,v arrays (m,)"""
        N0 = 0.25*(1-u)*(1-v); N1 = 0.25*(1+u)*(1-v); N2 = 0.25*(1+u)*(1+v); N3 = 0.25*(1-u)*(1+v)
        X = (P[..., 0, None, :]*N0[:, None] + P[..., 1, None, :]*N1[:, None] + P[..., 2, None, :]*N2[:, None]
             + P[..., 3, None, :]*N3[:, None])
        Xu = 0.25*((P[..., 1, None, :]-P[..., 0, None, :])*(1-v)[:, None] + (P[..., 2, None, :]-P[..., 3, None, :])*(1+v)[:, None])
        Xv = 0.25*((P[..., 3, None, :]-P[..., 0, None, :])*(1-u)[:, None] + (P[..., 2, None, :]-P[..., 1, None, :])*(1+u)[:, None])
        Jv = np.cross(Xu, Xv)
        return X, Jv

    def quad_rule(s, n):
        x, w = gl(n); U, V = np.meshgrid(x, x, indexing='ij')
        return U.ravel(), V.ravel(), (w[:, None]*w[None, :]).ravel()

    def kernels(s, Pc, Xq, Jq, wq):
        """G,H contributions (direct + image) of quadrature points to collocation points.
        Pc (M,3); Xq (M,K,3); Jq (M,K,3) area vectors (outward); wq (K,)"""
        h = s.h
        out = []
        for img in (0, 1):
            Q = Xq.copy(); Jn = Jq.copy()
            if img:
                Q[..., 2] = -2*h - Q[..., 2]; Jn[..., 2] = -Jn[..., 2]
            R = Q - Pc[:, None, :]
            r = np.sqrt((R**2).sum(-1))
            dA = np.sqrt((Jq**2).sum(-1))
            Gk = (wq/(FOURPI*r))*dA
            Hk = -(wq*(R*Jn).sum(-1))/(FOURPI*r**3)
            out.append((Gk.sum(-1), Hk.sum(-1)))
        return out[0][0]+out[1][0], out[0][1]+out[1][1]

    def assemble(s, P):
        N = s.N
        uc = np.array([0.0]); X0, J0 = s.bilinear(P, uc, uc)
        Pc = X0[:, 0, :]; nrm = J0[:, 0, :]/np.linalg.norm(J0[:, 0, :], axis=-1, keepdims=True)
        diam = np.sqrt(np.linalg.norm(P[:, 2]-P[:, 0], axis=-1)*np.linalg.norm(P[:, 3]-P[:, 1], axis=-1))
        # far: 2x2 Gauss on every panel
        u2, v2, w2 = s.quad_rule(2)
        Xq, Jq = s.bilinear(P, u2, v2)              # (N,4,3)
        G = np.empty((N, N)); H = np.empty((N, N))
        chunk = 400
        for i0 in range(0, N, chunk):
            i1 = min(N, i0+chunk)
            R = Xq[None, :, :, :] - Pc[i0:i1, None, None, :]           # (m,N,4,3)
            r = np.sqrt((R**2).sum(-1)); dA = np.linalg.norm(Jq, axis=-1)[None]
            Gd = (w2*dA/(FOURPI*r)).sum(-1)
            Hd = -(w2*(R*Jq[None]).sum(-1)/(FOURPI*r**3)).sum(-1)
            Ri = R.copy(); Ri[..., 2] = -2*s.h - Xq[None, :, :, 2] - Pc[i0:i1, None, None, 2]
            Ji = Jq.copy(); Ji[..., 2] *= -1
            ri = np.sqrt((Ri**2).sum(-1))
            Gd += (w2*dA/(FOURPI*ri)).sum(-1)
            Hd += -(w2*(Ri*Ji[None]).sum(-1)/(FOURPI*ri**3)).sum(-1)
            G[i0:i1] = Gd; H[i0:i1] = Hd
        # near panels (direct or image) -> composite 8x8 Gauss
        cen = Pc
        D = np.linalg.norm(cen[:, None, :]-cen[None, :, :], axis=-1)
        ceni = cen.copy(); ceni[:, 2] = -2*s.h - ceni[:, 2]
        Di = np.linalg.norm(cen[:, None, :]-ceni[None, :, :], axis=-1)
        near = (np.minimum(D, Di) < s.near_fac*diam[None, :])
        np.fill_diagonal(near, False)
        ii, jj = np.nonzero(near)
        u8, v8, w8 = s.quad_rule(8)
        Xn, Jn = s.bilinear(P, u8, v8)              # (N,64,3)
        for a in range(0, len(ii), 20000):
            b = slice(a, a+20000)
            Gn, Hn = s.kernels(Pc[ii[b]], Xn[jj[b]], Jn[jj[b]], w8)
            G[ii[b], jj[b]] = Gn; H[ii[b], jj[b]] = Hn
        # self panels: direct part by Duffy over 4 triangles, image part by 8x8
        Gs = s.self_G(P, Pc)
        Xim = Xn.copy(); Xim[..., 2] = -2*s.h - Xim[..., 2]; Jim = Jn.copy(); Jim[..., 2] *= -1
        R = Xim - Pc[:, None, :]; r = np.linalg.norm(R, axis=-1); dA = np.linalg.norm(Jn, axis=-1)
        Gimg = (w8*dA/(FOURPI*r)).sum(-1); Himg = -(w8*(R*Jim).sum(-1)/(FOURPI*r**3)).sum(-1)
        idx = np.arange(N)
        G[idx, idx] = Gs + Gimg
        H[idx, idx] = 0.0
        H[idx, idx] = -H.sum(1)          # rigid mode: c_i + int dG/dn = - sum_{j!=i}
        return G, H, Pc, nrm, diam

    def self_G(s, P, Pc):
        """int_panel 1/(4 pi r) dS with singular point at parametric centre, Duffy on 4 triangles"""
        x6, w6 = G6; t = 0.5*(x6+1); wt = 0.5*w6
        S_, T_ = np.meshgrid(t, t, indexing='ij'); S_ = S_.ravel(); T_ = T_.ravel(); W_ = (wt[:, None]*wt[None, :]).ravel()
        corners = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]], float)
        tot = np.zeros(len(P))
        for k in range(4):
            a = corners[k]; b = corners[(k+1) % 4]
            u = S_*(a[0]+T_*(b[0]-a[0])); v = S_*(a[1]+T_*(b[1]-a[1]))
            jac_par = S_*abs(a[0]*(b[1]-a[1]) - a[1]*(b[0]-a[0]))
            X, Jv = s.bilinear(P, u, v)
            r = np.linalg.norm(X - Pc[:, None, :], axis=-1)
            dA = np.linalg.norm(Jv, axis=-1)
            tot += (W_*jac_par*dA/(FOURPI*r)).sum(-1)
        return tot

    # ---------------- solver ----------------
    def paddle_motion(s, t):
        """xi, xi_t on x=0 columns (ny,), oblique (snake) waves with angle theta"""
        R = 1.0; Rd = 0.0
        if t < s.ramp:
            R = 0.5*(1-np.cos(np.pi*t/s.ramp)); Rd = 0.5*np.pi/s.ramp*np.sin(np.pi*t/s.ramp)
        ph = s.w*t - s.K*np.sin(s.theta)*s.yc
        xi = s.S*R*np.cos(ph)*s.pad_on
        xit = s.S*(Rd*np.cos(ph) - R*s.w*np.sin(ph))*s.pad_on
        return xi, xit

    def rhs(s, t, eta, phis, phipad_prev=None):
        P = s.panels(eta)
        G, H, Pc, nrm, diam = s.assemble(P)
        N = s.N; nfs = s.nfs
        xi, xit = s.paddle_motion(t)
        qk = np.zeros(N)
        qk[s.i_x0:s.i_x0+s.nx0] = np.repeat(xit, s.nz)
        A = np.empty((N, N))
        A[:, :nfs] = -G[:, :nfs]; A[:, nfs:] = H[:, nfs:]
        lu = lu_factor(A, check_finite=False)
        b0 = -H[:, :nfs] @ phis.ravel()
        x = lu_solve(lu, b0 + G[:, nfs:] @ qk[nfs:], check_finite=False)
        if s.paddle_corr:
            # Taylor correction of the paddle condition, iterated with the same LU
            for it in range(2):
                corr = np.repeat(xi, s.nz)*s.phixx_paddle(x[nfs:nfs+s.nx0], Pc, x[:nfs].reshape(s.nx, s.ny))
                if s.seam:
                    corr = corr + s.seam_flux(xi, x[nfs:nfs+s.nx0])
                qk2 = qk.copy(); qk2[s.i_x0:s.i_x0+s.nx0] += corr
                x = lu_solve(lu, b0 + G[:, nfs:] @ qk2[nfs:], check_finite=False)
            s.lastcorr = (t, corr.reshape(s.ny, s.nz)[s.ny//2].copy())
        q = x[:nfs].reshape(s.nx, s.ny); phiw = x[nfs:]
        ex, ey = np.gradient(eta, s.dx, s.dy, edge_order=2)
        px, py = np.gradient(phis, s.dx, s.dy, edge_order=2)
        Sg = 1+ex**2+ey**2
        phz = (q*np.sqrt(Sg) + px*ex + py*ey)/Sg
        phx = px - phz*ex; phy = py - phz*ey
        etat_k = -q*np.sqrt(Sg)
        if getattr(s,'damp2',True) and s.nu.sum()>0:
            etab = (s.nu*eta).sum()/s.nu.sum()   # weighted mean in zone (Ch.5, IDAMP=2)
            deta = etat_k - s.nu*(eta-etab)
        else:
            deta = etat_k - s.nu*eta
        dphi = g*eta + 0.5*(phx**2+phy**2+phz**2) + phz*etat_k - s.nu*phis
        s.last = dict(Pc=Pc, phiw=phiw, q=q)
        return deta, dphi, None

    def seam_flux(s, xi, phipad):
        """-xi_y Phi_y of segmented paddles (Ch.7 (7-14)): jump [X] at each seam between wall
        columns times Phi_y there, the line flux split equally to the two adjacent columns."""
        ny, nz = s.ny, s.nz
        F = phipad.reshape(ny, nz)
        J = -(xi[1:]-xi[:-1])[:, None]*(F[1:]-F[:-1])/s.dy      # (ny-1, nz)
        add = np.zeros((ny, nz)); add[:-1] += J/(2*s.dy); add[1:] += J/(2*s.dy)
        return add.ravel()

    def phixx_paddle(s, phipad, Pc, qfs):
        """Phi_xx = -(Phi_yy + Phi_zz) on the paddle (ny cols x nz layers), as in WM2ND-TD:
        Phi_z at element nodes from differences of centre values, 0 at the bottom node,
        and at the top node from the free-surface flux (Phi_z ~ q) extrapolated to x = 0."""
        ny, nz = s.ny, s.nz
        F = phipad.reshape(ny, nz)
        z = Pc[s.i_x0:s.i_x0+s.nx0, 2].reshape(ny, nz)
        qtop = (15*qfs[0, :]-10*qfs[1, :]+3*qfs[2, :])/8
        ztop = z[:, -1] + (z[:, -1]-z[:, -2])/2; zbot = -s.h*np.ones(ny)
        PZ = np.zeros((ny, nz+1)); PZ[:, -1] = qtop
        PZ[:, 1:-1] = (F[:, 1:]-F[:, :-1])/(z[:, 1:]-z[:, :-1])
        zn = np.c_[zbot, 0.5*(z[:, 1:]+z[:, :-1]), ztop]
        Fzz = (PZ[:, 1:]-PZ[:, :-1])/(zn[:, 1:]-zn[:, :-1])
        Fyy = np.zeros_like(F)
        if ny >= 3:
            Fp = np.r_[F[:1], F, F[-1:]]
            Fyy = (Fp[2:]-2*Fp[1:-1]+Fp[:-2])/s.dy**2
        return -(Fyy+Fzz).ravel()

    def run(s, dt, tend, save_every=1, gauges=(), log=None):
        eta = np.zeros((s.nx, s.ny)); phis = np.zeros((s.nx, s.ny)); phip = None
        t = 0.0; nstep = int(round(tend/dt))
        hist = {'t': [], 'eta_c': [], 'g': []}; snaps = []
        gi = [(np.argmin(abs(s.xc-x)), np.argmin(abs(s.yc-y))) for x, y in gauges]
        t0 = time.time()
        for n in range(nstep):
            k1e, k1p, pp = s.rhs(t, eta, phis, phip)
            k2e, k2p, _ = s.rhs(t+dt/2, eta+dt/2*k1e, phis+dt/2*k1p, pp)
            k3e, k3p, _ = s.rhs(t+dt/2, eta+dt/2*k2e, phis+dt/2*k2p, pp)
            k4e, k4p, _ = s.rhs(t+dt, eta+dt*k3e, phis+dt*k3p, pp)
            eta = eta + dt/6*(k1e+2*k2e+2*k3e+k4e); phis = phis + dt/6*(k1p+2*k2p+2*k3p+k4p); phip = pp
            t += dt
            hist['t'].append(t); hist['g'].append([eta[i, j] for i, j in gi]); hist['eta_c'].append(eta[:, s.ny//2].copy())
            if (n+1) % save_every == 0: snaps.append((t, eta.copy()))
            hist.setdefault('corr', []).append(s.lastcorr[1]) if hasattr(s,'lastcorr') else None
            if log and (n % 10 == 0 or n == nstep-1):
                print('step %d t=%.3f  max|eta|=%.4f  vol=%.3e  %.1fs' % (n+1, t, abs(eta).max(), eta.sum()*s.dx*s.dy, time.time()-t0), file=log, flush=True)
            if not np.isfinite(eta).all(): print('blow-up', file=log, flush=True); break
        return hist, snaps
