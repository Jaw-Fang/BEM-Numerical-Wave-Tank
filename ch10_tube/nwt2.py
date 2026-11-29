"""Interior-liquid version: incompressible ideal liquid inside the membrane ring by an interior BEM,
cross-sectional area kept constant by a pressure multiplier; structure integrated by Newmark
(average acceleration) with Newton iterations, free surface by RK4 over the same step."""
import numpy as np, scipy.linalg as sla
from nwt import Flume
from bem2d import Panels, influence
class Flume2(Flume):
    def __init__(s,*a,rho_i=900.0,**k):
        s.rho_i=rho_i
        super().__init__(*a,**k)
    def setup_struct(s):
        super().setup_struct()          # exterior added mass s.A (reduced), Nm, Lb, Bm, My
        S=s.struct; Nr=S.Nr; nd=S.nd; Nm=s.Nm; Lb=s.Lb
        if s.mode=='lo': return
        # interior domain: same panels, reversed (normal out of the liquid = outward of the ring)
        Pi=Panels(s.Pb.B,s.Pb.A,['in']*Nr)
        H,G=influence(Pi)
        # Neumann problem with zero-mean normalisation
        K=np.zeros((Nr+1,Nr+1)); K[:Nr,:Nr]=0.5*np.eye(Nr)+H; K[:Nr,Nr]=1.0; K[Nr,:Nr]=Pi.L
        s.Kin=sla.lu_factor(K)
        # flux of liquid normal velocity: d chi/dn_in = V . n_body  (n_in = -n_body)
        Q=Nm.copy()                                         # q_j on panels for unit dof j
        C=(Lb[:,None]*Nm).sum(0)                            # area-rate row: C v = -dA/dt
        Qc=Q-np.outer(np.ones(Nr),C/Lb.sum())               # compatible part
        rhs=np.zeros((Nr+1,nd)); rhs[:Nr]=G@Qc
        phi=sla.lu_solve(s.Kin,rhs)[:Nr]                    # chi_j on panels
        Ain=s.rho_i*(Nm*Lb[:,None]).T@phi                   # A_in[i,j] = rho_i sum L Nm_i chi_j
        s.Ain_full=0.5*(Ain+Ain.T)
        s.Cfull=C
        Bm=s.Bm
        s.Ain=Bm.T@s.Ain_full@Bm if s.ny else np.zeros((0,0))
        s.C=C@Bm if s.ny else np.zeros(0)
        s.Mt=s.My+s.A+s.Ain
    # ----- Newmark + RK4 free surface -----
    def fs_rhs(s,t,eta,phi,vb):
        X,U,Ud=s.piston(t)
        nN=s.P.N-len(s.fs); qN=np.zeros(nN); qN[s.idxN(s.pist)]=U
        if s.ny: qN[s.idxN(s.body)]=-s.Nm@(s.Bm@vb)
        qfs,_=s.solve(phi,qN)
        deta=-qfs-s.nu*eta; dphi=s.g*eta-s.nu*phi
        if s.xgen>0:
            r=s.ramp(t); th=s.k*s.xfs-s.om*t; a=s.H/2
            deta-=s.nug*(eta-r*a*np.cos(th)); dphi-=s.nug*(phi+r*s.g*a/s.om*np.sin(th))
        return deta,dphi,Ud
    def F0(s,t,eta,phi,Ud):
        deta,dphi,_=s.fs_rhs(t,eta,phi,np.zeros(s.ny))   # dphi does not depend on vb
        nN=s.P.N-len(s.fs); q2=np.zeros(nN); q2[s.idxN(s.pist)]=Ud
        _,pt0=s.solve(dphi,q2)
        return s.Bm.T@(s.Nm.T@(s.rho*pt0[s.idxN(s.body)]*s.Lb))
    def run_nm(s,tend,dt,gauges=(),save_every=1,fsave=False,ncpl=2,nnewt=25):
        S=s.struct; nfs=len(s.fs); ny=s.ny
        eta=np.zeros(nfs); phi=np.zeros(nfs); y=np.zeros(ny); v=np.zeros(ny); a=np.zeros(ny)
        Fs0=S.forces(s.u0)[0]
        rec={'t':[],'eta':[],'y':[],'T':[],'fs':[],'lam':[]}
        nst=int(round(tend/dt)); lam=0.0
        def rk4(t,eta,phi,v0,v1):
            def vb(tt): return v0+(tt-t)/dt*(v1-v0)
            k1=s.fs_rhs(t,eta,phi,vb(t)); k2=s.fs_rhs(t+dt/2,eta+dt/2*k1[0],phi+dt/2*k1[1],vb(t+dt/2))
            k3=s.fs_rhs(t+dt/2,eta+dt/2*k2[0],phi+dt/2*k2[1],vb(t+dt/2)); k4=s.fs_rhs(t+dt,eta+dt*k3[0],phi+dt*k3[1],vb(t+dt))
            return eta+dt/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]), phi+dt/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
        Bm=s.Bm; Mt=s.Mt; C=s.C; b=dt*dt/4
        for n in range(nst+1):
            t=n*dt
            if n%save_every==0:
                rec['t'].append(t); rec['eta'].append(np.interp(gauges,s.xfs[::-1],eta[::-1]) if len(gauges) else [])
                rec['y'].append(y.copy()); rec['T'].append(S.forces(s.u0+Bm@y)[1]); rec['lam'].append(lam)
                if fsave: rec['fs'].append(eta.copy())
            if n==nst: break
            an=a.copy(); vn=v.copy(); yn=y.copy()
            v1=vn+dt*an
            for kc in range(ncpl):
                e1,p1=rk4(t,eta,phi,vn,v1)
                _,_,Ud=s.fs_rhs(t+dt,e1,p1,v1)
                F0=s.F0(t+dt,e1,p1,Ud)
                a1=an.copy()
                for it in range(nnewt):
                    y1=yn+dt*vn+b*(an+a1)
                    Fs=Bm.T@(S.forces(s.u0+Bm@y1)[0]-Fs0)
                    R=Mt@a1-Fs-F0
                    K=Bm.T@S.Kt(s.u0+Bm@y1)@Bm
                    J=Mt+b*K
                    if np.ndim(C) and C.size and np.abs(C).max()>1e-12:
                        Jc=np.zeros((ny+1,ny+1)); Jc[:ny,:ny]=J; Jc[:ny,ny]=C; Jc[ny,:ny]=b*C
                        rc=np.r_[-(R+C*lam), -(C@y1)]
                        d=np.linalg.solve(Jc,rc); da=d[:ny]; a1+=da; lam+=d[ny]
                    else:
                        da=np.linalg.solve(J,-R); a1+=da
                    if np.linalg.norm(da)*b<=1e-10*(1+np.linalg.norm(y1)): break
                v1=vn+dt/2*(an+a1)
            eta,phi=e1,p1; a=a1; v=v1; y=yn+dt*vn+b*(an+a1)
        for k_ in rec: rec[k_]=np.array(rec[k_])
        return rec
