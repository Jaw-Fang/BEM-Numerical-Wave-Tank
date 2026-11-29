"""Fully nonlinear potential-flow (FNPF) numerical wave flume, 2-D, constant-element BEM,
coupled with the membrane-tube / cable model (struct2d) and the interior incompressible liquid.
Convention u = -grad(Phi);  Bernoulli  p/rho = Phi_t - |grad Phi|^2/2 - g z.
Free surface: nodes at fixed x (semi-Lagrangian), RK4.  Body: exact instantaneous position,
body potential decomposed as Phi = Phi0 + sum_j v_j Psi_j (incremental mode decomposition, as Ch. 9),
D Phi/Dt on the body by the trapezoidal rule -> implicit added-mass term; structure by Newmark (avg. acc.)
with Newton iterations; interior liquid by an interior BEM with the area kept constant (multiplier)."""
import numpy as np, scipy.linalg as sla, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from bem2d import Panels, influence
from nwt import wavenumber
def area(P):   # polygon area (positions (n,2), ordered)
    x,z=P[:,0],P[:,1]; return 0.5*np.sum(x*np.roll(z,-1)-np.roll(x,-1)*z)
def darea(P):
    x,z=P[:,0],P[:,1]; g=np.zeros_like(P)
    g[:,0]=0.5*(np.roll(z,-1)-np.roll(z,1)); g[:,1]=0.5*(np.roll(x,1)-np.roll(x,-1)); return g
def sm5(f):   # 5-point smoothing (Longuet-Higgins & Cokelet 1976), end points kept
    g=f.copy(); g[2:-2]=(-f[:-4]+4*f[1:-3]+10*f[2:-2]+4*f[3:-1]-f[4:])/16; return g
class FNPF:
    def __init__(s,S=None,mode='flex',T=2.2,H=0.06,h=3.0,Lx=60.,dxfs=0.2,dxb=0.5,nwall=10,xgen=15.,xb=27.,
                 xbeach=38.,rho=1000.,rho_i=900.,g=9.81,stokes2=True,Tramp=None,nu0=None,linear=False):
        s.__dict__.update(dict(S=S,mode=mode,T=T,H=H,h=h,Lx=Lx,xgen=xgen,xb=xb,xbeach=xbeach,rho=rho,rho_i=rho_i,g=g,
                               stokes2=stokes2,linear=linear,nwall=nwall))
        s.om=2*np.pi/T; s.k=wavenumber(s.om,h,g); s.L=2*np.pi/s.k; s.Tramp=3*T if Tramp is None else Tramp
        s.nu0=s.om if nu0 is None else nu0
        nfs=int(round(Lx/dxfs)); s.xe=np.linspace(Lx,0,nfs+1)          # FS panel end x (traversal Lx -> 0)
        s.xc=0.5*(s.xe[1:]+s.xe[:-1]); s.nfs=nfs
        nb=int(round(Lx/dxb)); s.xbot=np.linspace(0,Lx,nb+1)
        s.nu=np.where(s.xc>xbeach, s.nu0*((s.xc-xbeach)/(Lx-xbeach))**2, 0.0)
        s.nug=np.where(s.xc<xgen, s.nu0*((xgen-s.xc)/xgen)**2, 0.0)
        if S is not None:
            u,res,_=S.static(); s.u0=u; s.Nr=S.Nr; nd=S.nd
            Xs=S.X+S.full(u); s.Xs=Xs; s.A0=area(Xs[:S.Nr][::-1])     # ring is clockwise -> reverse for +area
            if mode=='rigid':
                xc=Xs[:S.Nr].mean(0); other=np.arange(2*S.Nr,nd); B=np.zeros((nd,3+len(other)))
                for kk in range(S.Nr):
                    B[2*kk,0]=1; B[2*kk+1,1]=1; B[2*kk,2]=-(Xs[kk,1]-xc[1]); B[2*kk+1,2]=Xs[kk,0]-xc[0]
                for j,d in enumerate(other): B[d,3+j]=1
            else: B=np.eye(nd)
            s.B=B; s.ny=B.shape[1]; s.M=B.T@np.diag(S.Mvec())@B
            s.Fs0=S.forces(u)[0]
    # ---------------- incident wave (target in the relaxation zone) ----------------
    def incident(s,t,x):
        r=0.5*(1-np.cos(np.pi*min(t,s.Tramp)/s.Tramp)); a=r*s.H/2; k,om,h,g=s.k,s.om,s.h,s.g
        th=k*x-om*t; eta=a*np.cos(th); phi0=g*a/om*np.sin(th)          # phi with u = grad(phi)
        phiz=g*a*k/om*np.tanh(k*h)*np.sin(th)
        if s.stokes2 and not s.linear:
            sh=np.sinh(k*h); eta+=k*a*a/4*np.cosh(k*h)*(2+np.cosh(2*k*h))/sh**3*np.cos(2*th)
            phi0+=3/8*a*a*om*np.cosh(2*k*h)/sh**4*np.sin(2*th)
        phis=phi0+(0 if s.linear else eta*phiz)                       # value at z = eta (Taylor)
        return eta,-phis                                                 # Phi = -phi
    # ---------------- geometry ----------------
    def ring(s,y):
        S=s.S; U=S.full(s.u0+s.B@y); P=(S.X+U)[:s.Nr]+np.array([s.xb,0.0]); return P
    def panels(s,eta,P):
        ez=np.r_[1.5*eta[0]-0.5*eta[1], 0.5*(eta[1:]+eta[:-1]), 1.5*eta[-1]-0.5*eta[-2]]   # FS end heights
        if s.linear: ez=0*ez
        A=[];B=[];tag=[]
        h=s.h
        for i in range(len(s.xbot)-1): A.append((s.xbot[i],-h)); B.append((s.xbot[i+1],-h)); tag.append('bot')
        zE=np.linspace(-h,ez[0],s.nwall+1)
        for i in range(s.nwall): A.append((s.Lx,zE[i])); B.append((s.Lx,zE[i+1])); tag.append('end')
        for i in range(s.nfs): A.append((s.xe[i],ez[i])); B.append((s.xe[i+1],ez[i+1])); tag.append('fs')
        zW=np.linspace(ez[-1],-h,s.nwall+1)
        for i in range(s.nwall): A.append((0.0,zW[i])); B.append((0.0,zW[i+1])); tag.append('wall')
        if P is not None:
            for p in range(s.Nr): A.append(P[p]); B.append(P[(p+1)%s.Nr]); tag.append('body')
        Pn=Panels(A,B,tag); Pn.fs=np.where(Pn.tag=='fs')[0]; Pn.body=np.where(Pn.tag=='body')[0]
        return Pn
    def factor(s,Pn):
        H,G=influence(Pn); D=np.zeros(Pn.N,bool); D[Pn.fs]=True
        K=np.where(D[None,:],-G,0.5*np.eye(Pn.N)+H)
        return dict(lu=sla.lu_factor(K),HD=(0.5*np.eye(Pn.N)+H)[:,D],GN=G[:,~D],D=D,
                    pos=np.cumsum(~D)-1)
    def solve(s,f,phiD,qN):
        pD=phiD.reshape(phiD.shape[0],-1); qq=qN.reshape(qN.shape[0],-1)
        x=sla.lu_solve(f['lu'],-f['HD']@pD+f['GN']@qq)
        return x[f['D']],x[~f['D']]
    def Nmat(s,Pn):
        Nr=s.Nr; nd=s.S.nd; nb=Pn.n[Pn.body]; N=np.zeros((Nr,nd))
        for p in range(Nr):
            for node in (p,(p+1)%Nr):
                N[p,2*node]+=0.5*nb[p,0]; N[p,2*node+1]+=0.5*nb[p,1]
        return N
    # ---------------- free-surface right-hand side ----------------
    def fs_rhs(s,t,eta,phi,yb,vb):
        P=s.ring(yb) if s.S is not None else None
        Pn=s.panels(eta,P); f=s.factor(Pn); nN=Pn.N-s.nfs
        qN=np.zeros(nN)
        if P is not None:
            Nm=s.Nmat(Pn); qN[f['pos'][Pn.body]]=-Nm@(s.B@vb)
        qfs,_=s.solve(f,phi,qN); qfs=qfs[:,0]
        # tangential derivative along the FS (panel order Lx -> 0)
        c=Pn.c[Pn.fs]; sarc=np.r_[0,np.cumsum(np.hypot(*np.diff(c,axis=0).T))]
        phis=np.gradient(phi,sarc)
        t_=Pn.t[Pn.fs]; n_=Pn.n[Pn.fs]
        Px=phis*t_[:,0]+qfs*n_[:,0]; Pz=phis*t_[:,1]+qfs*n_[:,1]
        if s.linear:
            deta=-qfs; dphi=s.g*eta
        else:
            etax=np.gradient(eta,s.xc)
            deta=-Pz+Px*etax
            dphi=s.g*eta+0.5*(Px**2+Pz**2)+Pz*deta
        etaI,phiI=s.incident(t,s.xc)
        deta=deta-s.nu*eta-s.nug*(eta-etaI); dphi=dphi-s.nu*phi-s.nug*(phi-phiI)
        return deta,dphi
    # ---------------- body tangential gradient ----------------
    def ring_grad(s,Pb,phib,qb):
        # periodic central difference along the (clockwise) ring panel centres
        c=Pb.c; dsf=np.hypot(*(np.roll(c,-1,0)-c).T); dsb=np.hypot(*(c-np.roll(c,1,0)).T)
        ps=(np.roll(phib,-1)-np.roll(phib,1))/(dsf+dsb)
        return ps[:,None]*Pb.t+qb[:,None]*Pb.n
    # ---------------- time integration ----------------
    def run(s,tend,dt,gauges=(),save_every=1,fsave=False,ncpl=2,nnewt=25,verbose=False,smooth=10,bdf=2):
        S=s.S; nfs=s.nfs; eta=np.zeros(nfs); phi=np.zeros(nfs)
        body=S is not None; ny=s.ny if body else 0
        y=np.zeros(ny); v=np.zeros(ny); a=np.zeros(ny); lam=0.0
        if body:
            Pn=s.panels(eta,s.ring(y)); Pb=Panels(Pn.A[Pn.body],Pn.B[Pn.body],['b']*s.Nr)
            phib=np.zeros(s.Nr); phibm=np.zeros(s.Nr); chib=np.zeros(s.Nr); chibm=np.zeros(s.Nr)
        rec={k:[] for k in ('t','eta','y','T','fs','lam','dA','vol','ff')}
        b=dt*dt/4; nst=int(round(tend/dt)); vol0=None
        def rk4(t,eta,phi,y0,v0,y1,v1):
            def yb(tt): w=(tt-t)/dt; return y0+w*(y1-y0), v0+w*(v1-v0)
            k1=s.fs_rhs(t,eta,phi,*yb(t)); k2=s.fs_rhs(t+dt/2,eta+dt/2*k1[0],phi+dt/2*k1[1],*yb(t+dt/2))
            k3=s.fs_rhs(t+dt/2,eta+dt/2*k2[0],phi+dt/2*k2[1],*yb(t+dt/2)); k4=s.fs_rhs(t+dt,eta+dt*k3[0],phi+dt*k3[1],*yb(t+dt))
            return eta+dt/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]), phi+dt/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
        for n in range(nst+1):
            t=n*dt
            if n%save_every==0:
                rec['t'].append(t); rec['eta'].append(np.interp(gauges,s.xc[::-1],eta[::-1]) if len(gauges) else [])
                rec['vol'].append(np.trapezoid(eta[::-1],s.xc[::-1]))
                if body:
                    rec['y'].append(y.copy()); rec['T'].append(S.forces(s.u0+s.B@y)[1]); rec['lam'].append(lam)
                    rec['dA'].append(area(s.ring(y)[::-1])-s.A0)
                if fsave: rec['fs'].append(eta.copy())
            if n==nst: break
            if not body:
                eta,phi=rk4(t,eta,phi,y,v,y,v)
                if smooth and (n+1)%smooth==0: eta,phi=sm5(eta),sm5(phi)
                continue
            try:
                an,vn,yn=a.copy(),v.copy(),y.copy()
                a1=an.copy(); v1=vn+dt*an; y1=yn+dt*vn+b*(an+a1)
                for kc in range(ncpl):
                    e1,p1=rk4(t,eta,phi,yn,vn,y1,v1)
                    # geometry and decomposition at n+1
                    Pn=s.panels(e1,s.ring(y1)); f=s.factor(Pn); nN=Pn.N-nfs
                    Nm=s.Nmat(Pn)@s.B; Lb=Pn.L[Pn.body]; ib=f['pos'][Pn.body]
                    q0=np.zeros(nN); Q=np.zeros((nN,ny)); Q[ib]=-Nm
                    _,sol=s.solve(f,np.c_[p1,np.zeros((nfs,ny))],np.c_[q0,Q])
                    phi0b=sol[ib,0]; Psib=sol[ib,1:]
                    Pb1=Panels(Pn.A[Pn.body],Pn.B[Pn.body],['b']*s.Nr)
                    # interior liquid
                    Pi=Panels(Pb1.B,Pb1.A,['i']*s.Nr); Hi,Gi=influence(Pi); Nr=s.Nr
                    Ki=np.zeros((Nr+1,Nr+1)); Ki[:Nr,:Nr]=0.5*np.eye(Nr)+Hi; Ki[:Nr,Nr]=1; Ki[Nr,:Nr]=Pi.L
                    Cq=(Lb[:,None]*Nm).sum(0); Qc=Nm-np.outer(np.ones(Nr),Cq/Lb.sum())
                    rhs=np.zeros((Nr+1,ny)); rhs[:Nr]=Gi@Qc; Xb=np.linalg.solve(Ki,rhs)[:Nr]
                    Ae=-s.rho*(Nm*Lb[:,None]).T@Psib; Ai=s.rho_i*(Nm*Lb[:,None]).T@Xb
                    if bdf==2 and n>0: c0,c1,c2=1.5/dt,-2/dt,0.5/dt
                    else: c0,c1,c2=1/dt,-1/dt,0.0
                    w=c0*dt/2; Mt=s.M+w*(Ae+Ai)
                    flex=(s.mode=='flex')
                    def resid(a1,lam):
                        v1=vn+dt/2*(an+a1); y1=yn+dt*vn+b*(an+a1)
                        vp=s.B@v1; Vp=0.5*(vp[:2*Nr].reshape(Nr,2)+np.roll(vp[:2*Nr].reshape(Nr,2),-1,0))
                        qb=-(Vp*Pb1.n).sum(1)
                        gph=s.ring_grad(Pb1,phi0b+Psib@v1,qb); gch=s.ring_grad(Pb1,Xb@v1,qb)
                        if s.linear: nl=np.zeros(Nr); nli=np.zeros(Nr)
                        else:
                            nl=-(Vp*gph).sum(1)-0.5*(gph**2).sum(1); nli=-(Vp*gch).sum(1)-0.5*(gch**2).sum(1)
                        pe=s.rho*(c0*(phi0b+Psib@(vn+dt/2*an))+c1*phib+c2*phibm+nl)
                        pi_=s.rho_i*(c0*(Xb@(vn+dt/2*an))+c1*chib+c2*chibm+nli)
                        Fp=Nm.T@((pe-pi_)*Lb)
                        Fs=s.B.T@(S.forces(s.u0+s.B@y1)[0]-s.Fs0)
                        R=Mt@a1-Fs-Fp
                        if flex:
                            Pr=s.ring(y1)[::-1]; gA=darea(Pr)[::-1]
                            G=np.zeros(S.nd); G[:2*Nr]=gA.reshape(-1); G=s.B.T@G
                            return R+G*lam, area(Pr)-s.A0, G, y1
                        return R,0.0,None,y1
                    R,cA,G,y1=resid(a1,lam); kap=None
                    for it in range(nnewt):
                        K=s.B.T@S.Kt(s.u0+s.B@y1)@s.B; J=Mt+b*K
                        if flex:
                            Jc=np.zeros((ny+1,ny+1)); Jc[:ny,:ny]=J; Jc[:ny,ny]=G; Jc[ny,:ny]=b*G
                            d=np.linalg.solve(Jc,np.r_[-R,-cA]); da=d[:ny]; dl=d[ny]
                            if kap is None: kap=np.abs(np.diag(J)).mean()/(b*np.abs(G).max())
                        else:
                            da=np.linalg.solve(J,-R); dl=0.0; kap=0.0
                        m0=np.hypot(np.linalg.norm(R),kap*cA); al=1.0
                        for ls_ in range(8):
                            Rn,cn,Gn,yn1=resid(a1+al*da,lam+al*dl); mn=np.hypot(np.linalg.norm(Rn),kap*cn)
                            if mn<=(1-1e-4*al)*m0 or mn<1e-9: break
                            al*=0.5
                        a1=a1+al*da; lam+=al*dl; R,cA,G,y1=Rn,cn,Gn,yn1
                        s.nls=max(getattr(s,'nls',0),ls_)
                        if np.linalg.norm(al*da)*b<=1e-10*(1+np.linalg.norm(y1)) and it>0: break
                    s.maxit=max(getattr(s,'maxit',0),it)
                    v1=vn+dt/2*(an+a1); y1=yn+dt*vn+b*(an+a1)
            except (ValueError,np.linalg.LinAlgError):
                rec['fail_t']=t; print('FAIL at t =',t,flush=True); break
            # finalise step
            if smooth and (n+1)%smooth==0: e1,p1=sm5(e1),sm5(p1)
            eta,phi=e1,p1; a,v,y=a1,v1,y1
            phibm,phib=phib,phi0b+Psib@v
            chibm,chib=chib,Xb@v
            if not (np.all(np.isfinite(eta)) and np.all(np.isfinite(y))) or np.abs(eta).max()>s.h:
                rec['fail_t']=t; print('FAIL at t =',t,flush=True); break
            if verbose and n%verbose==0:
                Tn=S.forces(s.u0+s.B@y)[1]
                print(f't={t:.2f} eta={np.abs(eta).max():.3f} iFS={np.argmax(np.abs(eta))} y={np.abs(y).max():.3f} it={it} mx={s.maxit} ls={s.nls} lam={lam:.0f} Tmin={Tn.min():.0f} Tmax={Tn.max():.0f} etab={np.abs(eta[np.abs(s.xc-s.xb)<3]).max():.3f}',flush=True)
        for k_ in rec:
            if k_!='fail_t': rec[k_]=np.array(rec[k_]) if len(rec[k_]) else np.array([])
        return rec
