"""2-D cable/membrane-ring structure (per unit length), Lo (1982) style:
two-node axial elements (tension-only), lumped masses, follower internal pressure on ring elements.
Ring nodes are numbered clockwise (seen with x to the right, z up) starting at the top."""
import numpy as np
class Struct2D:
    def __init__(s, X, fixed, elems, EA, rho_l, ring, pnet, mlump):
        s.X=np.asarray(X,float); s.nn=len(s.X); s.fixed=np.asarray(fixed,bool)   # (nn,2)
        s.el=np.asarray(elems,int); s.EA=np.asarray(EA,float); s.rl=np.asarray(rho_l,float)
        d=s.X[s.el[:,1]]-s.X[s.el[:,0]]; s.l0=np.hypot(d[:,0],d[:,1])
        s.ring=np.asarray(ring,int)          # ring element list (indices into el), clockwise
        s.pnet=np.asarray(pnet,float)        # net internal pressure per ring element (fixed, Lo-style)
        m=np.zeros(s.nn)
        for e,(a,b) in enumerate(s.el): m[a]+=0.5*s.rl[e]*s.l0[e]; m[b]+=0.5*s.rl[e]*s.l0[e]
        s.m=m+np.asarray(mlump,float)
        s.free=np.where(~s.fixed.reshape(-1))[0]; s.nd=len(s.free)
    def full(s,u):
        U=np.zeros(2*s.nn); U[s.free]=u; return U.reshape(-1,2)
    def forces(s,u,Pfac=1.0):
        """external(pressure) - internal axial forces, on free dofs; also element tensions"""
        x=s.X+s.full(u); d=x[s.el[:,1]]-x[s.el[:,0]]; l=np.hypot(d[:,0],d[:,1]); e=d/l[:,None]
        lam=l/s.l0; T=np.maximum(s.EA*(lam**3-lam)/2,0.0)      # Green strain x stretch (Lo 1982, eq. 10-4)
        F=np.zeros((s.nn,2))
        np.add.at(F,s.el[:,0], T[:,None]*e); np.add.at(F,s.el[:,1],-T[:,None]*e)
        # follower pressure on ring elements: outward normal of a clockwise ring = left normal (-e_z, e_x)
        r=s.ring; dr=d[r]; nout=np.c_[-dr[:,1],dr[:,0]]          # |nout| = l
        if getattr(s,'pfun',None) is not None:      # pressure from current depth (hydrostatic, conservative)
            zm=0.5*(x[s.el[r,0],1]+x[s.el[r,1],1]); pe=s.pfun(zm)
        else: pe=s.pnet
        fp=0.5*Pfac*pe[:,None]*nout
        np.add.at(F,s.el[r,0],fp); np.add.at(F,s.el[r,1],fp)
        return F.reshape(-1)[s.free], T
    def Kt(s,u):
        x=s.X+s.full(u); d=x[s.el[:,1]]-x[s.el[:,0]]; l=np.hypot(d[:,0],d[:,1]); e=d/l[:,None]
        lam=l/s.l0; T=np.maximum(s.EA*(lam**3-lam)/2,0.0); kax=np.where(lam>1, s.EA*(3*lam**2-1)/2/s.l0, 0.0)
        K=np.zeros((2*s.nn,2*s.nn))
        for k,(a,b) in enumerate(s.el):
            ee=np.outer(e[k],e[k]); kk=kax[k]*ee+T[k]/l[k]*(np.eye(2)-ee)
            ia=[2*a,2*a+1]; ib=[2*b,2*b+1]
            K[np.ix_(ia,ia)]+=kk; K[np.ix_(ib,ib)]+=kk; K[np.ix_(ia,ib)]-=kk; K[np.ix_(ib,ia)]-=kk
        return K[np.ix_(s.free,s.free)]
    def Mvec(s): return np.repeat(s.m,2)[s.free]
    def static(s, mu0=0.01, C0=1e4, gam=0.75, tol=1e-9, nmax=400, u0=None):
        """viscous relaxation (Lo 1982, App. C) followed by Newton"""
        u=np.zeros(s.nd) if u0 is None else u0.copy(); mu=mu0
        for k in range(nmax):
            W=np.zeros(s.nd)
            for it in range(30):
                R,_=s.forces(u); K=s.Kt(u)+mu*C0*np.eye(s.nd)
                du=np.linalg.solve(K,R-mu*C0*W); u+=du; W+=du
                if np.linalg.norm(du)<=1e-10*max(np.linalg.norm(W),1e-30): break
            r=np.linalg.norm(W)/max(np.linalg.norm(u),1e-30)
            if r<tol: break
            mu*=gam*min(r,1.0)
        R,_=s.forces(u); return u, np.abs(R).max(), k
