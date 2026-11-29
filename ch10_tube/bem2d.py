"""2-D constant-element BEM for Laplace equation (book convention: G = (1/2pi) ln(1/r), c = 1/2).
Panels are straight segments; normals point OUT of the fluid domain."""
import numpy as np
class Panels:
    def __init__(self, A, B, tag):
        self.A=np.asarray(A,float); self.B=np.asarray(B,float); self.tag=np.asarray(tag)
        d=self.B-self.A; self.L=np.hypot(d[:,0],d[:,1]); self.t=d/self.L[:,None]
        self.n=np.c_[self.t[:,1],-self.t[:,0]]          # right-hand normal (outward if boundary traversed CCW)
        self.c=0.5*(self.A+self.B); self.N=len(self.L)
def influence(P):
    """H[i,j] = int_j dG/dn ds, G[i,j] = int_j G ds, collocation at panel midpoints."""
    N=P.N; x=P.c
    # local coordinates of collocation points relative to each panel
    dx=x[:,None,:]-P.c[None,:,:]                      # i,j
    xi=(dx*P.t[None,:,:]).sum(-1); eta=(dx*P.n[None,:,:]).sum(-1)
    h=P.L[None,:]/2
    a=-h-xi; b=h-xi                                    # integration limits in s' = s - xi
    with np.errstate(divide='ignore',invalid='ignore'):
        def F(s):  # int ln(r) ds, r^2 = s^2+eta^2
            r2=s*s+eta*eta
            ae=np.abs(eta)
            return 0.5*s*np.log(np.where(r2>0,r2,1.0)) - s + np.where(ae>0, ae*np.arctan2(s,np.where(ae>0,ae,1.0)), 0.0)
        Iln=F(b)-F(a)
        # angle term: int (r.n)/r^2 ds with r = Q - P ; (Q-P).n = -eta
        th=np.arctan2(b,eta)-np.arctan2(a,eta)          # signed angle
    # G = -(1/2pi) ln r ; dG/dn = -(1/2pi) (r.n)/r^2 = -(1/2pi) (-eta)/r^2
    Gm=-Iln/(2*np.pi)
    # int eta/(s^2+eta^2) ds = atan(b/eta)-atan(a/eta)
    with np.errstate(divide='ignore',invalid='ignore'):
        ang=np.where(np.abs(eta)>1e-14, np.arctan(b/eta)-np.arctan(a/eta), 0.0)
    Hm=ang/(2*np.pi)
    i=np.arange(N); Hm[i,i]=0.0
    Gm[i,i]=P.L/(2*np.pi)*(1-np.log(P.L/2))
    return Hm,Gm
