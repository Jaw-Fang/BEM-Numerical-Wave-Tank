import numpy as np
from struct2d import Struct2D
def make_tube(R, zc, h, Nr=48, nleg=8, Et=1.0, rho_m_t=0.0, EAc=1.0, rho_c_A=0.0,
              m_int=0.0, p_of_z=lambda z:0.0, top_cable=True, leg_angle=60.0):
    assert Nr%6==0
    th=2*np.pi*np.arange(Nr)/Nr
    X=[(R*np.sin(t), zc+R*np.cos(t)) for t in th]
    el=[];EA=[];rl=[];ring=[]
    for k in range(Nr):
        ring.append(len(el)); el.append((k,(k+1)%Nr)); EA.append(Et); rl.append(rho_m_t)
    kt=Nr//6                                   # node at +60 deg (right tangent), Nr-kt at -60 deg
    if top_cable:
        for k in list(range(Nr-kt,Nr))+list(range(0,kt)):
            el.append((k,(k+1)%Nr)); EA.append(EAc); rl.append(rho_c_A)
    a=np.radians(leg_angle)
    for side,k0 in ((1,kt),(-1,Nr-kt)):
        x0,z0=X[k0]; d=np.array([side*np.cos(a),-np.sin(a)]); Ll=(z0+h)/np.sin(a)
        prev=k0
        for j in range(1,nleg+1):
            X.append((x0+d[0]*Ll*j/nleg, z0+d[1]*Ll*j/nleg)); cur=len(X)-1
            el.append((prev,cur)); EA.append(EAc); rl.append(rho_c_A); prev=cur
    X=np.array(X); fixed=np.zeros((len(X),2),bool)
    fixed[[len(X)-1, Nr+nleg-1],:]=True
    mlump=np.zeros(len(X)); mlump[:Nr]=m_int/Nr
    zmid=np.array([0.5*(X[a_][1]+X[b_][1]) for a_,b_ in [el[r] for r in ring]])
    S=Struct2D(X,fixed,el,EA,rl,ring,p_of_z(zmid),mlump)
    S.Nr=Nr; S.kt=kt; S.R=R; S.zc=zc; S.p_of_z=p_of_z; S.pfun=None
    return S
