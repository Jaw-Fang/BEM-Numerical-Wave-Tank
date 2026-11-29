"""Lo (1982) Example 9 tube Froude-scaled to the Chapter-9 flume (h = 3 m), with larger diameters."""
import numpy as np
from tube import make_tube
lam=15.24/3.0            # Lo: 50 ft depth -> 3 m
rho=1000.; g=9.81; SG=0.9
D0=10*0.3048/lam          # 0.60 m
Et0=3.447e9*0.003048/(1-0.09)/lam**2      # membrane E t/(1-nu^2), scaled (N/m)
rhomt0=784.8*0.003048/lam                  # membrane mass per area (kg/m^2)
EAc0=4.8e0                                  # placeholder
EAc_Lo=6545*4.448222/0.3048                # Lo cable EA per metre of tube (N/m) = 95.5 kN/m
EAc0=EAc_Lo/lam**2
rhocA0=2401*(0.06545*0.0254**2)/0.3048/lam**2   # cable mass per metre per metre
zc=-30*0.3048/lam                           # -1.80 m
ptop0=288*47.880/lam; pbot0=225.5*47.880/lam
pc0=0.5*(ptop0+pbot0)
def tube(D=D0, Nr=48, nleg=8, pc=None, interior=False, sg=None):
    R=D/2; s=D/D0; SG_=SG if sg is None else sg
    pc=pc0 if pc is None else pc
    grad=(1-SG_)*rho*g
    pz=lambda z: pc+grad*(z-zc)
    return make_tube(R,zc,3.0,Nr=Nr,nleg=nleg,Et=Et0,rho_m_t=rhomt0,EAc=EAc0*s**2,rho_c_A=rhocA0*s**2,
                     m_int=0.0 if interior else SG_*rho*np.pi*R**2,p_of_z=pz)
if __name__=='__main__':
    print('D0',D0,'Et0',Et0,'rhomt0',rhomt0,'EAc0',EAc0,'zc',zc,'ptop,pbot',ptop0,pbot0)
    for D in (0.6,1.0,1.6):
        S=tube(D); u,res,k=S.static(); U=S.full(u)
        _,T=S.forces(u); print(D,'rise top/bot',U[0,1].round(4),U[S.Nr//2,1].round(4),'Tleg',T[-1].round(1),'Tmem max',T[:S.Nr].max().round(1),'res',res)
