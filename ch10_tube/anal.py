import numpy as np
def cg(om,k,h): return 0.5*om/k*(1+2*k*h/np.sinh(2*k*h))
def harm(t,y,om,t1,t2):
    m=(t>=t1)&(t<=t2); A=np.c_[np.cos(om*t[m]),np.sin(om*t[m]),np.ones(m.sum())]
    c=np.linalg.lstsq(A,y[m],rcond=None)[0]; return c[0]-1j*c[1], c[2]   # complex amp (e^{i om t} conv: y=Re(Z e^{i om t}))
def separate(t,E,xs,om,k,t1,t2):
    """incident/reflected amplitudes from gauges at xs (least squares)"""
    Z=np.array([harm(t,E[:,j],om,t1,t2)[0] for j in range(len(xs))])
    # eta = Re[(ai e^{-ikx} + ar e^{ikx}) e^{iom t}]
    M=np.c_[np.exp(-1j*k*np.array(xs)),np.exp(1j*k*np.array(xs))]
    ai,ar=np.linalg.lstsq(M,Z,rcond=None)[0]; return ai,ar
def window(F,x_probe,nper=6):
    """clean window at x_probe: after ramp + travel, before piston re-reflection of body-reflected waves"""
    c=cg(F.om,F.k,F.h)
    t1=F.Tramp+x_probe/c+3*F.T
    t2=F.Tramp+(F.xb+(F.xb-0)+x_probe)/c      # wave reflected at body returning via piston to probe
    return t1,min(t2,t1+nper*F.T)
