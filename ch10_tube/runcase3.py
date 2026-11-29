"""Flume runs with relaxation-zone wave generation/absorption (steady state reachable near resonance)."""
import numpy as np, time, sys, json, os, scipy.linalg as sla
from nwt import Flume; from nwt2 import Flume2; import flumecase as fc; from anal import cg
XG,XB,LX,XBE=20.0,40.0,90.0,60.0
def fit(t,y,om,extra,t1,t2):
    m=(t>=t1)&(t<=t2); cols=[np.cos(om*t[m]),np.sin(om*t[m]),np.ones(m.sum()),t[m]-t[m].mean()]
    for w in extra:
        if abs(w-om)>0.15*om: cols+=[np.cos(w*t[m]),np.sin(w*t[m])]
    c=np.linalg.lstsq(np.array(cols).T,y[m],rcond=None)[0]; return c[0]-1j*c[1]
def separate(t,E,xs,om,k,extra,t1,t2):
    Z=np.array([fit(t,E[:,j],om,extra,t1,t2) for j in range(len(xs))])
    M=np.c_[np.exp(-1j*k*np.array(xs)),np.exp(1j*k*np.array(xs))]
    return np.linalg.lstsq(M,Z,rcond=None)[0]
_aref={}
def aref(T,H):
    if (T,H) not in _aref:
        F=Flume(mode='empty',T=T,H=H,xgen=XG,xb=XB,Lx=LX,xbeach=XBE)
        tend=F.Tramp+(XB-XG)/cg(F.om,F.k,3.0)+12*T
        r=F.run(tend,T/100,gauges=(XB,),save_every=1)
        _aref[(T,H)]=abs(fit(r['t'],r['eta'][:,0],F.om,[],tend-8*T,tend))
    return _aref[(T,H)]
def run(D,T,mode,H=0.06,Nr=36,nper=30,tag=None,pdepth=True,fsave=False,tend=None,pcf=1.0,sg=0.9):
    S=fc.tube(D,Nr=Nr,nleg=1,interior=True,pc=fc.pc0*pcf,sg=sg); ptag=('' if pcf==1 else f'_pc{pcf:g}')+('' if sg==0.9 else f'_sg{sg:g}')
    if pdepth: S.pfun=S.p_of_z
    F=Flume2(mode=mode,S=S,T=T,H=H,xgen=XG,xb=XB,Lx=LX,xbeach=XBE,rho_i=1000*sg)
    om,k=F.om,F.k; c=cg(om,k,3.0); L=F.L
    K=F.Bm.T@S.Kt(F.u0)@F.Bm
    if mode=='flex':
        Nc=sla.null_space(F.C[None,:]); w2=np.sort(sla.eigvals(Nc.T@K@Nc,Nc.T@F.Mt@Nc).real)
    else: w2=np.sort(sla.eigvals(K,F.Mt).real)
    w2=w2[w2>1e-9]; ex=np.sqrt(w2[:3]); dt=T/100
    n=int(np.ceil(T/100/dt)); dt=T/100/n
    xs=(26.,26+L/5,26+L/3, 48.,48+L/5,48+L/3)
    if tend is None: tend=F.Tramp+(XB-XG)/c+nper*T
    t1,t2=tend-10*T,tend
    t0=time.time(); r=F.run_nm(tend,dt,gauges=xs,save_every=1,fsave=fsave); cpu=time.time()-t0
    t=r['t']; out=dict(D=D,T=T,mode=mode,H=H,dt=dt,cpu=cpu,t1=t1,t2=t2,k=k,L=L,wn=list(map(float,ex)))
    a=aref(T,H) if mode!='lo' else H/2
    out['aref']=a
    if mode in ('rigid','flex','fixed'):
        ai,ar=separate(t,r['eta'][:,:3],xs[:3],om,k,ex,t1,t2); at,_=separate(t,r['eta'][:,3:],xs[3:],om,k,ex,t1,t2)
        out.update(ai_ratio=abs(ai)/a,Kr=abs(ar)/abs(ai),Kt=abs(at)/abs(ai))
    if mode!='fixed':
        Nr_=S.Nr; u=np.array([F.Bm@y for y in r['y']]); U=u[:,:2*Nr_].reshape(len(t),Nr_,2)
        X0=S.X[:Nr_]+S.full(F.u0)[:Nr_]; rel=X0-X0.mean(0); cen=U.mean(1)
        rot=((U-cen[:,None,:])*np.c_[-rel[:,1],rel[:,0]][None]).sum((1,2))/(rel**2).sum()
        out['surge']=abs(fit(t,cen[:,0],om,ex,t1,t2))/a; out['heave']=abs(fit(t,cen[:,1],om,ex,t1,t2))/a
        out['roll']=abs(fit(t,rot,om,ex,t1,t2))/(a*k)
        rig=cen[:,None,:]+rot[:,None,None]*np.c_[-rel[:,1],rel[:,0]][None]; dfm=U-rig
        nrm=rel/np.hypot(rel[:,0],rel[:,1])[:,None]; un=(dfm*nrm[None]).sum(2)
        unc=[fit(t,un[:,i],om,ex,t1,t2)/a for i in range(Nr_)]
        out['un_re']=[float(z.real) for z in unc]; out['un_im']=[float(z.imag) for z in unc]
        out['deform']=float(np.sqrt(np.mean(np.abs(unc)**2)))
        out['lam_amp']=float(abs(fit(t,r['lam'],om,ex,t1,t2))/a)
        Tr=r['T']; T0=S.forces(F.u0)[1]; legs=[Tr.shape[1]-2,Tr.shape[1]-1]
        out['Tleg0']=float(T0[legs[0]]); out['Tleg']=[float(abs(fit(t,Tr[:,e],om,ex,t1,t2))/a) for e in legs]
        m=(t>=t1)&(t<=t2)
        out['Tleg_max']=[float(Tr[m,e].max()) for e in legs]; out['Tleg_min']=[float(Tr[m,e].min()) for e in legs]
        out['Tmem0']=float(T0[:Nr_].mean()); out['Tmem']=float(max(abs(fit(t,Tr[:,e],om,ex,t1,t2)) for e in range(Nr_))/a)
        out['Tmem_min']=float(Tr[m,:Nr_].min())
        np.savez(f'npz3/{mode}_D{D}_T{T}_H{H}'+ptag+'.npz',t=t,U=U,Tr=Tr,eta=r['eta'],xs=xs,X0=X0,fs=r['fs'] if fsave else 0,xfs=F.xfs,
                 Xall=S.X+S.full(F.u0),el=S.el)
    return out
if __name__=='__main__':
    os.makedirs('res3',exist_ok=True); os.makedirs('npz3',exist_ok=True)
    cases=[]
    for T in (1.6,1.8,1.9,2.0,2.1,2.2,2.3,2.4,2.5,2.6,2.7,3.0,3.2,3.5):
        for mode in ('flex','rigid'): cases.append((1.6,T,mode,0.06))
    for D in (0.6,1.0):
        for mode in ('flex','rigid'): cases.append((D,2.2,mode,0.06))
    part,npart=int(sys.argv[1]),int(sys.argv[2])
    for i,(D,T,mode,H) in enumerate(cases):
        if i%npart!=part: continue
        fn=f'res3/{mode}_D{D}_T{T}_H{H}.json'
        if os.path.exists(fn): continue
        o=run(D,T,mode,H=H)
        json.dump(o,open(fn,'w')); print(fn,round(o['cpu']),flush=True)
