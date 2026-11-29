"""FNPF flume runs: membrane tube (interior liquid) vs rigid tube, same layout as the linear runs (runcase3)."""
import numpy as np, time, sys, json, os
import os as _os; sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
from fnpf import FNPF; import flumecase as fc; from anal import cg
from runcase3 import fit, separate
XG,XB,LX,XBE=20.0,40.0,90.0,60.0
def mk(S,mode,T,H,linear=False,rho_i=900.): return FNPF(S,mode=mode,T=T,H=H,rho_i=rho_i,xgen=XG,xb=XB,Lx=LX,xbeach=XBE,dxb=0.4,nwall=12,linear=linear)
_aref={}
def aref(T,H,dt):
    fn=f'resF/empty_T{T}_H{H}.json'
    if os.path.exists(fn): return json.load(open(fn))
    F=mk(None,'empty',T,H); tend=F.Tramp+(XB-XG)/cg(F.om,F.k,3.0)+12*T
    r=F.run(tend,dt,gauges=(XB,)); t=r['t']; e=r['eta'][:,0]; m=t>tend-8*T
    o=dict(a1=float(abs(fit(t,e,F.om,[],tend-8*T,tend))),a2=float(abs(fit(t,e,2*F.om,[],tend-8*T,tend))),
           crest=float(e[m].max()),trough=float(e[m].min()))
    json.dump(o,open(fn,'w')); return o
def run(D,T,mode,H=0.06,Nr=36,nper=30,fsave=False,tend=None,dtfac=50,linear=False,pcf=1.0,sg=0.9,reuse=None):
    S=fc.tube(D,Nr=Nr,nleg=1,interior=True,pc=fc.pc0*pcf,sg=sg); ptag=('' if pcf==1 else f'_pc{pcf:g}')+('' if sg==0.9 else f'_sg{sg:g}'); S.pfun=S.p_of_z
    F=mk(S,mode,T,H,linear,1000*sg); om,k=F.om,F.k; c=cg(om,k,3.0); L=F.L
    lin=json.load(open(f'res3/{mode}_D{D}_T{T}_H0.06{ptag}.json')); ex=lin['wn']
    dt=T/dtfac
    xs=(26.,26+L/5,26+L/3, 48.,48+L/5,48+L/3)
    if tend is None: tend=F.Tramp+(XB-XG)/c+nper*T
    t1,t2=tend-10*T,tend
    t0=time.time(); r=F.run(tend,dt,gauges=xs,fsave=fsave) if reuse is None else reuse; cpu=time.time()-t0
    tst=F.Tramp+(XB-XG)/c+12*T
    if 'fail_t' in r and r['fail_t']-0.5*T-8*T>=tst:      # late failure: analyse the steady part before it
        t2=r['fail_t']-0.5*T; t1=t2-8*T
    t=r['t']; out=dict(D=D,T=T,mode=mode,H=H,dt=dt,cpu=cpu,t1=t1,t2=t2,k=k,L=L,wn=ex,linear=linear)
    if 'fail_t' in r:
        Tr=r['T']; out.update(fail_t=float(r['fail_t']),Tleg_min_hist=float(Tr[:,-2:].min()),Tmem_min_hist=float(Tr[:,:S.Nr].min()))
        if reuse is None: np.savez(f'npzF/{mode}_D{D}_T{T}_H{H}{ptag}_fail.npz',t=t,Tr=Tr,eta=r['eta'],y=r['y'])
        if r['fail_t']-0.5*T-8*T<tst: return out
        out.update(t1=t1,t2=t2,partial=True)
    A=aref(T,H,dt); a=A['a1']; out['aref']=a; out['aref2']=A['a2']
    ai,ar=separate(t,r['eta'][:,:3],xs[:3],om,k,ex,t1,t2); at,_=separate(t,r['eta'][:,3:],xs[3:],om,k,ex,t1,t2)
    out.update(ai_ratio=abs(ai)/a,Kr=abs(ar)/abs(ai),Kt=abs(at)/abs(ai))
    k2=__import__('nwt').wavenumber(2*om,3.0)
    m=(t>=t1)&(t<=t2)
    out['eta_t_max']=float(r['eta'][m,3:].max()); out['eta_t_min']=float(r['eta'][m,3:].min())
    out['h2_trans']=float(np.mean([abs(fit(t,r['eta'][:,j],2*om,[],t1,t2)) for j in (3,4,5)])/a)
    Nr_=S.Nr; u=np.array([F.B@y for y in r['y']]); U=u[:,:2*Nr_].reshape(len(t),Nr_,2)
    X0=S.X[:Nr_]+S.full(F.u0)[:Nr_]; rel=X0-X0.mean(0); cen=U.mean(1)
    rot=((U-cen[:,None,:])*np.c_[-rel[:,1],rel[:,0]][None]).sum((1,2))/(rel**2).sum()
    out['surge']=abs(fit(t,cen[:,0],om,ex,t1,t2))/a; out['heave']=abs(fit(t,cen[:,1],om,ex,t1,t2))/a
    out['roll']=abs(fit(t,rot,om,ex,t1,t2))/(a*k)
    out['surge_mean']=float(cen[m,0].mean()); out['heave_mean']=float(cen[m,1].mean())
    out['heave_max']=float(cen[m,1].max()); out['heave_min']=float(cen[m,1].min())
    out['heave2']=abs(fit(t,cen[:,1],2*om,[],t1,t2))/a
    rig=cen[:,None,:]+rot[:,None,None]*np.c_[-rel[:,1],rel[:,0]][None]; dfm=U-rig
    nrm=rel/np.hypot(rel[:,0],rel[:,1])[:,None]; un=(dfm*nrm[None]).sum(2)
    unc=[fit(t,un[:,i],om,ex,t1,t2)/a for i in range(Nr_)]
    out['un_re']=[float(z.real) for z in unc]; out['un_im']=[float(z.imag) for z in unc]
    out['deform']=float(np.sqrt(np.mean(np.abs(unc)**2)))
    out['dA_max']=float(np.abs(r['dA']).max())
    Tr=r['T']; T0=S.forces(F.u0)[1]; legs=[Tr.shape[1]-2,Tr.shape[1]-1]
    out['Tleg0']=float(T0[legs[0]]); out['Tleg']=[float(abs(fit(t,Tr[:,e],om,ex,t1,t2))/a) for e in legs]
    out['Tleg_max']=[float(Tr[m,e].max()) for e in legs]; out['Tleg_min']=[float(Tr[m,e].min()) for e in legs]
    out['Tleg_mean']=[float(Tr[m,e].mean()) for e in legs]
    out['Tmem0']=float(T0[:Nr_].mean()); out['Tmem']=float(max(abs(fit(t,Tr[:,e],om,ex,t1,t2)) for e in range(Nr_))/a)
    out['Tmem_min']=float(Tr[m,:Nr_].min()); out['Tmem_max']=float(Tr[m,:Nr_].max())
    tag='L' if linear else ''
    np.savez(f'npzF/{mode}{tag}_D{D}_T{T}_H{H}{ptag}.npz',t=t,U=U,Tr=Tr,eta=r['eta'],xs=xs,X0=X0,fs=r['fs'] if fsave else 0,xfs=F.xc,
             Xall=S.X+S.full(F.u0),el=S.el,lam=r['lam'],dA=r['dA'])
    return out
if __name__=='__main__':
    os.makedirs('resF',exist_ok=True); os.makedirs('npzF',exist_ok=True)
    D,T,mode,H=float(sys.argv[1]),float(sys.argv[2]),sys.argv[3],float(sys.argv[4])
    kw={}; sfx=''
    for a in sys.argv[5:]:
        k_,v_=a.split('='); kw[k_]=float(v_) if k_!='dtfac' else int(v_); sfx+=f'_{k_}{v_}'
    fn=f'resF/{mode}_D{D}_T{T}_H{H}{sfx}.json'
    o=run(D,T,mode,H=H,fsave=True,**kw)
    json.dump(o,open(fn,'w'))
    print(fn,{k:(round(v,3) if isinstance(v,float) else v) for k,v in o.items() if k not in('un_re','un_im','wn')},flush=True)
