"""Production: transfers (KT x ZT), P(k), C_l for all models at fixed h=0.6736. usage: run_all.py [transfers] [cl]"""
from nb import *; import sys,time; from multiprocessing import Pool
crit=Model('B',MB,3e-3).c2crit()[0]; critA=Model('A',MA,1e-3).c2crit()[0]
MODELS={'GR':dict()}
MODELS.update({f'c2only_{c:g}':dict(c2=c) for c in (3e-4,1e-3,2.41e-3,2.6e-3,3e-3,5e-3,1e-2)})
MODELS.update({f'B_{c:g}':dict(m=MB,c2=c) for c in (2.6e-3,3e-3,5e-3)}); MODELS.update({f'A_{c:g}':dict(m=MA,c2=c) for c in (3e-4,1e-3)})
MODELS.update({f'Bcrit_x{1+e:g}':dict(m=MB,c2=crit*(1+e)) for e in (1e-4,1e-3,1e-2)})
XT=-np.log1p(ZT); ZP=np.array([100,10,3,1,.5,0.]); XP=-np.log1p(ZP)
KEYS=['phi','psi','phid','thu','thu_c','dc','tc','db','tb','F0','F1','F2','drn','qn','S','Dcb_cdm','db_cdm','Dc','H','K','W0','Deff','res00']
def thstar(M):
    i=np.argmin(abs(M.kap(M.xg)-.0544-1)); x=brentq(lambda x:M.kap(x)-.0544-1,M.xg[i]-.1,M.xg[i]+.1); xs=np.linspace(np.log(1e-9),x,20001); R=.75*M.ob/OG*np.exp(xs); H=M.back(xs)['H']; rs=np.trapezoid(1/np.sqrt(3*(1+R))/H,xs)+np.exp(0)/np.sqrt(3)/H[0]
    return 100*rs/(M.t0-np.interp(x,M.xg,M.taug)),np.exp(-x)-1,rs
def tj(a):
    n,k,wh=a; kw=MODELS[n]
    if wh=='T':
        M=Model(n,**kw,**({} if 'm' not in kw else dict(ln=45)),lg=40); d=gi(M.run(k,XT,rtol=1e-9,atol=1e-10),k,M,XT); d['Dtot_poisson']=-2*k*k*d['phi']/d['K']/(M.back(XT)['rho']-M.oL); return {q:d[q] for q in KEYS+['Dtot_poisson','rhon']}
    M=Model(n,**kw); d=gi(M.run(k,XP,rtol=1e-8,atol=1e-9),k,M,XP); return dict(Dcb=d['Dcb_cdm'],W=d['phi']+d['psi'],Dm=(d['Dcb_cdm']*(M.ob+M.oc)*np.exp(-3*XP)+d['drncom'])/((M.ob+M.oc)*np.exp(-3*XP)+d['rhon']))
if __name__=='__main__':
    what=sys.argv[1:] or ['transfers','cl']
    if 'transfers' in what:
        J=[(n,k,'T') for n in MODELS for k in KT[::-1]]+[(n,k,'P') for n in MODELS for k in KP[::-1]]
        with Pool(10) as p: R=dict(zip(J,p.map(tj,J,chunksize=1)))
        for n in MODELS:
            M=Model(n,**MODELS[n]); z=np.r_[np.geomspace(1e6,1,300)-1]; b=M.back(-np.log1p(z)); th=thstar(M)
            o={'tr_'+q:np.array([R[n,k,'T'][q] for k in KT]) for q in KEYS+['Dtot_poisson','rhon']}
            f=2*np.pi**2/KP**3*A_S*(KP/.05)**(N_S-1); o.update(P_cb=(np.array([R[n,k,'P']['Dcb'] for k in KP]).T)**2*f,P_m=(np.array([R[n,k,'P']['Dm'] for k in KP]).T)**2*f,P_weyl=(np.array([R[n,k,'P']['W'] for k in KP]).T)**2*f)
            np.savez(f'out/model_{n}.npz',k=KT,z=ZT,kP=KP,zP=ZP,bg_z=z,bg_H=b['H']*(1+z),bg_rho=b['rho'],bg_P=b['P'],bg_W0=b['W0'],omega_L=M.oL,c2=M.c2,tau0=M.t0,zre=M.zre,thstar=th[0],zstar=th[1],rstar=th[2],margin=M.marg,m_eV=M.m,**o); print(n,'c2 %.6g oL %.5f tau0 %.2f zre %.4f 100theta* %.5f z* %.2f r* %.3f margin %.2e'%(M.c2,M.oL,M.t0,M.zre,*th,M.marg),flush=True)
    if 'cl' in what:
        for n,kw in MODELS.items():
            t=time.time(); mean=dict(mean=True) if n[0]=='B' else {}; c=cls(Model(n,**kw,**mean)); np.savez(f'out/cl_{n}.npz',**c); print('cl',n,round(time.time()-t),'s',flush=True)
        for n in ('c2only_1e-2'.replace('1e-2','0.01'),'B_0.003'): np.savez(f'out/cl_{n}_fixedxe.npz',**cls(Model(n,**MODELS[n],rec='fixed',**(dict(mean=True) if n[0]=='B' else {}))))
        t0=thstar(Model())[0]
        for n in ('B_0.0026','B_0.003','A_0.001'):
            kw={**MODELS[n],**(dict(mean=True) if n[0]=='B' else {})}; h=brentq(lambda h:thstar(Model(n,h=h,**kw))[0]-t0,.62,.75,xtol=1e-6); M=Model(n,h=h,**kw); np.savez(f'out/cl_{n}_fixedtheta.npz',h=h,**cls(M)); print(n,'fixed theta*: h=%.5f'%h,flush=True)
