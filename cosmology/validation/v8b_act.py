"""(1) size of the nonlinear lensing correction in chi2; (2) P-ACT-L+DESI (l_max 9100): fits of GR massless and B, then precision variants at those points; (3) timing"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,json,time; sys.path.insert(0,CROOT+'/setup'); from fitlib import *
AE=F+'/class_aether'
if __name__=='__main__':
    Q=json.load(open('fitpts.json')); NM=list(Q); pl=pool(8,3); L=Likes(COMBO['CMB']+['desi'])
    P=[{**Q[n]['fixed'],**Q[n]['params']} for n in NM]; lin=[{k:v for k,v in p.items() if k not in('non_linear','hmcode_version')} for p in P]; T=pl.starmap(theory,[(p,AE) for p in P+lin],chunksize=1)
    def c(L,q,t): L.set_theories([t]); return L.chi2s(q,t)
    for i,n in enumerate(NM): a,b=c(L,Q[n]['nuis'],T[i]),c(L,Q[n]['nuis'],T[i+4]); print('linear lensing, fixed parameters: %-22s'%n,{k:round(b[k]-a[k],3) for k in a},'total %+.3f'%(sum(b.values())-sum(a.values())),flush=True)
    L2=Likes(COMBO['P-ACT-L']+['desi']); base={**BASE,**PREC['fit'],'l_max_scalars':9100}; O={}
    for n,v in (('GR massless',NU['massless']),('B c2=2.6e-3',{'ae_mu0sq':.1,'N_ncdm':1,'ae_c2':2.6e-3})):
        r=minimise(L2,pl,{**base,**v},class_dir=AE,x0={k:Q[n]['params'][k] for k in P0}); O[n]=r; print(n,'P-ACT-L+DESI chi2 %.2f'%r['chi2_total_smooth_lowE'],{k:round(x,2) for k,x in r['chi2'].items()},{k:round(x,5) for k,x in r['params'].items()},'%.0fs'%r['seconds'],flush=True)
    json.dump(O,open('fitpts_act.json','w'),default=float)
    V={'fit':{},'time sampling .05':{'perturbations_sampling_stepsize':.05},'ODE tol 1e-6':{'tol_perturbations_integration':1e-6},'relic l_max 30, trigger 60':{'l_max_ncdm':30,'ncdm_fluid_trigger_tau_over_tau_k':60.},'P_k_max 10':{'P_k_max_1/Mpc':10.},'halofit':{'non_linear':'halofit'}}
    J=[(n,a) for a in V for n in O if not(a.startswith('relic') and n[0]=='G')]
    mk=lambda n,a:{k:x for k,x in {**O[n]['fixed'],**O[n]['params'],**V[a]}.items() if not(a=='halofit' and k=='hmcode_version')}
    T=dict(zip(J,pl.starmap(theory,[(mk(*j),AE) for j in J],chunksize=1))); C={j:sum(c(L2,O[j[0]]['nuis'],t).values()) for j,t in T.items()}
    for a in list(V)[1:]: print('P-ACT-L %-28s'%a,{n:round(C[n,a]-C[n,'fit'],3) for n in O if (n,a) in C})
    pl.close()
    for th in (2,4,8):
        pl=pool(1,th); 
        for n,v,lm in (('GR massless',NU['massless'],4000),('B 1 species',{'ae_mu0sq':.1,'N_ncdm':1,'ae_c2':2.6e-3},4000),('B 1 species',{'ae_mu0sq':.1,'N_ncdm':1,'ae_c2':2.6e-3},9100)):
            p={**base,**v,**P0,'l_max_scalars':lm}; pl.apply(theory,(p,AE)); t=time.time(); pl.apply(theory,(p,AE)); print('timing %d threads l_max %d %s: %.1f s'%(th,lm,n,time.time()-t),flush=True)
        pl.close()
