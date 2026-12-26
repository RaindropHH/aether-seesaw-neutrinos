"""chi2(variant)-chi2(PREC fit) at the best-fit points of fitpts.json, CMB+DESI and P-ACT-L+DESI-free check at l_max 4000; nuisance parameters fixed. Error on a model comparison = difference to the GR massless column."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,json,time; sys.path.insert(0,CROOT+'/setup'); from fitlib import *
AE=F+'/class_aether'; Q=json.load(open('fitpts.json')); NM=list(Q)
V={'fit':{},'fit again, h shifted 1e-6 (noise)':None,
 'relic: 30 momentum nodes':{'ncdm_N_momentum_bins':30},'relic: l_max 30':{'l_max_ncdm':30},'relic: 3 species':{'N_ncdm':3},'relic: fluid trigger 60, l_max 30':{'ncdm_fluid_trigger_tau_over_tau_k':60.,'l_max_ncdm':30},'relic: no streaming':{'ae_streaming_approximation':0},
 'ODE tol 1e-6':{'tol_perturbations_integration':1e-6},'time sampling .05':{'perturbations_sampling_stepsize':.05},'k sampling x1.5':{'k_step_sub':.033,'k_step_super':.0013,'k_per_decade_for_pk':20,'k_per_decade_for_bao':100},'q sampling':{'q_linstep':.3,'hyper_sampling_flat':12.,'q_logstep_spline':100.},'P_k_max 10':{'P_k_max_1/Mpc':10.},
 'physics: recfast':{'recombination':'recfast'},'physics: YHe of GR (.2453)':{'YHe':.2453},'physics: linear lensing':{'non_linear':'none'},'physics: halofit':{'non_linear':'halofit','hmcode_version':None},'physics: HMcode 2020':{'hmcode_version':'2020'}}
def par(n,v):
    p=dict(Q[n]['fixed']); p.update(Q[n]['params'])
    if v is None: p['ln10^{10}A_s']=p['ln10^{10}A_s']; p['omega_cdm']=p['omega_cdm']*(1+3e-6); return p
    if any(k.startswith(('ncdm','ae_','l_max_ncdm')) or k=='N_ncdm' for k in v) and 'ae_mu0sq' not in p: return None
    p.update(v); return {k:x for k,x in p.items() if x is not None}
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    L=Likes(COMBO['CMB']+['desi']); J=[(n,a) for a in V for n in NM if par(n,V[a]) is not None]
    pl=pool(8,3); T=dict(zip(J,pl.starmap(theory,[(par(n,V[a]),AE) for n,a in J],chunksize=1))); pl.close()
    pl=pool(2,12); t0=time.time(); H=dict(zip(NM,pl.starmap(theory,[({**Q[n]['fixed'],**PREC['high'],**Q[n]['params'],**({'l_max_ncdm':30,'ncdm_N_momentum_bins':20,'ncdm_fluid_trigger_tau_over_tau_k':60.} if 'ae_mu0sq' in Q[n]['fixed'] else {})},AE) for n in NM],chunksize=1))); print('high: %.0fs for 4 runs, 2x12 threads'%(time.time()-t0))
    for n in NM: T[n,'HIGH (all settings)']=H[n]
    def c(n,t): L.set_theories([t]); o=L.chi2s(Q[n]['nuis'],t); return np.array([o[k] for k in L.keys])
    C={k:c(k[0],t) for k,t in T.items() if t is not None}; print('models:',NM,'\nentries: dchi2 total (lowTT lowEE camspec actlens desi); last: error on (model - GR massless)')
    for a in list(V)[1:]+['HIGH (all settings)']:
        d={n:C[n,a]-C[n,'fit'] for n in NM if (n,a) in C}; s=lambda x:'%+.3f (%s)'%(x.sum(),' '.join('%+.3f'%y for y in x))
        print('%-36s'%a,' | '.join(s(d[n]) if n in d else '-' for n in NM),' || ',' '.join('%+.3f'%(d[n].sum()-(d['GR massless'].sum() if 'GR massless' in d else 0)) for n in NM[1:] if n in d))
