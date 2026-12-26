"""numerical noise of chi2(CMB) along a short line through the best fit, for several CLASS precision settings; and offset from the 'high' reference"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys; sys.path.insert(0,CROOT+'/setup')
from fitlib import *
HI=PREC['high']; pick=lambda *k:{a:HI[a] for a in k}
SET={'default':{},'accurate_lensing':pick('accurate_lensing'),'l_samp':pick('l_logstep','l_linstep'),'sources':pick('perturbations_sampling_stepsize'),'limber+hyper':pick('l_switch_limber','hyper_sampling_flat','hyper_flat_approximation_nu'),
 'neglect':pick(*[k for k in HI if 'neglect' in k]),'pert':pick('l_max_g','l_max_ur','l_max_pol_g','ur_fluid_approximation','ur_fluid_trigger_tau_over_tau_k','radiation_streaming_approximation','radiation_streaming_trigger_tau_over_tau_k'),
 'kmax10':pick('P_k_max_1/Mpc'),'q_dense':{'q_linstep':0.2,'k_per_decade_for_pk':20,'k_step_sub':0.02,'k_step_super':0.001},'tol':{'tol_perturbations_integration':1e-6,'tol_background_integration':1e-11},
 'HIGH':HI,'FIT':PREC['fit']}
if __name__=='__main__':
    names=sys.argv[1:] or list(SET); q=json.load(open(F+'/setup/baseline_cmb.json'))['CMB:m06']; x=q['params']; L=Likes(COMBO['CMB']); pl=pool(4,4); ref=None
    s=np.linspace(-1,1,12); d={'omega_b':1e-5,'omega_cdm':1e-4,'n_s':3e-4,'100*theta_s':3e-5}
    for nm in ['HIGH']+[n for n in names if n!='HIGH']:
        t0=time.time(); jobs=[({**BASE,**NU['m06'],**SET[nm],**{k:v+d.get(k,0)*a for k,v in x.items()}},) for a in s]; T=pl.starmap(theory,jobs,chunksize=1); tt=time.time()-t0
        c=[]
        for t in T: L.set_theories([t]); c.append(L.chi2s(q['nuis'],t))
        tot=np.array([sum(v.values()) for v in c]); f=np.polyfit(s,tot,3); rms=np.std(tot-np.polyval(f,s))*np.sqrt(12/8); 
        if ref is None: ref=tot
        print(f'{nm:18s} rms noise {rms:.3f}  mean offset from HIGH {np.mean(tot-ref):+.3f}  max dev {abs(tot-ref-np.mean(tot-ref)).max():.3f}  s/run(4thr) {tt/3:.1f}',flush=True)
