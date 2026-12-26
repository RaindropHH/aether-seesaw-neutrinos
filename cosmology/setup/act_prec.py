import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,resource; sys.path.insert(0,CROOT+'/setup')
from fitlib import *
fit=PREC['fit']; V={'fit':fit,'fit+acclens':{**fit,'accurate_lensing':1},'fit+k5':{**fit,'P_k_max_1/Mpc':5.},'fit+k5+acclens+dl':{**fit,'P_k_max_1/Mpc':5.,'accurate_lensing':1,'delta_l_max':1800},'fit+k10+acclens':{**fit,'P_k_max_1/Mpc':10.,'accurate_lensing':1},'high':PREC['high'],**{'fit+'+n:{**fit,**{k:PREC['high'][k] for k in ks}} for n,ks in dict(src=['perturbations_sampling_stepsize'],lims=['l_switch_limber'],hyp=['hyper_sampling_flat','hyper_flat_approximation_nu'],negl=[k for k in PREC['high'] if 'neglect' in k],pert=['l_max_g','l_max_ur','l_max_pol_g','ur_fluid_approximation','ur_fluid_trigger_tau_over_tau_k','radiation_streaming_approximation','radiation_streaming_trigger_tau_over_tau_k'],lmaxg=['l_max_g','l_max_ur','l_max_pol_g'],ufa=['ur_fluid_approximation','ur_fluid_trigger_tau_over_tau_k'],dl=['delta_l_max']).items()}}
v,lm=sys.argv[1],int(sys.argv[2]); x=json.load(open(F+'/setup/baseline_cmb.json'))['CMB+desi:massless']['params']; t0=time.time()
t=theory({**BASE,**NU['massless'],**V[v],**x,'l_max_scalars':lm}); dt=time.time()-t0; m=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6
if t is None: sys.exit(v+' FAILED')
L=Likes(['planckcut','actlite']) if lm>5000 else Likes(['camspec','actlens']); 
q={**{k:NUIS[k][0] for k in L.nuis},'A_act':1.001,'P_act':1.0,'A_planck':1.}; L.set_theories([t]); print(v,lm,'time %.1f s  peak mem %.1f GB'%(dt,m),{k:round(a,3) for k,a in L.chi2s(q,t).items()},flush=True)
