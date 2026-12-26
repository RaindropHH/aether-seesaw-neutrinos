import sys,time,os
sys.path.insert(0,sorted(__import__('glob').glob(sys.argv[1]+'/build/lib.*'))[0])
import classy,numpy as np
base={'100*theta_s':1.0419,'omega_b':0.0223,'omega_cdm':0.1195,'ln10^{10}A_s':3.045,'n_s':0.966,'tau_reio':0.056,'N_ur':3.044}
mnu={'N_ur':2.0308,'N_ncdm':1,'m_ncdm':0.06}
PREC={'default':{},'act':{'accurate_lensing':1,'delta_l_max':1800,'l_logstep':1.025,'l_linstep':20,'perturbations_sampling_stepsize':0.05,'l_switch_limber':30.,'hyper_sampling_flat':32.,'l_max_g':40,'l_max_ur':35,'l_max_pol_g':60,'ur_fluid_approximation':2,'ur_fluid_trigger_tau_over_tau_k':130.,'radiation_streaming_approximation':2,'radiation_streaming_trigger_tau_over_tau_k':240.,'hyper_flat_approximation_nu':7000.,'transfer_neglect_delta_k_S_t0':0.17,'transfer_neglect_delta_k_S_t1':0.05,'transfer_neglect_delta_k_S_t2':0.17,'transfer_neglect_delta_k_S_e':0.17}}
lmax=int(sys.argv[2]); pr=sys.argv[3]; nu=sys.argv[4]
for i in range(3):
    c=classy.Class(); d=dict(base); d.update(PREC[pr]); d.update({'output':'tCl,pCl,lCl,mPk','lensing':'yes','l_max_scalars':lmax,'non_linear':'hmcode','P_k_max_1/Mpc':1. if lmax<5000 else 10.})
    if nu=='m': d.update(mnu)
    if i==2: d['omega_b']*=1.001
    t=time.time(); c.set(d); c.compute(); x=c.lensed_cl(lmax); t=time.time()-t
    if i: print(os.environ.get('OMP_NUM_THREADS'),lmax,pr,nu,'%.2f s'%t,flush=True)
