"""trace the two residuals of v2_compare"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import pickle,sys,numpy as np; F=CROOT; R=pickle.load(open('class_runs.pkl','rb')); O=F+'/independent_solver/out/'
sys.path.insert(0,F+'/class_tests'); from cmpl import *; from scipy.interpolate import CubicSpline as CS
T0=np.load(O+'model_GR.npz'); t=np.load(O+'model_B_0.003.npz'); kP=t['kP']; idx=[np.argmin(abs(kP-x)) for x in (1.3e-4,3e-4,1e-3,3e-3,.01,.02,.05,.1,.2,.4,.6,.9)]
p={**COS,**FIT,'YHe':.2454,'output':'tCl,pCl,lCl,mPk','l_max_scalars':2600,'P_k_max_1/Mpc':1.2,'z_max_pk':110}
V={'fit':{},'relics: no fluid/streaming, lmax45':{'ae_streaming_approximation':0,'ncdm_fluid_approximation':3,'l_max_ncdm':45},'relics: fluid trigger 100':{'ncdm_fluid_trigger_tau_over_tau_k':100.,'l_max_ncdm':45},'fine sources+tol':{'perturbations_sampling_stepsize':.02,'tol_perturbations_integration':1e-7,'k_per_decade_for_pk':40}}
M=[('B',{**B,'ae_c2':3e-3}),("m'=0 relics, c2=0.003",{'ae_mprime':'0,0,0','ae_c2':3e-3}),('ur, c2=0.003',{'N_ur':3.044,'ae_c2':3e-3}),('GR ur',{'N_ur':3.044})]
J=[(a,b) for a in V for b,_ in M]; r=run([(AE,{**p,**V[a],**dict(M)[b]},{'zpk':[0,1,10,30,60,100]}) for a,b in J],24,8); r=dict(zip(J,r))
for q in r.values(): assert 'error' not in q,q['error']
print('k=','  '.join('%7.1e'%kP[i] for i in idx))
for z in (100,0):
    j=list(t['zP']).index(z); n=t['P_cb'][j]/T0['P_cb'][j]-1; print('z=%g nboltz response %%      '%z,'  '.join('%7.3f'%(100*n[i]) for i in idx))
    for a in V:
        f=lambda b:np.interp(np.log(kP),np.log(r[a,b]['kk']),np.log(r[a,b]['plin%g'%z])); 
        print('  B: CLASS-nboltz [pp] %-36s'%a,'  '.join('%7.3f'%(100*(np.exp(f('B')-f('GR ur'))[i]-1-n[i])) for i in idx)); print("  m'=0 relics vs ur, same c2 [%%] %-26s"%a,'  '.join('%7.3f'%(100*(f("m'=0 relics, c2=0.003")-f('ur, c2=0.003'))[i]) for i in idx))
print('time',{k:round(q['time']) for k,q in r.items()})
print('\nhigh-k transfers with cubic interpolation in ln a, k and z=1100..0')
KT=T0['k']; ZU=[1100,264,100,30,10,3,1,.3,0]; jz=[list(T0['z']).index(z) for z in ZU]; x=-np.log1p(ZU)
for nme in ('B_0.003','c2only_0.01','A_0.001'):
    m=np.load(O+f'model_{nme}.npz')
    for i in range(8,12):
        s=lambda rr,q:(lambda A:CS(A[0],A[1])(x))((lambda a:(np.log(rr[f'p{i}_a'])[a],rr[f'p{i}_{q}'][a]))(np.r_[True,np.diff(rr[f'p{i}_a'])>0]))
        g=lambda rr:s(rr,'phi')+s(rr,'psi'); n=(m['tr_phi']+m['tr_psi'])[i,jz]; n0=(T0['tr_phi']+T0['tr_psi'])[i,jz]
        print(nme,'k=%g'%KT[i],'effect %',np.round(100*(n/n0-1),2),'diff pp',np.round(100*(g(R[nme])/g(R['GR'])-n/n0),3))
