"""theta_u/k at z=264 for c2 just above critical: is the CLASS-nboltz difference at k<=2e-4 time interpolation of a narrow peak?"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys; F=CROOT; sys.path.insert(0,F+'/class_tests'); from cmpl import *; from scipy.interpolate import CubicSpline as CS
z=np.load(F+'/independent_solver/out/nearcrit_B.npz'); ks=[1e-4,2e-4,5e-4,1e-3]; iz=list(z['z']).index(264.); X=-np.log(265.)
E=[1e-4,1e-3,1e-2]; p={**COS,**FIT,**B,'YHe':.2454,'output':'tCl','l_max_scalars':300,'k_output_values':','.join('%g'%k for k in ks)}
V={'default sampling':{},'sampling .005':{'perturbations_sampling_stepsize':.005},'sampling .005, tol 1e-7':{'perturbations_sampling_stepsize':.005,'tol_perturbations_integration':1e-7,'tol_background_integration':1e-11},'same, 24 nodes':{'perturbations_sampling_stepsize':.005,'tol_perturbations_integration':1e-7,'tol_background_integration':1e-11,'ncdm_N_momentum_bins':24}}
J=[(v,e) for v in V for e in E]; R=run([(AE,{**p,**V[v],'ae_c2':2.4384937e-3*(1+e)}) for v,e in J],24,6)
for (v,e),r in zip(J,R):
    if 'error' in r: print(v,e,r['error'][-200:]); continue
    ie=np.argmin(abs(z['eps']/e-1)); o=[]
    for i,k in enumerate(ks): la=np.log(r[f'p{i}_a']); y=r[f'p{i}_theta_ae_syn']/k; u=np.r_[True,np.diff(la)>0]; j=np.searchsorted(la,X); o.append('k=%g %+.3e (linear %+.3e, step dlna %.3f) / %+.3e'%(k,CS(la[u],y[u])(X),np.interp(X,la,y),la[j]-la[j-1],z['thu_c'][ie,list(z['k']).index(k),iz]/k))
    print('%-26s eps=%g '%(v,e),'  '.join(o))
