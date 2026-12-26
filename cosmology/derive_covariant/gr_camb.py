"""Check 6. m'=0, c2=0: mini.py against CAMB, Weyl potential per unit curvature and delta_cdm."""
import numpy as np, camb
from mini import *
p=camb.CAMBparams(); p.set_cosmology(H0=67.7,ombh2=.0224,omch2=.12,mnu=0,num_massive_neutrinos=0,nnu=3.044,YHe=.245); p.WantTransfer=True; p.set_matter_power(redshifts=[0,1,30,300,3000],kmax=1); p.set_accuracy(AccuracyBoost=2)
p.Reion.Reionization=False; r=camb.get_results(p); ks=np.array([1e-4,1e-3,3e-3,.01,.03,.1]); ev=r.get_redshift_evolution(ks,[3000,300,30,1,0],['Weyl','delta_cdm'])
for i,k in enumerate(ks):
    N=np.log(1/(1+np.array([3000,300,30,1,0.]))); R=Run(Cosmo([0.],nq=24,xmax=30.),k,Neval=N); o=R.out(); L=(o['phi']+o['psi'])/2*k*k
    print(f'k={k:6.4f} Weyl ratio-1 at z=3000,300,30,1,0:',np.round(np.abs(L/ev[i,:,0])-1,5),' delta_cdm ratio-1',np.round(np.abs(R.y[1]/ev[i,:,1])-1,5))
