"""EFTCAMB Horava runs with the EFT perturbations switched on EARLY (default is a=1e-2, i.e. GR perturbations before z=99). usage: c2 c14 turn_on acc"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,os,time; os.environ['OMP_NUM_THREADS']='2'
F=CROOT; sys.path.insert(0,F+'/eftcamb'); sys.path.insert(1,F+'/setup')
import numpy as np, camb
c2,c14,ton,acc=map(float,sys.argv[1:5]); O=os.path.dirname(os.path.abspath(__file__))+'/out/eftcamb'; os.makedirs(O,exist_ok=True)
C=dict(H0=67.36,ombh2=0.02237,omch2=0.1200,mnu=0.,nnu=3.044,num_massive_neutrinos=0,YHe=0.2454,tau=0.0544,TCMB=2.7255,As=2.1e-9,ns=0.9649,omk=0.)
S={k:False for k in ['EFT_ghost_math_stability','EFT_mass_math_stability','EFT_ghost_stability','EFT_gradient_stability','EFT_mass_stability','EFT_additional_priors']}
e={} if c2==0 else dict(EFTflag=4,FullMappingEFTmodel=1,Horava_lambda=c2,Horava_eta=c14,Horava_xi=0.,EFTCAMB_turn_on_time=ton,EFTCAMB_skip_RGR=True,**S)
t=time.time(); p=camb.set_params(**C,lmax=3000,lens_potential_accuracy=0,AccuracyBoost=acc,lAccuracyBoost=acc,**e); p.NonLinear=camb.model.NonLinear_none; p.set_matter_power(redshifts=[0,1,10,100],kmax=3.); p.NonLinear=camb.model.NonLinear_none; p.set_for_lmax(3000,lens_potential_accuracy=0); p.max_eta_k=max(p.max_eta_k,25000); p.WantTensors=False
r=camb.get_results(p); c=r.get_cmb_power_spectra(p,CMB_unit='muK',lmax=2800); k,z,pk=r.get_matter_power_spectrum(minkh=1e-4,maxkh=3,npoints=400)
n=f'{O}/c2_{c2:g}_c14_{c14:g}_ton_{ton:g}_acc{acc:g}.npz'; np.savez(n,unlensed=c['unlensed_scalar'],lens_potential=c['lens_potential'],lensed=c['total'],k_h=k,pkz=np.array(z),pk=pk); print(n,round(time.time()-t,1),'s sigma8',r.get_sigma8()[-1],flush=True)
