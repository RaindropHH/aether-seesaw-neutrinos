"""EFTCAMB spectra with the EFT perturbations switched on at ton1 and ton2, same cosmology. Saves the difference that the late switch-on makes.
usage: eftrun.py <threads-from-env> <istart> <istop>"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # folder cosmology/
import sys,os,time; R=CROOT; sys.path.insert(0,R+'/eftcamb'); import numpy as np, camb
HERE=R+'/fit_posteriors/eft/'
S={k:False for k in ['EFT_ghost_math_stability','EFT_mass_math_stability','EFT_ghost_stability','EFT_gradient_stability','EFT_mass_stability','EFT_additional_priors']}
def run(x,H0,ton,eta=1e-5,acc=1.3,nl=False,skip=True,lmax=2700):
    th,ob,oc,lA,ns,tau,c2=x
    e={} if ton is None else dict(EFTflag=4,FullMappingEFTmodel=1,Horava_lambda=c2,Horava_eta=eta,Horava_xi=0.,EFTCAMB_turn_on_time=ton,EFTCAMB_skip_RGR=skip,**S)
    p=camb.set_params(H0=H0,ombh2=ob,omch2=oc,mnu=0.,nnu=3.044,num_massive_neutrinos=0,YHe=.2453,tau=tau,TCMB=2.7255,As=np.exp(lA)*1e-10,ns=ns,omk=0.,lmax=lmax,lens_potential_accuracy=0,AccuracyBoost=acc,lAccuracyBoost=acc,**e)
    p.NonLinear=camb.model.NonLinear_none; p.set_for_lmax(lmax,lens_potential_accuracy=0); p.max_eta_k=max(p.max_eta_k,30000); p.WantTensors=False
    r=camb.get_results(p); c=r.get_cmb_power_spectra(p,CMB_unit='muK',lmax=lmax)
    return dict(tt=c['total'][:,0],ee=c['total'][:,1],te=c['total'][:,3],bb=c['total'][:,2],pp=c['lens_potential'][:,0],s8=np.atleast_1d(0.),thstar=np.atleast_1d(r.get_derived_params()['thetastar']))
