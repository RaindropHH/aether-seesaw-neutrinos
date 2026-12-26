"""EFTCAMB spectra at a best-fit point. usage: json out"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,json; F=CROOT; sys.path.insert(0,F+'/eftcamb'); import numpy as np, camb
J=json.load(open(sys.argv[1])); S={k:False for k in ['EFT_ghost_math_stability','EFT_mass_math_stability','EFT_ghost_stability','EFT_gradient_stability','EFT_mass_stability','EFT_additional_priors']}
e={} if J['c2']==0 else dict(EFTflag=4,FullMappingEFTmodel=1,Horava_lambda=J['c2'],Horava_eta=J.get('c14',1e-5),Horava_xi=0.,EFTCAMB_turn_on_time=J.get('ton',1e-7),EFTCAMB_skip_RGR=True,**S)
p=camb.set_params(H0=J['H0'],ombh2=J['ob'],omch2=J['oc'],mnu=0.,nnu=3.044,num_massive_neutrinos=0,YHe=J['YHe'],tau=J['tau'],TCMB=2.7255,As=J['As'],ns=J['ns'],omk=0.,lmax=4000,lens_potential_accuracy=0,AccuracyBoost=J.get('acc',1.3),lAccuracyBoost=J.get('acc',1.3),**e)
p.NonLinear=camb.model.NonLinear_none; p.set_for_lmax(4000,lens_potential_accuracy=0); p.max_eta_k=max(p.max_eta_k,40000); p.WantTensors=False
if 'noapp' in J: p.Accuracy.lSampleBoost=J['noapp']
r=camb.get_results(p); d=r.get_derived_params(); print(sys.argv[2][-12:],{k:round(d[k],6) for k in ('thetastar','rstar','zstar','rdrag')},flush=True)
c=r.get_cmb_power_spectra(p,CMB_unit='muK',lmax=4000); np.savez(sys.argv[2],lensed=c['total'],pp=c['lens_potential'][:,0],un=c['unlensed_scalar'])
