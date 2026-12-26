"""EFTCAMB LCDM and Horava (c13=0) spectra, massless neutrinos.
Mapping: Horava_lambda = lambda-1 = c2 ; Horava_eta = c14 (=alpha) ; Horava_xi = xi-1 = 0 (c13=0).
EFTCAMB background: 3H^2 = 8piG_N rho (1-eta/2)/(1+3 lambda/2), i.e. G_cosmo/G_N=(1-c14/2)/(1+3c2/2). omega_i use G_N; H0 is the real H0 (flat, Lambda closes).
usage: python eftcamb_spectra.py <outdir> [acc]"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,json,time,os
F=CROOT; sys.path.insert(0,F+'/eftcamb')
import numpy as np, camb
assert camb.__file__.startswith(F+'/eftcamb')
out=sys.argv[1]; acc=float(sys.argv[2]) if len(sys.argv)>2 else 1.
COSMO=dict(H0=67.36,ombh2=0.02237,omch2=0.1200,mnu=0.,nnu=3.044,num_massive_neutrinos=0,YHe=0.2454,tau=0.0544,TCMB=2.7255,As=2.1e-9,ns=0.9649,omk=0.)
STAB={k:False for k in ['EFT_ghost_math_stability','EFT_mass_math_stability','EFT_ghost_stability','EFT_gradient_stability','EFT_mass_stability','EFT_additional_priors']}
def run(name,eft):
    t=time.time(); p=camb.set_params(**COSMO,lmax=3000,lens_potential_accuracy=0,AccuracyBoost=acc,lAccuracyBoost=acc,**eft)
    p.NonLinear=camb.model.NonLinear_none; p.set_matter_power(redshifts=[0,1,10,100],kmax=5.); p.NonLinear=camb.model.NonLinear_none
    p.set_for_lmax(3000,lens_potential_accuracy=0); p.max_eta_k=max(p.max_eta_k,25000); p.WantTensors=False
    r=camb.get_results(p); c=r.get_cmb_power_spectra(p,CMB_unit='muK',lmax=2800)
    k,z,pk=r.get_matter_power_spectrum(minkh=1e-4,maxkh=3,npoints=400)
    zz=np.array([0,.3,.5,1,2,5,10,100,1000.]); d=r.get_derived_params()
    meta=dict(name=name,cosmo=COSMO,eft=eft,accuracy=acc,camb_version=camb.__version__,derived=d,sigma8=[float(x) for x in np.atleast_1d(r.get_sigma8())],seconds=time.time()-t,
      note='lensed/unlensed: D_l in muK^2, columns TT EE BB TE; lens_potential: [L(L+1)]^2 C_L^pp/2pi, (dT, dE); pk: (Mpc/h)^3, rows z=pkz; all linear')
    np.savez(f'{out}/{name}.npz',lensed=c['total'],unlensed=c['unlensed_scalar'],lens_potential=c['lens_potential'],k_h=k,pkz=np.array(z),pk=pk,z_bg=zz,H_z=r.hubble_parameter(zz),meta=json.dumps(meta))
    json.dump(meta,open(f'{out}/{name}.json','w'),indent=1)
    print(name,'theta*',d['thetastar'],'rdrag',d['rdrag'],'sig8',meta['sigma8'],'t',round(meta['seconds'],1),flush=True)
os.makedirs(out,exist_ok=True)
run('lcdm_eftflag0',{})
H=lambda l,e:dict(EFTflag=4,FullMappingEFTmodel=1,Horava_lambda=l,Horava_eta=e,Horava_xi=0.,**STAB)
jobs=[('horava_c2_%.1e_c14_%.0e'%(l,e),l,e) for l in (1e-3,2.4e-3,1e-2) for e in (1e-4,1e-5,1e-6,2e-7)]+[('horava_c2_%.1e_c14_%.0e'%(2.4e-3,1e-3),2.4e-3,1e-3)]
for n,l,e in jobs:
    try: run(n,H(l,e))
    except Exception as x: print('FAILED',n,repr(x)[:300],flush=True)
