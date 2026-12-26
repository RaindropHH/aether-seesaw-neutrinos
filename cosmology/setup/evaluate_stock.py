"""stock cobaya+classy evaluation at the fitlib best fit: independent check of fitlib. Also writes a runnable cobaya yaml."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import json,yaml,sys,os
F=CROOT; from cobaya.model import get_model
r=json.load(open(F+'/setup/baseline_cmb.json'))['CMB+desi:m06']; b={k:v for k,v in r['fixed'].items() if k not in('output','lensing')}
par={**r['params'],**r['nuis']}; par['100*theta_s']=par.pop('100*theta_s')
info={'packages_path':F+'/packages','theory':{'classy':{'path':F+'/class_ref','extra_args':b,'stop_at_error':True}},
 'likelihood':{'planck_2018_lowl.TT':None,'planck_2018_lowl.EE':None,'planck_NPIPE_highl_CamSpec.TTTEEE':None,'act_dr6_lenslike.ACTDR6LensLike':{'variant':'actplanck_baseline','lens_only':False},'bao.desi_dr2.desi_bao_all':None},'params':{**par,'H0':{'derived':True},'sigma8':{'derived':True}}}
yaml.safe_dump(info,open(F+'/setup/example_evaluate.yaml','w'),sort_keys=False)
m=get_model(info); l=m.logposterior({}); 
for k,a in zip(m.likelihood,l.loglikes): print(k,'stock',round(-2*a,3))
print('fitlib',{k:round(v,3) for k,v in r['chi2'].items()})
