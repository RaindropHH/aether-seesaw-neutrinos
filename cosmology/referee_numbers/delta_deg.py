import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,json; sys.path[:0]=[CROOT+'/setup',CROOT+'/validation']
from fitlib import *
from aefit import convert
b=json.load(open(F+'/fit_profiles/results/CMB+desi__hm15__B__x=0.0001.json')); L=Likes(COMBO['CMB']+['desi'])
for de,mu in((.01,.1),(.02,.1025/2-.0025),(.005,.1025*2-.0025),(.001,.1025*10-.0025)):
    p=convert({**b['fixed'],**b['params'],'ae_delta':de,'ae_mu0sq':mu}); t=theory(p,F+'/class_aether'); L.set_theories([t]); c=L.chi2s(b['nuis'],t); print('delta %g mu0sq %.4f c2crit %.4e chi2(fixed params) %.3f'%(de,mu,p['ae_c2'],sum(c.values())+L.prior(b['nuis'])),flush=True)
