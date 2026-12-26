"""precision consistency: the same physics (massless standard neutrinos) through the relic (ncdm) branch used for B and the ur branch used for the GR/c2 fits. fixed parameters, chi2 difference."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,json; sys.path[:0]=[CROOT+'/setup',CROOT+'/validation']
from fitlib import *
from aefit import convert
r=json.load(open(F+'/fit_profiles/results/CMB+desi__hm15__massless__.json')); b=json.load(open(F+'/fit_profiles/results/CMB+desi__hm15__B__x=0.0001.json'))
L=Likes(COMBO['CMB']+['desi']); AE=F+'/class_aether'; base={**BASE,**PREC['fit']}; hi={**base,'l_max_ncdm':50,'tol_ncdm_synchronous':1e-6,'tol_ncdm':1e-6,'ncdm_fluid_trigger_tau_over_tau_k':200.}
def go(n,p,q):
    t=theory(p,AE); L.set_theories([t]); c=L.chi2s(q,t); s=sum(c.values())+L.prior(q); print('%-46s %.4f zre %.2f'%(n,s,t['der'][5]),{k:round(v,3) for k,v in c.items()},flush=True); return s
for tag,rr in(('massless best fit',r),('B best fit point',b)):
    for c2 in(1e-8,2.5e-3):
        P={**rr['params'],'ae_c2':c2}
        go(tag+' ur c2=%g'%c2,{**base,**NU['massless'],**P},rr['nuis'])
        go(tag+' relic m\'=1e-9 c2=%g'%c2,{**base,'N_ncdm':1,'ae_mprime':'1e-9','ae_delta':1e-9,**P},rr['nuis'])
pb=convert({**b['fixed'],**b['params']}); go('B fit settings',pb,b['nuis'])
for k,v in(('l_max_ncdm',40),('ncdm_fluid_approximation',3)):
    go('B %s=%s'%(k,v),{**pb,k:v},b['nuis'])
