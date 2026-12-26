import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys; sys.path[:0]=[CROOT+'/class_tests','.']; from cmpl import *; import aefit
b={k:v for k,v in COS.items()}
P=[({'ae_mu0sq':m,'N_ncdm':n,'ae_delta':d,'omega_cdm':c,'omega_b':w}) for m,n,d,c,w in ((.1,1,.01,.12,.02237),(.1,3,.01,.12,.02237),(0.,3,.01,.12,.02237),(.03,3,.01,.117,.0222),(.01,1,.01,.117,.0222),(.1,1,.02,.115,.0225),(1.,1,.01,.118,.0223),(.3,1,.01,.118,.0223))]
R=run([(AE,{**b,**p,'ae_c2':.05}) for p in P],24,8)
for p,r in zip(P,R): c,z=aefit.c2crit(p['omega_b'],p['omega_cdm'],p['ae_mu0sq'],p['ae_delta'],p['N_ncdm'],full=True); print(p,'CLASS',r.get('ae_c2_crit',r.get('error')),'helper rel. diff %.1e'%(c/float(r['ae_c2_crit'])-1) if 'ae_c2_crit' in r else '','z',round(z))
print('one mean species vs three, c2=1.02 crit(3):')
Q=[0.,.003,.01,.03,.1]; pp={**COS,**CL,**FIT}; J=[(AE,{**pp,'ae_mu0sq':m,'N_ncdm':n,'ae_c2':1.02*aefit.c2crit(.02237,.12,m,N_ncdm=3)}) for m in Q for n in (3,1)]
R=run(J,24,10)
for i,m in enumerate(Q): print(' mu0sq=%g'%m,dif(R[2*i+1],R[2*i]))
