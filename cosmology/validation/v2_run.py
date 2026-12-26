"""CLASS (class_aether) at the parameter sets of independent_solver; saves class_runs.pkl"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,pickle; sys.path.insert(0,CROOT+'/class_tests')
from cmpl import *
S0=np.load(F+'/independent_solver/out/model_GR.npz'); KT=S0['k']
p={**COS,**FIT,'YHe':.2454,'output':'tCl,pCl,lCl,mPk','l_max_scalars':2600,'P_k_max_1/Mpc':1.2,'z_max_pk':110,'k_output_values':','.join('%g'%k for k in KT if k<1)}
M={'GR':{'N_ur':3.044}}
for c in (3e-4,1e-3,2.41e-3,2.6e-3,3e-3,5e-3,1e-2): M['c2only_%g'%c]={'N_ur':3.044,'ae_c2':c}
for c in (2.6e-3,3e-3,5e-3): M['B_%g'%c]={**B,'ae_c2':c}
for c in (3e-4,1e-3): M['A_%g'%c]={**A,'ae_c2':c}
b=np.load(F+'/independent_solver/out/model_Bcrit_x1.01.npz')
M['_crit']={**B,'ae_c2':1e-2}
R=run([(AE,{**{a:c for a,c in p.items() if a in COS or a=='YHe'},**M['_crit']})],4,1)[0]; print(R.get('error','')); cr=float(R['ae_c2_crit']); print('c2_crit',cr,R['ae_z_crit']); del M['_crit']
for x in (1.0001,1.01): M['Bcrit_x%g'%x]={**B,'ae_c2':cr*x}
P={n:{**p,**v} for n,v in M.items()}
R=dict(zip(P,run([(AE,v,{'zpk':[0,1,10,100]}) for v in P.values()],24,8)))
for n,r in R.items(): print(n,r.get('error','ok %.0fs'%r['time'])[-200:])
pickle.dump(R,open('class_runs.pkl','wb'))
