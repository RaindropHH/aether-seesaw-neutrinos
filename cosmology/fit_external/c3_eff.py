"""(1) S8 as a GR analysis would infer it if lensing measures sigma8 at z=.4 (or .25,.6) and extrapolates with flat LCDM growth of the same Omega_m; (2) spread of S8 in the CMB+DESI posterior (setup/mcmc_CMB_desi_m06.npz);
(3) Delta chi2 with that spread added in quadrature (approximates re-fitting CMB+DESI+WL)."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,json; F=CROOT; V=F+'/validation'; sys.path[:0]=[V,F+'/setup',*__import__('glob').glob(F+'/class_aether/build/lib.*')]
import numpy as np, aefit, classy, warnings; warnings.simplefilter('ignore'); from scipy.integrate import quad
exec(open('c1_growth.py').read().split("kk=np.geom")[0].split("print(list")[0]); 
X=json.load(open(V+'/fitpts_x.json')); PTS={'LCDM .06 eV':Q['GR 0.06'],'massless':Q['GR massless'],'massless+c2':Q['c2=2.5e-3, massless'],'B x=1e-4':X['0.0001'],'B x=.25':X['0.25'],'B x=1':X['1.0']}
def D(a,Om): E=lambda a:np.sqrt(Om/a**3+1-Om); return E(a)*quad(lambda x:1/(x*E(x))**3,1e-8,a)[0]
R=json.load(open('out/c1_growth.json')); E={}
for n,r in PTS.items():
    p=aefit.convert({**r['fixed'],**r['params']}); p.update({'output':'mPk','P_k_max_1/Mpc':5.,'z_max_pk':2.}); [p.pop(k,None) for k in ('non_linear','hmcode_version','lensing','l_max_scalars')]
    c=classy.Class(); c.set(p); c.compute(); h=c.h(); Om=R[n]['Om']; E[n]={z:c.sigma(8/h,z)/(D(1/(1+z),Om)/D(1,Om))*np.sqrt(Om/.3) for z in (0.,.25,.4,.6,1.)}; print('%-12s S8 at z=0 %.4f; S8 inferred from z=.25,.4,.6,1: '%(n,R[n]['S8']),' '.join('%.4f'%E[n][z] for z in (.25,.4,.6,1.))); c.struct_cleanup(); c.empty()
z=np.load(F+'/setup/mcmc_CMB_desi_m06.npz',allow_pickle=True); print({k:np.shape(z[k]) for k in z.files}); json.dump(E,open('out/c3_eff.json','w'))
