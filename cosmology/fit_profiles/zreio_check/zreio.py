"""where does CLASS silently return z_reio=0? thermodynamics-only runs. arg: aether|ref"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # folder cosmology/
import os,sys; os.environ['OMP_NUM_THREADS']='2'
import pickle,numpy as np; F=CROOT; w=sys.argv[1]
import glob; sys.path.insert(0,glob.glob(F+'/class_'+w+'/build/lib.*')[0]); import classy; print(classy.__file__)
lg=pickle.load(open('logs/glitch3.pkl','rb'))[0]; P=lg[1][0]; bad=dict(P[7]); cen=dict(P[0])
def z(p,**k):
    c=classy.Class(); q={a:b for a,b in p.items() if a not in('output','lensing','non_linear','hmcode_version','P_k_max_1/Mpc','l_max_scalars')}; q.update(k); c.set({a:b for a,b in q.items() if b is not None})
    try: c.compute(level=['thermodynamics']) ; r=c.get_current_derived_parameters(['z_reio','tau_reio','YHe']); o=(r['z_reio'],r['tau_reio'],r['YHe'])
    except Exception as e: o=('ERR',str(e)[-200:])
    c.struct_cleanup(); c.empty(); return o
if w=='ref':
    bad.pop('ae_c2'); cen.pop('ae_c2')
print('bad',z(bad)); print('centre',z(cen))
if w=='aether':
    for e in (1e-12,1e-10,1e-9,1e-8,1e-7,1e-6,1e-5,1e-4,1e-3): print('c2*(1+%g)'%e,z(bad,ae_c2=bad['ae_c2']*(1+e)),'| tau',z(bad,tau_reio=bad['tau_reio']*(1+e)))
rng=np.random.default_rng(1); n=0; N=1500; S={'100*theta_s':3e-4,'omega_b':1.5e-4,'omega_cdm':1.2e-3,'tau_reio':.007}; B=[]
for i in range(N):
    p={**cen,**{k:cen[k]+S[k]*rng.normal() for k in S}}
    r=z(p)
    if r[0]=='ERR' or r[0]<1 or abs(r[1]/p['tau_reio']-1)>1e-3: n+=1; B.append((p['tau_reio'],r))
print('random points: failures',n,'of',N,B[:12])
