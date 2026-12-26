"""test helpers: run(list of (dir,par,extra)) in parallel subprocesses, 14 threads in total"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import subprocess,json,os,tempfile,numpy as np
from concurrent.futures import ThreadPoolExecutor
F=CROOT; H=F+'/class_tests'; REF,AE=F+'/class_ref',F+'/class_aether'
TMP=__import__('tempfile').gettempdir()
def one(a,th):
    d,par,ex=(list(a)+[{}])[:3]; w=tempfile.mkdtemp(dir=TMP); json.dump({'par':par,**ex},open(w+'/i.json','w'))
    r=subprocess.run([__import__('sys').executable,H+'/run1.py',d,w+'/i.json',w+'/o.npz'],env={**os.environ,'OMP_NUM_THREADS':str(th)},capture_output=True,text=True)
    if not os.path.exists(w+'/o.npz'): return {'error':r.stderr[-1500:]+r.stdout[-500:]}
    z=np.load(w+'/o.npz',allow_pickle=True); return {k:(z[k] if z[k].ndim else z[k].item()) for k in z.files}
def run(L,ncore=14,par=None):
    n=par or min(len(L),7); th=max(1,ncore//n)
    with ThreadPoolExecutor(n) as p: return list(p.map(lambda a:one(a,th),L))
COS={'h':.6736,'omega_b':.02237,'omega_cdm':.12,'A_s':2.1e-9,'n_s':.9649,'tau_reio':.0544}
B={'ae_mu0sq':.1}; A={'ae_mu0sq':0.}
