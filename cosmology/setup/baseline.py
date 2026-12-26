"""LCDM baselines with unmodified CLASS. usage: baseline.py <nproc> <threads> <out.json> <job> ... ; job = combo[+extra]:nu[:prec]"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys; sys.path.insert(0,CROOT+'/setup')
from fitlib import *
if __name__=='__main__':
    np_,th,out=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]; pl=pool(np_,th); res=json.load(open(out)) if os.path.exists(out) else {}; cache={}
    for job in sys.argv[4:]:
        c,nu,*pr=job.split(':'); pr=pr[0] if pr else 'fit'; a=c.split('+'); keys=COMBO.get(a[0],[a[0]])+a[1:]
        if tuple(keys) not in cache: cache[tuple(keys)]=Likes(keys)
        L=cache[tuple(keys)]; fx={**BASE,**NU[nu],**PREC[pr]}
        if 'actlite' in keys: fx['l_max_scalars']=9100
        print('==',job,flush=True); r=minimise(L,pl,fx); res[job]=r; json.dump(res,open(out,'w'),indent=1)
        print({k:round(v,6) for k,v in r['params'].items()},{k:round(v,4) for k,v in r['derived'].items()}); print('  chi2',{k:round(v,3) for k,v in r['chi2'].items()},'like',round(r['chi2_like_total'],3),'prior',round(r['chi2_prior'],3),'total(smooth lowE)',round(r['chi2_total_smooth_lowE'],3),flush=True)
