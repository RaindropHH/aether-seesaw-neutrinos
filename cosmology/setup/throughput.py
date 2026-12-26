import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys; sys.path.insert(0,CROOT+'/setup')
from fitlib import *
def one(a): t=time.time(); theory(a); return time.time()-t
if __name__=='__main__':
    x=json.load(open(F+'/setup/baseline_cmb.json'))['CMB:m06']['params']
    for nu,pr,lm in(('m06','fit',4000),('massless','fit',4000),('massless','fit',9100)):
        for np_,th in ((16,1),(8,2),(4,4),(2,8),(1,1),(1,2),(1,4),(1,8),(1,16)):
            if lm>5000 and (np_,th) not in((4,4),(2,8),(8,2)): continue
            pl=pool(np_,th); a={**BASE,**NU[nu],**PREC[pr],**x,'l_max_scalars':lm}; pl.map(one,[{**a,'output':'','lensing':'no','non_linear':'none'}]*0+[a]*np_,chunksize=1); n=2*np_; t=time.time(); w=pl.map(one,[a]*n,chunksize=1); t=time.time()-t; pl.close(); pl.join()
            print(f'{nu:9s} {pr:7s} lmax={lm} procs={np_:2d} threads={th:2d}  latency {np.mean(w):6.2f} s  throughput {n/t:.2f}/s',flush=True)
