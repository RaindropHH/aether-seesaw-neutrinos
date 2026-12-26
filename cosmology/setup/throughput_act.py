import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys; sys.path.insert(0,CROOT+'/setup')
from fitlib import *; from throughput import one
if __name__=='__main__':
    x=json.load(open(F+'/setup/baseline_cmb.json'))['CMB:m06']['params']; a={**BASE,**NU['massless'],**PREC['fit'],**x,'l_max_scalars':9100}
    for np_,th in ((8,2),(4,4),(1,8)):
        pl=pool(np_,th); pl.map(one,[a]*np_,chunksize=1); t=time.time(); w=pl.map(one,[a]*2*np_,chunksize=1); t=time.time()-t; pl.close(); pl.join(); print('massless fit lmax=9100 procs',np_,'threads',th,'latency %.2f throughput %.2f/s'%(np.mean(w),2*np_/t),flush=True)
