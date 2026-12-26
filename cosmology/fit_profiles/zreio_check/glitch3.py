"""replay of the pr4lens c2-free fit with all stencil spectra stored"""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # folder cosmology/
import os; os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
from run import *; from fitlib import *; from proflib import theory
import pickle
class Rec:
    def __init__(s,pl): s.pl=pl; s.log=[]
    def starmap(s,f,a,chunksize=1): t=s.pl.starmap(f,a,chunksize=chunksize); s.log.append(([x[0] for x in a],t)); return t
if __name__=='__main__':
    install(); r=json.load(open('results/CMB+desi_pr4lens__hm15__c2__free.json')); j=r['job']; L=Likes(j['keys']); D=load_all(); q0=None
    for R1 in list(D.values())+list(json.load(open(aefit.sys.path[0] and CROOT+'/validation/fitpts.json')).values()):
        if all(abs(R1['params'][k]-r['start_used'][k])<1e-12 for k in P0): q0=R1['nuis']; print('q0 from',R1.get('job',{}).get('name','fitpts')); break
    pl=pool(3,1); rec=Rec(pl)
    n=fitlib.minimise(L,rec,j['fixed'],x0=r['start_used'],h={**H0,'ae_c2':5e-4},q0=q0,class_dir=AE,bounds={'tau_reio':(.012,None),'ae_c2':(0,None)},iters=7)
    print('saved',r['chi2_total_smooth_lowE'],r['params'],r['history']); print('replay',n['chi2_total_smooth_lowE'],n['params'],n['history'],n['nuis'])
    pickle.dump((rec.log,n),open('logs/glitch3.pkl','wb'))
