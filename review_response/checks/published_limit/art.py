"""Numerical artefact of the public 2019 code with EARLY switch-on at the accuracy a CosmoMC chain uses (Calculator_CAMB.f90 lines 837-846: lmax=2508+150, k_eta_max=14000, AccuracyBoost=1).
chi2 (plik-lite, low-l, lensing) at fixed smooth parameters for (c2, c2/eta), against AccuracyBoost=2."""
import indep2 as I,numpy as np,sys,time
P=np.array([1.04110,.02247,.11815,3.047,.9695,.0555]); SL=np.array([.12,-.016,-.08,-3.3,-.27,-1.33])
def run(j):
    ton,c2,lr,acc=j; e=c2/10**lr; A=1.5*c2+e/2; p=np.r_[P+SL*A,1.]; t=time.time()
    try: o=I.camb(p,c2,e,ton,lmax=2658,kmax=14000*(1 if acc==1 else 2) if acc!=1.5 else 14000,acc=acc)
    except Exception as x: return j,None,time.time()-t
    q=I.LK.parts(o,1.); return j,{k:round(float(v),1) for k,v in q.items()},time.time()-t
J=[(float(sys.argv[1]),c,l,float(a)) for a in sys.argv[4].split(',') for l in map(float,sys.argv[3].split(',')) for c in map(float,sys.argv[2].split(','))]
for j,q,t in I.ThreadPool(I.NT).imap_unordered(run,J,chunksize=1): print('ton %.0e c2 %.1e log(c2/eta) %.1f acc %g'%j, 'FAIL' if q is None else 'chi2 %.1f plik %.1f lens %.1f'%(sum(q.values()),q['plik'],q['lens']),'%.0fs'%t,flush=True)
