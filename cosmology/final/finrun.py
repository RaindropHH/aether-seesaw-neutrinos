"""finrun.py nproc threads regex : fits every unfinished job; result written after each fit"""
import os,sys; os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
from finlib import *
def c2of(r): return float(aefit.convert({**r['fixed'],**r['params']}).get('ae_c2',0.))
if __name__=='__main__':
    from fitlib import *; install(); np_,th,rx=int(sys.argv[1]),int(sys.argv[2]),re.compile(sys.argv[3]); pl=pool(np_,th); cache={}
    print('pid',os.getpid(),[p.pid for p in pl._pool],flush=True); jobs=[n for n in (J2 if len(sys.argv)>4 else J) if rx.search(n)]; print(len(jobs),'jobs',flush=True)
    for n in jobs:
        if os.path.exists(fn(n)): continue
        try:
            d,m=n.split('|'); keys=tuple(D[d]); fx,free=MOD[m]
            if keys not in cache: cache.clear(); cache[keys]=Likes(list(keys))
            L=cache[keys]; act='actlite' in keys; fixed={**BASE,**PREC['fit'],**fx}
            if act: fixed['l_max_scalars']=9100
            if act and 'ae_mu0sq' in fx: fixed.update({'l_max_ncdm':30,'ncdm_fluid_trigger_tau_over_tau_k':60.})
            m_=m; kin='m06' if 'm06' in m else 'massless' if 'massless' in m else 'c2' if m[:2]=='c2' else 'A free' if m[0]=='A' else 'B'
            s=None
            for dd in (d,'cam-sr2-pr4+desi' if 'sr2-pr4' in d and not act else P if act else C):
                for mm in (kin,'B','massless'):
                    s=s or get(dd+'|'+mm)
            x0={**(S2 if 'start2' in m else {k:s['params'][k] for k in P0}),**{a:v[0] for a,v in free.items()}}; q0=s['nuis'] if all(a in s['nuis'] for a in L.nuis) else None
            print('==',n,time.strftime('%H:%M'),flush=True)
            r=fitlib.minimise(L,pl,fixed,x0=x0,h={**H0,**{a:v[1] for a,v in free.items()}},q0=q0,class_dir=AE,bounds={'tau_reio':(.012,None),**{a:v[2] for a,v in free.items()}},iters=7)
            r['name']=n; r['c2']=c2of(r); r['keys']=keys; json.dump(r,open(fn(n)+'.tmp','w'),indent=1,default=float); os.replace(fn(n)+'.tmp',fn(n))
            print('   chi2 %.3f c2 %.3e'%(r['chi2_total_smooth_lowE'],r['c2']),{a:round(b,2) for a,b in r['chi2'].items()},{a:round(b,5) for a,b in r['params'].items()},'%.0fs'%r['seconds'],flush=True)
        except Exception as e: print('!! FAILED',n,repr(e)[:400],flush=True)
    pl.close(); pl.join(); print('DONE',flush=True)
