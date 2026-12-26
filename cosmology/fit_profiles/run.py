"""usage: run.py <nproc> <threads> <regex on job names> . Takes unclaimed jobs, writes results/<job>.json after every fit. Several copies may run at once."""
import os,sys; os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
from proflib import *; import re,json,time,socket,traceback
fn=lambda n:HERE+'/results/'+re.sub(r'[^A-Za-z0-9.+=_-]','_',n.replace('|','__'))+'.json'
def load_all():
    import glob; o={}
    for f in glob.glob(HERE+'/results/*.json'):
        try: r=json.load(open(f)); o[r['job']['name']]=r
        except Exception: pass
    return o
def c2of(r):
    p=aefit.convert({**r['fixed'],**r['params']}); return float(p.get('ae_c2',0.))
def start_point(j,done):
    """previous best fit closest in (data, model kind, c2)"""
    if j['start']: return {k:j['start'][k] for k in fitlib.P0},None
    g={**j['fixed'],**{k:v[0] for k,v in j['free'].items()},**fitlib.P0}; c=float(aefit.convert(g).get('ae_c2',0.)); best=None
    cand=[(r['job']['data'],r['job']['nl'],r['fixed'],r['params'],r['nuis'],c2of(r)) for r in done.values() if not r['job']['coord'].startswith('start')]
    for f in ('fitpts.json','fitpts_act.json'):
        for r in json.load(open(R+'/validation/'+f)).values(): cand.append(('P-ACT-L+desi' if 'act' in f else 'CMB+desi','hm15',r['fixed'],r['params'],r['nuis'],c2of(r)))
    act='actlite' in j['keys']
    for d,nl,fx,p,q,c2 in cand:
        s=(d!=j['data'])*1.+3*(('P-ACT' in d)!=act)+(nl!=j['nl'])*.3+abs(c2-c)/1e-3+.7*(('ae_mu0sq' in fx)!=('ae_mu0sq' in g))+.5*(('m_ncdm' in fx)!=('m_ncdm' in g))+(2*abs(fx['ae_mu0sq']**.5-g['ae_mu0sq']**.5) if 'ae_mu0sq' in fx and 'ae_mu0sq' in g else 0)
        if best is None or s<best[0]: best=(s,p,q)
    return {k:best[1][k] for k in fitlib.P0},best[2]
if __name__=='__main__':
    from jobs import J; from fitlib import *; install()
    np_,th,rx=int(sys.argv[1]),int(sys.argv[2]),re.compile(sys.argv[3]); pl=pool(np_,th); cache={}
    print('pid',os.getpid(),'workers',[p.pid for p in pl._pool],flush=True)
    for n,j in J.items():
        if not rx.search(n) or os.path.exists(fn(n)): continue
        lock=fn(n)+'.lock'
        try: os.close(os.open(lock,os.O_CREAT|os.O_EXCL))
        except FileExistsError: continue
        try:
            k=tuple(j['keys'])
            if k not in cache: cache.clear(); cache[k]=Likes(list(k))
            L=cache[k]; x0,q0=start_point(j,load_all()); q0=None if q0 is None or any(a not in q0 for a in L.nuis) else q0
            x0={**x0,**{a:v[0] for a,v in j['free'].items()}}; h={**H0,**{a:v[1] for a,v in j['free'].items()},**j['h']}
            print('==',n,flush=True)
            r=fitlib.minimise(L,pl,j['fixed'],x0=x0,h=h,q0=q0,class_dir=AE,bounds={'tau_reio':(.012,None),**{a:v[2] for a,v in j['free'].items()}},iters=7)
            r['job']=j; r['start_used']=x0; r['c2']=c2of(r); p={**r['fixed'],**r['params']}
            r['c2_crit']=float(aefit.c2crit(p['omega_b'],p['omega_cdm'],p['ae_mu0sq'],N_ncdm=p['N_ncdm'])) if 'ae_mu0sq' in p else 0.
            r['nfree']=len(x0); json.dump(r,open(fn(n)+'.tmp','w'),indent=1,default=float); os.replace(fn(n)+'.tmp',fn(n))
            print('   chi2 %.3f c2 %.3e'%(r['chi2_total_smooth_lowE'],r['c2']),{a:round(b,2) for a,b in r['chi2'].items()},{a:round(b,5) for a,b in r['params'].items()},'%.0fs'%r['seconds'],flush=True)
        except Exception as e: print('!! FAILED',n,repr(e)[:300],flush=True); open(HERE+'/logs/failed.txt','a').write(n+' '+repr(e)[:300]+'\n')
        finally: os.path.exists(lock) and os.remove(lock)
    pl.close(); pl.join()
