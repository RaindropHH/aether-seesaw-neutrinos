"""referee's own fits. usage refrun.py nproc threads regex"""
import os,sys; os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
from reflib import *; import re,json,time
from fitlib import BASE,PREC,NU,COMBO,P0,H0
C=COMBO['CMB']; D=C+['desi']; SR=['lowTT','lowEEsroll2','camspec','pr4lens','desi']; PA=COMBO['P-ACT-L']+['desi']
M=NU['massless']; B={'ae_mu0sq':.1,'N_ncdm':1}; AL={'A_L':(1.05,.03,(.5,2))}; C2={'ae_c2':(2.5e-3,5e-4,(0,None))}
mpB=float(aefit.mprime(.1).mean())
J={'CMB|massless+A_L':(C,M,AL),'CMB|m06+A_L':(C,NU['m06'],AL),
 'CMBsr+pr4+desi|massless':(SR,M,{}),'CMBsr+pr4+desi|B':(SR,{**B,'ae_x':1e-4},{}),'CMBsr+pr4+desi|c2':(SR,M,C2),'CMBsr+pr4+desi|m06':(SR,NU['m06'],{}),
 'CMB+desi|B vec':(D,{**B,'ae_x':.4112},{}),'P-ACT-L+desi|B vec':(PA,{**B,'ae_x':.4112},{}),
 'CMB+desi|mu.05 vec':(D,{**B,'ae_mu0sq':.05,'ae_x':.3699},{}),'CMB+desi|mu.15 vec':(D,{**B,'ae_mu0sq':.15,'ae_x':.4415},{}),'CMB+desi|mu.03 vec':(D,{**B,'ae_mu0sq':.03,'ae_x':.3465},{}),
 'CMB+desi|B same mprime delta=1e-3':(D,{**B,'ae_delta':1e-3,'ae_mu0sq':1.0225,'ae_x':1e-4},{}),
 'CMB+desi|mu.1 delta=.03':(D,{**B,'ae_delta':.03,'ae_x':1e-4},{}),
 'CMB+desi|mu.1 delta=1e-3':(D,{**B,'ae_delta':1e-3,'ae_x':1e-4},{}),
 'CMB+desi|B S thermalised':(D,{'N_ncdm':1,'ae_mprime':.9*mpB,'N_ur':.14,'ae_x':1e-4},{}),
 'P-ACT-L+desi|B S thermalised':(PA,{'N_ncdm':1,'ae_mprime':.9*mpB,'N_ur':.14,'ae_x':1e-4},{}),
 'CMB+desi|massless+Nur':(D,{},{'N_ur':(2.95,.12,(1.5,None))}),'CMB+desi|massless+Omega_k':(D,M,{'Omega_k':(1e-3,1e-3,(-.05,.05))}),
 'CMB+desi|m06+Omega_k':(D,NU['m06'],{'Omega_k':(2e-3,1e-3,(-.05,.05))}),
 'P-ACT-L+desi|m06+c2':(PA,NU['m06'],C2),'P-ACT-L+desi|m06+A_L':(PA,NU['m06'],AL),
 'P-ACT-L+desi|mu.01 xfree':(PA,{**B,'ae_mu0sq':.01},{'ae_x':(1.4,.5,(1e-4,None))}),'P-ACT-L+desi|mu.05 x=1e-4':(PA,{**B,'ae_mu0sq':.05,'ae_x':1e-4},{}),'P-ACT-L+desi|mu.07 x=1e-4':(PA,{**B,'ae_mu0sq':.07,'ae_x':1e-4},{}),
 'P-ACT-L+desi|c2 free':(PA,M,C2)}
fn=lambda n:HERE+'/results/'+re.sub(r'[^A-Za-z0-9.+=_-]','_',n)+'.json'
if __name__=='__main__':
    from fitlib import *; install(); np_,th,rx=int(sys.argv[1]),int(sys.argv[2]),re.compile(sys.argv[3]); pl=pool(np_,th); print('pid',os.getpid(),[p.pid for p in pl._pool],flush=True); cache={}
    src=lambda f:json.load(open(R+'/fit_profiles/results/'+f))
    OR=['vec','sr','delta','S therm','Nur','Omega','']
    for n,(keys,fx,free) in sorted(J.items(),key=lambda a:min(i for i,o in enumerate(OR) if o in a[0])):
        if not rx.search(n) or os.path.exists(fn(n)): continue
        try:
            k=tuple(keys)
            if k not in cache: cache.clear(); cache[k]=Likes(list(k))
            act='actlite' in k; fixed={**BASE,**PREC['fit'],**fx}
            if act: fixed['l_max_scalars']=9100
            if act and ('ae_mu0sq' in fx or 'ae_mprime' in fx): fixed.update({'l_max_ncdm':30,'ncdm_fluid_trigger_tau_over_tau_k':60.})
            s=src(('P-ACT-L+desi' if act else 'CMB+desi')+('__hm15__B__x=0.0001.json' if ('ae_x' in fx or 'ae_mu0sq' in fx) else '__hm15__m06__.json' if 'm_ncdm' in fx else '__hm15__massless__.json'))
            x0={**s['params'],**{a:v[0] for a,v in free.items()}}; q0=s['nuis'] if all(a in s['nuis'] for a in cache[k].nuis) else None
            print('==',n,flush=True)
            r=fitlib.minimise(cache[k],pl,fixed,x0=x0,h={**H0,**{a:v[1] for a,v in free.items()}},q0=q0,class_dir=AE,bounds={'tau_reio':(.012,None),**{a:v[2] for a,v in free.items()}},iters=6)
            p=aefit.convert({**r['fixed'],**r['params']}); r['c2']=float(p.get('ae_c2',0)); json.dump(r,open(fn(n),'w'),indent=1,default=float)
            print('   chi2 %.3f c2 %.3e'%(r['chi2_total_smooth_lowE'],r['c2']),{a:round(b,2) for a,b in r['chi2'].items()},{a:round(b,5) for a,b in r['params'].items()},'%.0fs'%r['seconds'],flush=True)
        except Exception as e: print('!! FAILED',n,repr(e)[:400],flush=True)
    pl.close(); pl.join()
