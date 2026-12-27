"""Fits with a thermal S population (T_S from g*=106.75), using the unchanged fit code of cosmology_fit.  usage: thermalS_fits.py nproc threads regex
A has two S fields: Delta N = 2*(10.75/106.75)^(4/3) = .0939, shift reduced by 10% (m'->.9 m').  B: three, .141.
'c2free N=..' = ordinary massless neutrinos + c2 free + the extra radiation: the control model."""
import os,sys; os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
import numpy as np,json,re,inspect
R=__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..'))+'/cosmology'; HERE=R+'/../review_response/reheating'
for p in (R+'/setup',R+'/validation',HERE):
    if p not in sys.path: sys.path.insert(0,p)
import fitlib,aefit
from fitlib import BASE,PREC,NU,COMBO,H0,Likes,pool
_T0=fitlib.theory; AE=R+'/class_aether'
def theory(par,class_dir=AE):
    p=aefit.convert(par); t=_T0(p,class_dir)
    for e in (1e-9,1e-8,1e-7):
        if t is None or t['der'][5]>.5: break
        t=_T0({**p,'omega_b':p['omega_b']*(1+e)},class_dir)
    else: t=None
    return t
fitlib.theory=theory; os.environ['PYTHONPATH']=':'.join((R+'/setup',R+'/validation',HERE))
_s=inspect.getsource(fitlib.minimise); _n=_s.replace('if it and c0-cn<tol: break','if (it and c0-cn<tol) or abs(dx).max()<.6: break'); assert _n!=_s
_n=_n.replace('(theory,','(_TH,'); fitlib.__dict__['_TH']=theory
exec(compile(_n,'minimise_es','exec'),fitlib.__dict__)
r=10.75/106.75; dN=r**(4/3); D={'CMB+desi':COMBO['CMB']+['desi'],'P-ACT-L+desi':COMBO['P-ACT-L']+['desi']}
mA=.9*aefit.mprime(0.); C2={'ae_c2':(2.4e-3,5e-4,(0,None))}
M={'c2free N=.094':({'N_ur':3.044+2*dN},C2,'massless__'),'A thermal bound':({'N_ncdm':3,'ae_mprime':'%.8g,%.8g,%.8g'%tuple(mA),'N_ur':2*dN,'ae_x':1e-4},{},'A__x=0.0001'),
   'c2free N=.141':({'N_ur':3.044+3*dN},C2,'massless__')}
if __name__=='__main__':
    n_,th,rx=int(sys.argv[1]),int(sys.argv[2]),re.compile(sys.argv[3]); pl=pool(n_,th); print('pid',os.getpid(),[p.pid for p in pl._pool],flush=True); cache={}
    for m,(fx,free,src) in M.items():
        for d,keys in D.items():
            n=d+'|'+m; f=HERE+'/fits/'+n.replace('|','__').replace(' ','_')+'.json'
            if not rx.search(n) or os.path.exists(f): continue
            k=tuple(keys)
            if k not in cache: cache[k]=Likes(list(k))
            act='actlite' in k; fixed={**BASE,**PREC['fit'],**fx}
            if act: fixed['l_max_scalars']=9100
            if act and 'ae_mprime' in fx: fixed.update({'l_max_ncdm':30,'ncdm_fluid_trigger_tau_over_tau_k':60.})
            s=json.load(open(R+'/fit_profiles/results/%s__hm15__%s.json'%(d,src))); x0={**s['params'],**{a:v[0] for a,v in free.items()}}; x0['omega_cdm']+=.0015 if '141' in m else .001
            print('==',n,flush=True)
            r_=fitlib.minimise(cache[k],pl,fixed,x0=x0,h={**H0,**{a:v[1] for a,v in free.items()}},q0=s['nuis'],class_dir=AE,bounds={'tau_reio':(.012,None),**{a:v[2] for a,v in free.items()}},iters=6)
            p=aefit.convert({**r_['fixed'],**r_['params']}); r_['c2']=float(p.get('ae_c2',0)); json.dump(r_,open(f,'w'),indent=1,default=float)
            print('   chi2 %.3f c2 %.3e'%(r_['chi2_total_smooth_lowE'],r_['c2']),{a:round(b,2) for a,b in r_['chi2'].items()},{a:round(b,5) for a,b in r_['params'].items()},'%.0fs'%r_['seconds'],flush=True)
    pl.close(); pl.join()
