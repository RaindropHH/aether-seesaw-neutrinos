import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys; sys.path.insert(0,CROOT+'/setup')
from fitlib import *
import camb
from scipy.optimize import minimize
r=json.load(open(F+'/setup/baseline_cmb.json'))['P-ACT:m06']; x=r['params']; L=Likes(COMBO['P-ACT'])
def prof(t,tag):
    L.set_theories([t]); f=lambda y:(lambda q:sum(L.chi2s(q,t).values())+L.prior(q))({'A_act':1+.003*y[0],'P_act':1+.005*y[1]})
    y=minimize(f,[0,0],method='Nelder-Mead',options=dict(xatol=1e-3,fatol=1e-4)).x; q={'A_act':1+.003*y[0],'P_act':1+.005*y[1]}; print(f'{tag:42s}',{k:round(float(v),3) for k,v in L.chi2s(q,t).items()},'tot',round(f(y),3),{k:round(v,4) for k,v in q.items()},flush=True)
b={**BASE,**NU['m06'],**PREC['fit'],**x,'l_max_scalars':9100}
cl=theory(b); prof(cl,'CLASS fit, hyrec, hmcode2015')
for tag,d in {'recfast':{'recombination':'RECFAST'},'hmcode2020':{'hmcode_version':'2020'},'halofit':{'non_linear':'halofit','hmcode_version':None},'linear':{'non_linear':'none','hmcode_version':None},'YHe camb .24534':{'YHe':.24534}}.items():
    e={k:v for k,v in {**b,**d}.items() if v is not None}; prof(theory(e),'CLASS '+tag)
def cam(tag,hm='mead2016',rec=None,lpa=8,lab=1.2,kpl=130,lm=9050):
    p=camb.set_params(H0=r['derived']['H0'],ombh2=x['omega_b'],omch2=x['omega_cdm'],mnu=.06,nnu=3.044,num_massive_neutrinos=1,tau=x['tau_reio'],As=1e-10*np.exp(x['ln10^{10}A_s']),ns=x['n_s'],halofit_version=hm, lAccuracyBoost=lab,min_l_logl_sampling=6000,DoLateRadTruncation=False,**({'recombination_model':rec} if rec else {}))
    p.set_for_lmax(lm,lens_potential_accuracy=lpa,lens_margin=2050) if 'lens_margin' in __import__('inspect').signature(p.set_for_lmax).parameters else p.set_for_lmax(lm+1900,lens_potential_accuracy=lpa)
    t0=time.time(); c=camb.get_results(p).get_cmb_power_spectra(p,CMB_unit='muK',lmax=9049); d={k:c['total'][:,j] for k,j in (('tt',0),('ee',1),('bb',2),('te',3))}; d['pp']=c['lens_potential'][:,0]; d['der']=cl['der']; prof(d,tag+' %.0fs'%(time.time()-t0)); return d
ca=cam('CAMB ACT settings (Recfast)')
for rec in ('HyRec','CosmoRec'):
    try: cam('CAMB ACT settings '+rec,rec=rec)
    except Exception as e: print(rec,'unavailable',repr(e)[:150])
for hm in ('mead2015','mead2020','takahashi'): cam('CAMB '+hm,hm=hm)
for l in (500,1000,2000,3000,4000,5000,6000,6500): print(l,'CLASS/CAMB-1 TT %+.5f EE %+.5f'%(cl['tt'][l]/ca['tt'][l]-1,cl['ee'][l]/ca['ee'][l]-1))
