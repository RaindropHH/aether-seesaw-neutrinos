import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys; sys.path.insert(0,CROOT+'/setup')
import numpy as np,time
from fitlib import *
if __name__=='__main__':
    allk=['lowTT','lowEE','lowEEsroll2','camspec','pliklite','actlens','pr4lens','pr3lens','desi','pantheonplus','desy5','desdovekie','union3']
    t=time.time(); L=Likes(allk); print('load',time.time()-t,L.nuis); pl=pool(2,4)
    fx={**BASE,**NU['m06']}
    # DESI-paper best fit (CMB+DESI): match H0 instead of theta_MC
    base={**fx,'H0':68.18328506,'omega_b':0.02233570898,'omega_cdm':0.1176214859,'ln10^{10}A_s':3.059475643,'n_s':0.9692218438,'tau_reio':0.06386113492}
    a,b=pl.starmap(theory,[(base,),({**base,**PREC['high']},)])
    q=dict(A_planck=1.002266122,amp_143=17.04953096,amp_217=10.90027536,amp_143x217=7.795853487,n_143=1.058156587,n_217=1.633657478,n_143x217=1.858041332,calTE=.9971506062,calEE=.9981756452)
    pub=dict(lowTT=22.63262534,lowEE=398.8542679,camspec=10545.48236,actlens=20.46685118,desi=12.50123646)
    for nm,T in (('default prec',a),('high prec',b)):
        L.set_theories([T]); f=L.chi2s(q,T); e=L.chi2s(q,T,exact=True)
        print(nm,dict(zip(DER,np.round(T['der'],5))))
        for k in allk: print(f'  {k:12s} exact {e[k]:.4f} fast {f[k]:.4f} published {pub.get(k,np.nan):.4f}')
    rng=np.random.default_rng(1); L.set_theories([a]); m=0
    for _ in range(8):
        qq={k:np.clip(rng.normal(NUIS[k][0],2*NUIS[k][1]),NUIS[k][2],NUIS[k][3]) for k in L.nuis}; x=L.chi2s(qq,a)['camspec']; L.prov.t=a
        y=-2*L.o['camspec'].logp(**{k:qq[k] for k in LIKS['camspec'][2]},use_fg_residual_model=0,cal0=1,cal2=1,amp_100=0,n_100=1); m=max(m,abs(x-y))
    print('max |fast-exact| CamSpec over random nuisance',m); t=time.time(); [L.fc.chi2(qq) for _ in range(1000)]; print('fast camspec us',(time.time()-t)*1e3)
    for k in allk:
        d={n:q[n] for n in LIKS[k][2]}
        if k=='camspec': d.update(use_fg_residual_model=0,cal0=1,cal2=1,amp_100=0,n_100=1)
        L.prov.t=a;L.prov.p=q;t=time.time(); [L.o[k].logp(**d) for _ in range(5)]; print('ms per eval',k,round((time.time()-t)/5*1e3,2))
