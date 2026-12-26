"""Proper S8 test: posterior-average of each published 1D S8 likelihood over the fit_posteriors chains -> change of ln evidence, and of profile chi2 (min over chain of chi2_chain+S8)."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import json,numpy as np,os
F=CROOT+'/fit_posteriors/chains/'
WL={'KiDS-Leg':(.815,.016,.021),'DESY6 NLA':(.798,.014,.015),'DESY6 TATT':(.783,.019,.015),'DESY6 3x2':(.789,.012,.012),'HSC+DESI':(.804,.019,.018),'DESY3 3x2':(.776,.017,.017)}
O={}
for d in('CMB+desi','P-ACT-L+desi','CMB','P18+pr3lens','camspec'):
    for m,c in(('m06','c2=0'),('massless','c2=0'),('massless','c2free'),('B','c2crit'),('B','c2free')):
        f=F+f'{d}__{m}__{c}.npz'
        if not os.path.exists(f): continue
        z=np.load(f); X=z['X']; s8=z['der'][:,3]; Om=z['der'][:,1]; ocb=(X[:,1]+X[:,2])/(z['der'][:,0]/100)**2; r={}
        for nm,om in(('Om CLASS',Om),('omega_cb/h2',ocb)):
            S=s8*np.sqrt(om/.3); r[nm]={'S8':(round(float(S.mean()),4),round(float(S.std()),4)),**{w:float(np.log(np.mean(np.exp(-.5*((S-a)/np.where(S>a,u,l))**2)))) for w,(a,u,l) in WL.items()}}
        O[d,m,c]=r
    k=[q for q in O if q[0]==d]
    for q in k: print(q,'S8 CLASS-Om',O[q]['Om CLASS']['S8'],'cb/h2',O[q]['omega_cb/h2']['S8'])
    for B in(('B','c2crit'),('B','c2free')):
        if (d,)+B not in O: continue
        for ref in(('m06','c2=0'),('massless','c2=0'),('massless','c2free')):
            if (d,)+ref in O: print('  ',B[1],'minus',ref,'-2 dlnZ:',{w:round(-2*(O[(d,)+B]['omega_cb/h2'][w]-O[(d,)+ref]['omega_cb/h2'][w]),2) for w in WL})
json.dump({'|'.join(k):v for k,v in O.items()},open(CROOT+'/referee_numbers/out_s8.json','w'),indent=1)
