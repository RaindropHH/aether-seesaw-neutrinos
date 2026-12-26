"""own check of the S8 findings: S8 with the density that sources lensing (omega_cb/h^2 for massless/relic models, CLASS Omega_m for .06 eV), published 1D S8 likelihoods averaged over the fit_posteriors chains.
Prints -2 dlnZ differences, tensions and lnB. All chains equally weighted samples (checked: keys)."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import numpy as np,json,os
C=CROOT+'/fit_posteriors/chains/'
WL={'KiDS-Legacy':(.815,.016,.021),'DES Y6 shear NLA':(.798,.014,.015),'DES Y6 shear TATT':(.783,.019,.015),'DES Y6 3x2pt':(.789,.012,.012),'HSC Y3+DESI':(.804,.019,.018)}
z=np.load(C+'CMB+desi__B__c2free.npz'); print(z.files,z['X'].shape,z['der'].shape,z['X'][:2],z['der'][:2])
R=json.load(open(CROOT+'/fit_posteriors/results.json'))['lnB_vs_massless_c2_0']; O={}
for D in ('CMB+desi','P-ACT-L+desi','CMB'):
    o={}
    for m in ('m06__c2=0','massless__c2=0','m06__c2free','massless__c2free','B__c2crit','B__c2free'):
        f=C+D+'__'+m+'.npz'
        if not os.path.exists(f): continue
        z=np.load(f); X,d=z['X'],z['der']; h2=(d[:,0]/100)**2; om=d[:,1] if 'm06' in m else (X[:,1]+X[:,2])/h2
        # .06 eV + c2: CLASS Omega_m divides by the critical density with G_cosmo; use omega_m/h^2 with omega_nu=.06/93.14
        if m=='m06__c2free': om=(X[:,1]+X[:,2]+.06/93.14)/h2
        S=d[:,3]*np.sqrt(om/.3); So=d[:,3]*np.sqrt(d[:,1]/.3); e={'S8':[float(S.mean()),float(S.std())],'S8_with_CLASS_Omega_m':[float(So.mean()),float(So.std())],'Omega_m_used':float(om.mean())}
        for w,(c,u,l) in WL.items():
            q=np.exp(-.5*((S-c)/np.where(S>c,u,l))**2); e[w]={'tension_sigma':float((S.mean()-c)/np.hypot(u,S.std())),'dlnZ':float(np.log(q.mean())),'neff':float(q.sum()**2/(q*q).sum())}
        o[m]=e; print(D,m,'S8 %.4f+-%.4f  CLASS Om: %.4f'%(*e['S8'],e['S8_with_CLASS_Omega_m'][0]),{w:(round(e[w]['tension_sigma'],2),round(e[w]['dlnZ'],2)) for w in WL})
    for b in ('B__c2crit','B__c2free'):
        for r in ('m06__c2=0','massless__c2=0','massless__c2free','m06__c2free'):
            if b in o and r in o: print('  -2dlnZ',D,b,'-',r,{w:round(-2*(o[b][w]['dlnZ']-o[r][w]['dlnZ']),2) for w in WL})
    if D in R:
        n={'m06__c2=0':'m06 (c2=0)','massless__c2free':'massless+c2 flat[0,0.013]','m06__c2free':'m06+c2 flat[0,0.013]','B__c2crit':'B with c2 pinned to crit (no free parameter)','B__c2free':'B flat[0,0.013], c2<crit excluded'}
        for m,k in n.items():
            if k in R[D] and m in o: o[m]['lnB_vs_massless']={'none':R[D][k],**{w:R[D][k]+o[m][w]['dlnZ']-o['massless__c2=0'][w]['dlnZ'] for w in WL}}; print('  lnB vs massless',D,m,{a:round(b,2) for a,b in o[m]['lnB_vs_massless'].items()})
    O[D]=o
json.dump(O,open(CROOT+'/final/s8check.json','w'),indent=1)
