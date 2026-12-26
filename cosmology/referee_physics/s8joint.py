"""S8 with Omega_cb for every model (what lensing sees), tension, and lnB after adding a Gaussian S8 by importance weighting of the posterior chains (thinned chains; X=[theta,wb,wc,lnA,ns,tau,c2])."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import numpy as np,json
C=CROOT+'/fit_posteriors/chains/'
WL={'KiDS-Legacy':(.815,.016,.021),'DES Y6 shear NLA':(.798,.014,.015),'DES Y6 shear TATT':(.783,.019,.015),'DES Y6 3x2pt':(.789,.012,.012),'HSC Y3+DESI nz':(.804,.019,.018)}
O={}
for D in ('CMB+desi','P-ACT-L+desi'):
    res={}
    for m in ('m06__c2=0','massless__c2=0','massless__c2free','B__c2crit','B__c2free'):
        z=np.load(C+D+'__'+m+'.npz'); X,d=z['X'],z['der']; h=d[:,0]/100; Om=d[:,1]; Ocb=(X[:,1]+X[:,2])/h**2; Ouse=Om if m.startswith('m06') else Ocb
        Sr=d[:,3]*np.sqrt(Om/.3); S=d[:,3]*np.sqrt(Ouse/.3); r=dict(S8_reported_def=(Sr.mean(),Sr.std()),S8=(S.mean(),S.std())); lnZ=json.load(open(C+D+'__'+m+'.json'))['lnZ_unnorm']
        for w,(c,u,l) in WL.items():
            chi=((S-c)/np.where(S>c,u,l))**2; r[w]=dict(sigma=float((S.mean()-c)/np.hypot(u,S.std())),dlnZ=float(np.log(np.exp(-chi/2).mean())),neff=float(np.exp(-chi/2).sum()**2/np.exp(-chi).sum()),
              c2mean=float((np.exp(-chi/2)*X[:,6]).sum()/np.exp(-chi/2).sum()))
        res[m]=r; r['lnZ']=lnZ; print(D,m,'S8(report def) %.4f+-%.4f  S8(cb) %.4f+-%.4f'%(*r['S8_reported_def'],*r['S8']),{w:(round(r[w]['sigma'],2),round(r[w]['dlnZ'],2),int(r[w]['neff'])) for w in WL})
    z0=res['massless__c2=0']; 
    pr={'B__c2crit':0,'massless__c2free':-np.log(.013),'B__c2free':-np.log(.013),'m06__c2=0':0}
    for m in pr:
        base=res[m]['lnZ']-z0['lnZ']+pr[m]; print('  lnB vs massless',D,m,'no WL %+.2f'%base,{w:round(base+res[m][w]['dlnZ']-z0[w]['dlnZ'],2) for w in WL})
    a='B__c2free';b='massless__c2free'; print('  lnB B vs massless+c2 (flat[0,.013]):  no WL %+.2f'%(res[a]['lnZ']-res[b]['lnZ']),{w:round(res[a]['lnZ']-res[b]['lnZ']+res[a][w]['dlnZ']-res[b][w]['dlnZ'],2) for w in WL})
    a='B__c2crit';b='m06__c2=0'; print('  lnB B(c2 pinned) vs .06:  no WL %+.2f'%(res[a]['lnZ']-res[b]['lnZ']),{w:round(res[a]['lnZ']-res[b]['lnZ']+res[a][w]['dlnZ']-res[b][w]['dlnZ'],2) for w in WL})
    O[D]=res
json.dump(O,open('s8joint.json','w'),indent=1,default=float)
