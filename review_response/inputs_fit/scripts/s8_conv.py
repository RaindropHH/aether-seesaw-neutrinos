"""Effect of the S8 convention on Table 'penalty for B' (same chains and averaging as final/s8check.py). First block must reproduce the paper."""
import numpy as np
C=__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','..'))+'/cosmology/fit_posteriors/chains/'
W={'KiDS-Legacy mode+HPDI .815+16-21 (paper)':(.815,.016,.021),'KiDS-Legacy mean+-std .813+-.018':(.813,.018,.018),'HSC+DESI mode .804+19-18 (paper)':(.804,.019,.018),
   'DES Y6 NLA, free mnu .798+14-15 (paper)':(.798,.014,.015),'DES Y6 NLA, mnu=.06 .803+-.014':(.803,.014,.014),'DES Y6 TATT, free mnu .783+19-15':(.783,.019,.015),'DES Y6 TATT, mnu=.06 .789+20-14':(.789,.020,.014),
   'DES Y6 3x2pt, free mnu .789+-.012 (paper)':(.789,.012,.012),'DES Y6 3x2pt shifted +.005 (ILLUSTRATION)':(.794,.012,.012)}
for D,lnB in (('CMB+desi',1.80),('P-ACT-L+desi',None),('CMB',None)):
    S={}
    for m in ('m06__c2=0','massless__c2=0','massless__c2free','B__c2crit'):
        z=np.load(C+D+'__'+m+'.npz'); X,d=z['X'],z['der']; h2=(d[:,0]/100)**2; om=d[:,1] if 'm06' in m else (X[:,1]+X[:,2])/h2; S[m]=d[:,3]*np.sqrt(om/.3)
    print(D,{m:'%.4f+-%.4f'%(s.mean(),s.std()) for m,s in S.items()})
    for w,(c,u,l) in W.items():
        Z={m:np.log(np.exp(-.5*((s-c)/np.where(s>c,u,l))**2).mean()) for m,s in S.items()}; b=Z['B__c2crit']
        print('  %-44s B-.06 %+.1f  B-massless %+.1f  B-(massless+c2) %+.1f'%(w,*[-2*(b-Z[m]) for m in ('m06__c2=0','massless__c2=0','massless__c2free')]),'' if lnB is None else ' lnB(B/massless) %+.2f'%(lnB+b-Z['massless__c2=0']))
