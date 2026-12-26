from vecmod import *; import time
from aefit import c2crit
for b,m in (('B',.1),('A',0.)):
    c=cosmo(b,.0025 if b=='B' else 3e-4); A,r=c2hom(c); cc,zz=c2crit(BF['wb'],BF['wc'],m,N_ncdm=1 if b=='B' else 3,full=True)
    f=lambda x:x/(1-1.5*0) 
    i,j=r.argmax(0); print(b,'homog (this module, at fixed g) %.4e z=%.0f ; aefit.c2crit %.4e z=%.0f ; relaxed bound W_inf %.4e z=%.1f'%(r[i,0],1/A[i]-1,cc,zz,r[j,1],1/A[j]-1), ' z range where W_inf bound > c2crit: ',[round(1/a-1,1) for a in (A[r[:,1]>cc].min(),A[r[:,1]>cc].max())])
c=cosmo('B',2.4706e-3)
for kw in (dict(),dict(eta=.12),dict(nmu=800),dict(metric=False),dict(c14=2e-7)):
    t=time.time(); print(kw,[tuple(round(v,4) if v<1e3 else float('%.4g'%v) for v in run(c,k,c1,**kw)[:2]) for k,c1 in ((.001,2e-7),(.01,2e-7),(.01,2.47e-3))],'%.1fs'%(time.time()-t),flush=True)
c=cosmo('B',2.4706e-3,nq=32); print('nq=32',[run(c,k,c1)[:2] for k,c1 in ((.001,2e-7),(.01,2e-7),(.01,2.47e-3))])
c=cosmo('B',3.6e-3); print('c2=3.6e-3',[run(c,k,c1)[:2] for k,c1 in ((.001,0),(.01,0),(.05,0))])
