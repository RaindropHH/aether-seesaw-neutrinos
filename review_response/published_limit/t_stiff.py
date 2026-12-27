"""run time / failure of the public code as a function of eta and lambda-1"""
from oldcamb import *
from concurrent.futures import ThreadPoolExecutor as TP
g=run(eft=False,H0=67.8,ombh2=.0224,omch2=.12,tau=.054,ns=.965)
G=[(c,e,t) for t in (1e-2,1e-8) for c in (1e-12,1e-8,1e-5,1e-3,4e-3) for e in (1e-2,1e-3,1e-4,1e-6,1e-8,1e-10,1e-12)]
f=lambda j:run(th=1,timeout=60,lam=j[0],eta=j[1],ton=j[2],H0=67.8,ombh2=.0224,omch2=.12,tau=.054,ns=.965)
for j,a in zip(G,TP(15).map(f,G)): print('ton %g lam-1 %g eta %g'%(j[2],j[0],j[1]),'%.1fs'%a['t'],a.get('err',''),(np.round([100*(a[k][l]/g[k][l]-1) for k,l in (('tt',5),('tt',30),('tt',220),('tt',1000),('pp',50),('pp',400))],2),a['s8']) if 'tt' in a else a.get('out','')[-300:],flush=True)
