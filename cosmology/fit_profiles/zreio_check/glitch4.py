import os; os.environ.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2')
from run import *; from fitlib import *; import pickle
lg,n=pickle.load(open('logs/glitch3.pkl','rb')); nm=list(n['params']); q=n['nuis']
L=Likes(['lowTT','lowEE','camspec','pr4lens','desi'])
for it,(P,T) in enumerate(lg):
    print('call',it,len(P)); x0=np.array([P[0][k] for k in nm])
    for i,(p,t) in enumerate(zip(P,T)):
        L.set_theories([t]); c=L.chi2s(q,t); d=np.array([p[k] for k in nm])-x0; j=int(np.argmax(abs(d)/np.abs(x0)))
        a=t['tt'][1000]*np.exp(2*p['tau_reio']-p['ln10^{10}A_s']); print('%2d %-14s %+.2e'%(i,nm[j] if i else 'centre',d[j] if i else 0),'chi2 %.3f'%(sum(c.values())+L.prior(q)),'camspec %.3f'%c['camspec'],'zre %.3f'%t['der'][5],'TT1000*exp(2tau)/As %.4f'%a, 'EE(4) %.6f'%t['ee'][4])
    print('  params of centre',dict(zip(nm,x0)))
