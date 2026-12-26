import os; os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
from run import *; from fitlib import *; from proflib import theory
import pickle
if __name__=='__main__':
    install(); r=json.load(open('results/CMB+desi_pr4lens__hm15__c2__free.json')); L=Likes(r['job']['keys']); p={**r['fixed'],**r['params']}; q=r['nuis']; g=json.load(open('results/CMB+desi__hm15__c2__free.json'))['params']
    S=np.array([0,.02,.05,.1,.2,.3,.5,.7,1.]); J=[{**p,**{k:float((1-s)*r['params'][k]+s*g[k]) for k in g}} for s in S]
    for k in g: J.append({**p,k:g[k]})
    pl=pool(2,1); T=pl.starmap(theory,[(x,AE) for x in J],chunksize=1)
    for lab,t in zip(['line %g'%s for s in S]+['only '+k for k in g],T): L.set_theories([t]); c=L.chi2s(q,t); print('%-22s'%lab,round(sum(c.values())+L.prior(q),3),{k:round(float(v),3) for k,v in c.items()},'DER',t['der'].round(5)[[0,2,4,5]],flush=True)
    pickle.dump((J,T),open('logs/glitch2.pkl','wb')); a,b=T[0],T[1]
    for k in('tt','te','ee','pp'):
        for w in((2,30),(30,500),(500,1000),(1000,1500),(1500,2000),(2000,2500),(2500,4000)): 
            i=slice(*w); print(k,w,'line0/line.05-1 rms %.2e'%np.sqrt(np.mean((T[0][k][i]-T[2][k][i])**2)/np.mean(T[2][k][i]**2)),'| .05/.1 %.2e'%np.sqrt(np.mean((T[2][k][i]-T[3][k][i])**2)/np.mean(T[2][k][i]**2)))
