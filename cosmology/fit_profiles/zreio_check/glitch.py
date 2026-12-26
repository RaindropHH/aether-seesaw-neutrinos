import os; os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
from run import *; from fitlib import *; from proflib import theory
if __name__=='__main__':
    install(); r=json.load(open(sys.argv[1])); L=Likes(r['job']['keys']); p={**r['fixed'],**r['params']}; q=r['nuis']
    pl=pool(2,1); j=[p]*3
    for f in (1e-9,1e-7,1e-6,1e-5,1e-4,-1e-9,-1e-6,-1e-5,-1e-4): j.append({**p,'ln10^{10}A_s':p['ln10^{10}A_s'],'ae_c2':p.get('ae_c2',0)*(1+f)} )
    T=pl.starmap(theory,[(x,AE) for x in j],chunksize=1); L.set_theories([T[0]])
    for i,t in enumerate(T): L.set_theories([t]); c=L.chi2s(q,t); print(i,round(sum(c.values())+L.prior(q),3),{k:round(v,3) for k,v in c.items()},[round(float(np.max(abs(t[k][2:4000]/T[-1][k][2:4000]-1))),6) for k in ('tt','ee','pp')],flush=True)
    import pickle; pickle.dump((j,T),open('logs/glitch.pkl','wb'))
