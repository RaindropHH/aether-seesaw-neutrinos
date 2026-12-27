"""numerical high-l artefact of the public code at CosmoMC accuracy (lmax 2700, k_eta_max 14000, AccuracyBoost 1): total plik-lite+lowl+lens chi2 against rho=c2/eta at fixed c2; LCDM parameters kept fixed.
usage: t_art.py <late|early> <acc> <c2 list> -- <log rho list>"""
from pubfit import *; from emdesign import *; from multiprocessing.pool import ThreadPool
w=sys.argv[1]; acc=float(sys.argv[2]); i=sys.argv.index('--'); C=list(map(float,sys.argv[3:i])); R=list(map(float,sys.argv[i+1:])); keys=['lowTT','lowEE','pliklite','pr3lens']; L=Likes(keys)
def r(j): c2,lr=j; e=c2/10**lr; k=dict(run(th=1,H0=H0of(*x0[:3],c2,e),ombh2=x0[1],omch2=x0[2],As=np.exp(x0[3])*1e-10,ns=x0[4],tau=x0[5],lam=c2,eta=e,ton=TON[w],nl=2,kmax=14000,acc=acc,timeout=3000,src=FIX if 'fix' in w else SRC)); return k
x0=X0.copy(); x0[:6]=[1.0411,.0225,.1183,3.045,.969,.055]; J=[(1e-12,0.)]+[(c,l) for l in R for c in C]; A=ThreadPool(2).map(r,J,chunksize=1); g=A[0]; l=np.array([220,1000,1500,2000,2400])
for j,a in zip(J,A):
    if 'tt' not in a: print(j,a.get('err')); continue
    q=L.chi2s({'A_planck':1.},{k:a[k][:2601] for k in CL}); print(w,'acc',acc,'c2 %.0e log rho %.1f'%j,'chi2',{k:round(v,1) for k,v in q.items()},'tot %.1f'%sum(q.values()),'unlensed TT %',np.round(100*(a['utt'][l]/g['utt'][l]-1),2),'%.0fs'%a['t'],flush=True)
