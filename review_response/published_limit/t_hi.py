from emdesign import *
D=np.load('design/massless_late/0002.npz'); x=D['x']; l=np.array([220,1000,1600,2000,2200,2400,2550]); L=np.array([100,400,1000,2000,2500]); print(x)
g=one(np.r_[x[:6],1e-9,0],1e-2); f=lambda q:(np.round(q['tt'][l]/g['tt'][l]-1,3),np.round(q['pp'][L]/g['pp'][L]-1,3),np.round(q['utt'][l]/g['utt'][l]-1,3) if 'utt' in q else '')
print('stored',f(D)); 
from multiprocessing.pool import ThreadPool
J=[dict(),dict(nl=0),dict(kmax=30000),dict(acc=2.),dict(lmax=4000),dict(nl=0,kmax=30000,lmax=4000)]
def r(k): k=dict(k); mnu=0; c2,eta=c2eta(x[6],x[7]); H0=H0of(x[0],x[1],x[2],c2,eta); return run(th=1,H0=H0,ombh2=x[1],omch2=x[2],As=np.exp(x[3])*1e-10,ns=x[4],tau=x[5],lam=c2,eta=eta,ton=1e-2,**{**dict(nl=2,kmax=18000),**k})
for j,a in zip(J,ThreadPool(2).map(r,J)): print(j,f(a),a['t'])
