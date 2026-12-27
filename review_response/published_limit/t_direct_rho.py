"""(rho=c2/eta limited to 1000 in the direct runs instead of 50) check of the emulated posteriors with direct runs of the public code: random posterior points, and points with log10 c2 within 0.2 of the 95% limit (or above it). prints chi2(emulated)-chi2(direct) for lowTT+lowEE+plik-lite+PR3 lensing.
usage: t_direct.py <m> <w> <data key as in post/> <n per group> <nproc>"""
from pubfit import *
from emdesign import one,TON
from multiprocessing.pool import ThreadPool
m,w,d,n,np_=sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]),int(sys.argv[5]); full='_desfull' if d!='BKP' else ''; nm='%s_%s_%s_hor%s'%(m,w,d,full)
Y=np.load(HERE+'/post/%s.npz'%nm)['Y'].astype(float); Y=Y.reshape(-1,Y.shape[-1]); lim=json.load(open(HERE+'/post/%s.json'%nm))['lc2_95']; e=PEmu(m,w); P=PPost(e,d); rng=np.random.default_rng(2); k=['lowTT','lowEE','pliklite']+([] if d=='BKP' else ['pr3lens']); L=Likes(k)
G={'random':rng.choice(len(Y),n,replace=False),'near limit':rng.choice(np.where(abs(Y[:,7]-lim)<.2)[0],n,replace=False)}
ms=Y[:,7]-Y[:,8]<3.3; J=[(g,i) for g in G for i in G[g]]
def f(j):
    g,i=j; X=P.x(Y[i:i+1])[0][0].copy(); X[7]=min(Y[i,7]-Y[i,8],3.); Ap=1+.0025*Y[i,6]; y=X.copy()
    r=one(X,TON[w],timeout=3000); a=L.chi2s({'A_planck':Ap},{q:r[q] for q in CL}); v,o=P.m2l(Y[i:i+1],parts=True)[:2]; return g,Y[i,7],Y[i,8],[float(o[q][0]-a[q]) for q in k]
R=[r for r in ThreadPool(np_).imap_unordered(f,J)]
for g in G:
    D=np.array([sum(r[3]) for r in R if r[0]==g]); print(nm,g,'n',len(D),'emulated-direct: mean %.3f sd %.3f max|.| %.2f'%(D.mean(),D.std(),abs(D).max()),'mean weight exp(D/2) %.3f'%np.exp(D/2).mean(),flush=True)
for r in sorted(R,key=lambda r:-abs(sum(r[3])))[:6]: print('   largest: %s log c2 %.2f log eta %.2f diff %.2f'%(r[0],r[1],r[2],sum(r[3])))
json.dump(R,open(HERE+'/t_direct_rho1000_%s_%s_%s.json'%(m,w,d),'w'))
