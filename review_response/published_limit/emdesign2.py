"""second, focused design: points from the computed posteriors, broadened (temperature 3 in the LCDM directions), A uniform in [0,.016], rho as in the first design. files 1000+. usage: emdesign2.py <m> <w> <n> <nproc>"""
from pubfit import *
from emdesign import job,TON
from multiprocessing.pool import ThreadPool
m,w=sys.argv[1:3]; n,np_=map(int,sys.argv[3:5]); D=HERE+'/design/%s_%s'%(m,w); rng=np.random.default_rng(17 if w=='late' else 18); Z=[]
for d in ('BKP','BKP+lens+DES+Pth'): z=np.load(HERE+'/post/%s_%s_%s_hor.npz'%(m,w,d))['Y']; Z.append(z.reshape(-1,z.shape[-1]).astype(float))
J=[]
for i in range(n):
    Y=Z[i%2]; k=len(Y[0])-1; C=np.linalg.cholesky(np.cov(Y[:,:6].T)); y=Y[:,:6].mean(0)+np.sqrt(3)*C@rng.normal(size=6); A=.016*rng.random(); lr=rng.uniform(-.5,1.7) if rng.random()<.55 else rng.uniform(-6,-.5); x=np.r_[X0+SL*A+SC*y,A,lr]; x[5]=max(x[5],.012)
    if m=='mnu': x=np.r_[x,.3*rng.random()**1.5]; x[3]+=.0
    J.append((i,x,TON[w],D+'/%04d.npz'%(1000+i)))
f=sum(ThreadPool(np_).imap_unordered(job,J)); print('DONE2',m,w,'fail',f,flush=True)
