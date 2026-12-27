"""Published 1D curves of log10(lambda-1) (digitised array fig4_curves.npy, checked by eye against the PDF) against
1D densities I make from the stored posterior samples with the same GetDist smoothing."""
import numpy as np, logging; logging.disable(50)
import getdist; getdist.chains.print_load_details=False
from getdist import MCSamples
D=__import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','..'))+'/review_response/published_limit/'
P=np.load(D+'fig4_curves.npy',allow_pickle=True)
g=np.linspace(-13,.1,600)
def curve(i):
    q=np.asarray(P[i][3],float); y0,y1=(660.9,404.6) if i>=6 else (321.9,65.6)
    x=-12.5+(q[:,0]-29.58)/(332.95-29.58)*12.5; y=np.clip((y0-q[:,1])/(y0-y1),0,None); o=np.argsort(x); return np.interp(g,x[o],y[o])
def show(n,p):
    p=p/p.max(); c=np.cumsum(p); c/=c[-1]; f=lambda a:float(np.interp(a,g,p))
    print('%-34s peak at %6.2f  q95 %.2f  P(>-3) %.3f  mean %.2f | p at -12,-10,-8,-6,-4,-3,-2.5,-2,-1.5,-1: %s'%(n,g[p.argmax()],np.interp(.95,c,g),1-np.interp(-3,g,c),(g*p).sum()/p.sum(),' '.join('%.2f'%f(a) for a in(-12,-10,-8,-6,-4,-3,-2.5,-2,-1.5,-1))))
for i in range(len(P)): print(i,P[i][:3])
nm={9:'BKP',10:'Pth',11:'JLA',6:'BKP+nu',7:'Pth+nu',8:'JLA+nu'}
for i in (9,10,11,6,7,8): show('PUBLISHED '+nm[i],curve(i-0) if False else curve(i))
print('(second index set)')
for i in (9,10,11,6,7,8): show('PUBLISHED eta? '+nm[i],curve(i-6))
rng=np.random.default_rng(3)
for m,d in (('massless','BKP_hor'),('massless','BKP+lens+DES+Pth_hor_desfull'),('massless','BKP+lens+DES+JLA_hor_desfull'),('mnu','BKP_hor'),('mnu','BKP+lens+DES+Pth_hor_desfull'),('mnu','BKP+lens+DES+JLA_hor_desfull')):
    for w in ('late','mid','early','earlyfix'):
        try: z=np.load(D+'post/%s_%s_%s.npz'%(m,w,d))
        except OSError: continue
        Y=z['Y'].reshape(-1,z['Y'].shape[-1])[:,7].astype(float)
        for N in (120,20000):
            S=MCSamples(samples=Y[rng.integers(len(Y),size=N)][:,None],names=['l'],ranges={'l':(-13,.1)},settings={'ignore_rows':0}); show('%s %s %s N%d'%(m[:4],w,d[:16],N),S.get1DDensity('l').Prob(g))
