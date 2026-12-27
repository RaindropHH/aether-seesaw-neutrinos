"""How many effective samples do the curves of Fig. 4 of 2005.14705 correspond to?
Draw N independent samples from a computed posterior, let GetDist draw the 1D curve (automatic bandwidth, prior range [-13,.1]) and compare with the published curves:
 q95 of the curve, height at log10=-2 and -1 relative to the plateau/peak, and roughness = max/min of the curve between -12.3 and -6 (flat likelihood there).
usage: neff.py <posterior name>"""
import sys,json,logging; logging.disable(logging.WARNING); import numpy as np, getdist; getdist.chains.print_load_details=False; from getdist import MCSamples
P=np.load('fig4_curves.npy',allow_pickle=True)
def curve(i):
    q=np.asarray(P[i][3],float); y0,y1=(660.9,404.6) if i>=6 else (321.9,65.6); x=-12.5+(q[:,0]-29.58)/(332.95-29.58)*12.5; y=np.clip((y0-q[:,1])/(y0-y1),0,None); o=np.argsort(x); return x[o],y[o]
g=np.linspace(-13,.1,600)
def st(p):
    c=np.cumsum(p); c/=c[-1]; k=(g>-12.3)&(g<-6); return [np.interp(.95,c,g),np.interp(-2,g,p)/p.max(),np.interp(-1,g,p)/p.max(),p[k].max()/p[k].min()]
if __name__=='__main__':
    nm={9:'BKP',10:'Pth',11:'JLA',6:'BKP+nu',7:'Pth+nu',8:'JLA+nu'}
    for off,n in ((0,'lambda-1'),(6,'eta')):
        for i in (9,10,11,6,7,8): print(n,'%-7s'%nm[i],'curve: q95 %.2f  p(-2)/max %.2f  p(-1)/max %.3f  max/min(-12.3..-6) %.2f'%tuple(st(np.interp(g,*curve(i-off)))))
    z=np.load('post/%s.npz'%sys.argv[1]); Y=z['Y'].reshape(-1,z['Y'].shape[-1])[:,7:9].astype(float); rng=np.random.default_rng(1); print(sys.argv[1],'true q95 lambda-1, eta',np.quantile(Y,.95,axis=0))
    for N in (30,60,120,250,500,1000,3000,10000):
        R=[]
        for t in range(60 if N<1000 else 20):
            S=MCSamples(samples=Y[rng.integers(len(Y),size=N)],names=['l','e'],ranges={'l':(-13,.1),'e':(-13,.1)},settings={'ignore_rows':0}); 
            for q in 'le': d=S.get1DDensity(q); R.append((q,st(d.Prob(g))))
        for q in 'le': a=np.array([r for u,r in R if u==q]); print('N=%5d %s'%(N,q),'median [16,84]:',*['%.2f [%.2f,%.2f]'%tuple(np.quantile(a[:,j],[.5,.16,.84])) for j in range(4)])
