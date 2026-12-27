"""full DES Y1 likelihood at points around the posterior (late chain, temperature 2.5 in the 6 LCDM parameters) for GR, late and early switch-on. usage: desruns.py <nproc>"""
from pubfit import *
from emdesign import TON,c2eta; import desfull
from multiprocessing import Pool
def f(a):
    i,w,x=a; o=HERE+'/desruns/%s_%03d.npz'%(w,i)
    if os.path.exists(o): return
    c2,eta=(1e-13,1e-13) if w=='gr' else c2eta(x[6],x[7]); global L
    if 'L' not in globals() or L is None: L=desfull.lik()
    t=desfull.theory(x,TON['early' if w=='gr' else w],c2,eta); a,b,q=desfull.chi2(L,t); np.savez(o,x=x,c2=c2,eta=eta,H0=t['H0'],Om=t['Om'],s8=t['s8'],chi2m=a,chi2=b,q=q); print(w,i,round(a,2),round(b,2),t['s8'],t['Om'],flush=True)
if __name__=='__main__':
    L=None; os.makedirs(HERE+'/desruns',exist_ok=True); z=np.load(HERE+'/post/massless_late_BKP+lens+DES+Pth_hor.npz'); Y=z['Y'].reshape(-1,z['Y'].shape[-1]); m=Y[:,:6].mean(0); C=np.linalg.cholesky(np.cov(Y[:,:6].T)); rng=np.random.default_rng(3); J=[]
    m[3-0]=m[3]
    for w,n in (('gr',30),('early',36),('late',30)):
        for i in range(n):
            A=0 if w=='gr' else .012*rng.random(); lr=rng.uniform(-3,1.7); y=m+2.*C@rng.normal(size=6); x=np.r_[X0+SL*A+SC*y,A,lr]; x[5]=max(x[5],.015); x[2]-=rng.uniform(0,.002); J.append((i,w,x))
    rng.shuffle(J)
    with Pool(int(sys.argv[1])) as p: list(p.imap_unordered(f,J,chunksize=1))
    print('DONE')
