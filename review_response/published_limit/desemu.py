"""quadratic fit of the full, nuisance-marginalised DES Y1 chi2 (desruns/) in (s8, Om, h, ns, ob; and separate response to 1-F and eta) ; prints the comparison with the Gaussian stand-in"""
import glob,os,numpy as np; HERE=os.path.dirname(os.path.abspath(__file__)); 
def feat(H0,Om,s8,X,F):
    a=(s8-.82)/.02; b=(Om-.297)/.012; h=(H0-68.6)/1.; n=(X[:,4]-.969)/.008; w=(X[:,1]-.0224)/.0003; g=(1-F)/.01; e=10.**(-X[:,7])
    eta=X[:,6]/(.5+1.5*10.**X[:,7])/.01; o=np.ones_like(a)
    return np.stack([o,a,b,a*a,a*b,b*b,h,n,h*b,g,eta,a*g,b*g,w],1)
class DesFull:
    def __init__(s,skip=None):
        f=sorted(glob.glob(HERE+'/desruns/*.npz')); D=[np.load(i) for i in f]; s.w=np.array([os.path.basename(i).split('_')[0] for i in f]); X=np.array([d['x'] for d in D]); X=np.pad(X,((0,0),(0,9-X.shape[1]))) if X.shape[1]<9 else X
        s.X=X; s.v=np.array([[float(d[k]) for k in ('H0','Om','s8','c2','eta','chi2m','chi2')] for d in D]); H0,Om,s8,c2,eta,y,yb=s.v.T; s.F=(1-eta/2)/(1+1.5*c2); A=feat(H0,Om,s8,X,s.F); s.y=y; s.c=np.linalg.lstsq(A,y,rcond=None)[0]; s.res=y-A@s.c; s.A=A; s.g=((s8*np.sqrt(Om/.3)-.783)/.023)**2+((Om-.264)/.0255)**2
    def __call__(s,H0,Om,s8,X,F): return feat(H0,Om,s8,X,F)@s.c
if __name__=='__main__':
    d=DesFull(); print('n',len(d.y),'rms residual of the fit',d.res.std(),{w:round(d.res[d.w==w].std(),3) for w in set(d.w)}); H=d.A@np.linalg.pinv(d.A); print('leave-one-out rms',(d.res/(1-np.diag(H))).std())
    q=d.y-d.g; print('full - Gaussian: mean, sd',q.mean(),q.std()); 
    for w in ('gr','early','late'): k=d.w==w; print(w,'full-Gauss mean %.2f sd %.2f'%(q[k].mean()-q.mean(),q[k].std()))
