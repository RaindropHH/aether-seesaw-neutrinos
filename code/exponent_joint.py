"""Direct likelihood profile of a common exponent n for JUNO+DayaBay+KamLAND+DeepCore (pivot 4 MeV, all five oscillation parameters refitted at each n)."""
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
from scans import *
H=os.path.dirname(os.path.abspath(__file__))
if __name__=='__main__':
    z=dict(np.load(H+'/scans.npz')); g=np.concatenate([np.arange(-1.032,-.971,.004)]); full=['s12','s13','s23','d21','d31']; pool=mp.Pool(18); nm=('JUNO','DayaBay','KamLAND','DeepCore')
    r=pool.map(fit,[(nm,dict(kind='3nu',E0=4e6,n=n+1e-9),full,list(z['xb'])) for n in g]+[(nm,dict(kind='3nu'),full,list(z['xb']))],chunksize=1); y=np.array([a[1] for a in r]); y0=y[-1]; y=y[:-1]
    p=np.polyfit(g+1,y,4); f=np.linspace(g[0],g[-1],6001); q=np.polyval(p,f+1); i=q.argmin(); ok=f[q-q[i]<1]; t=f'joint n = {f[i]:+.4f}  68% range [{ok[0]:.4f},{ok[-1]:.4f}]  95% range [{f[q-q[i]<3.84][0]:.4f},{f[q-q[i]<3.84][-1]:.4f}]  chi2(n=-1)-chi2(best)={y0-q[i]:.2f}\n profile n={np.round(g,3)}\n dchi2={np.round(y-q[i],2)}'
    print(t); open(H+'/exponent_joint.out','w').write(t+'\n'); z['EN'][4]=f[i],(ok[-1]-ok[0])/2; z['prof_joint']=np.array([g,y-q[i]]); np.savez(H+'/scans.npz',**z)
