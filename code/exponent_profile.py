"""Likelihood profile of the energy exponent n (phase ~ L E^n) per experiment; other parameters minimised at each n. Replaces the Hessian errors of scans.py."""
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
from scans import *
H=os.path.dirname(os.path.abspath(__file__))
def one(a):
    nm,E0,par,x,n=a; ang,dm=par; best=np.inf
    f=lambda v:chi((nm,),dict(kind='3nu',E0=E0,n=n+1e-9),{**P0,**dict(zip(par,v))}) if (0<v[0]<(.5 if ang=='s13' else 1) and v[1]>0) else 1e6
    for s in (.75,.88,1.,1.14,1.32):                       # several starting points: the likelihood has local minima
        for a0 in ((x[0],) if ang!='s23' else (.40,.5)):
            v,c,_=minimise(f,np.array([a0,x[1]*s]),np.array([ST[ang],ST[dm]*(1 if nm!='DeepCore' else 5)]),it=8); best=min(best,c)
    return best
if __name__=='__main__':
    MEV,GEV=4e6,2e10; z=dict(np.load(H+'/scans.npz')); EN=z['EN'].copy(); out=open(H+'/exponent_profile.out','w'); pool=mp.Pool(36)
    for k,(nm,E0,par,x,g) in enumerate((('JUNO',MEV,('s12','d21'),(.3036,7.4e-5),np.linspace(-1.08,-.92,17)),('KamLAND',MEV,('s12','d21'),(.31,7.5e-5),np.linspace(-1.2,-.4,17)),('DayaBay',MEV,('s13','d31'),(.0217,2.5e-3),np.linspace(-1.24,-.8,17)),('DeepCore',GEV,('s23','d31'),(.51,2.45e-3),np.linspace(-1.8,-.2,17)))):
        y=np.array(pool.map(one,[(nm,E0,par,x,n) for n in g],chunksize=1)); y0=pool.map(one,[(nm,E0,par,x,-1.)])[0]; i=y.argmin(); p=np.polyfit(g[max(i-2,0):i+3],y[max(i-2,0):i+3],2); b=-p[1]/2/p[0]; m=np.polyval(p,b); d=y-m
        L=np.interp(-1,-d[:i+1][::1],g[:i+1]) if d[0]>1 else np.nan; R=np.interp(1,d[i:],g[i:]) if d[-1]>1 else np.nan; e=((R-L)/2)
        EN[k]=b,e; z['prof_'+nm]=np.array([g,d]); t=f'{nm:9s} n = {b:+.3f}  68% range [{L:.3f},{R:.3f}]   chi2(n=-1)-chi2(best)={y0-m:.2f}   profile {np.round(d,2)}'; print(t,flush=True); print(t,file=out)
    z['EN']=EN; np.savez(H+'/scans.npz',**z)
