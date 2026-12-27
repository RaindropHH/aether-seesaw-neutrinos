"""design runs of the public 2019 EFTCAMB. usage: emdesign.py <massless|mnu> <early|late> <n> <nproc>   (single-threaded runs)
x = 100thMC, ob, oc, lnA, ns, tau, A, log10rho [, mnu];  A = 3/2 c2 + eta/2 (= -dln H^2 at fixed rho), rho=c2/eta"""
import sys,os,time; from multiprocessing.pool import ThreadPool
from oldcamb import *; from oldbg import H0of,BG
from scipy.stats import qmc,norm
HERE=os.path.dirname(os.path.abspath(__file__))
X0=np.array([1.0411,.02238,.1183,3.050,.9690,.0580]); SL=np.array([.12,-.016,-.08,-3.3,-.27,-1.33]); SC=np.array([3.3e-4,1.7e-4,1.5e-3,.017,.0048,.0080]); AMAX=.03; MMAX=.5; LRMAX=1.7; LRMIN=-7.
TON={'early':1e-8,'late':1e-2,'earlyfix':1e-8,'latefix':1e-2,'mid':1e-3}; FIX=HERE+'/public_code/src_hdotfix'   # *fix: Hdot of the Horava module corrected (nothing else)
def points(m,n):
    d=9 if m=='mnu' else 8; u=qmc.Sobol(d,seed=11 if m=='mnu' else 7).random(1024)[:n]; lo=norm.cdf(-3.5/1.5); z=1.5*norm.ppf(lo+(1-2*lo)*u[:,:6]); A=AMAX*u[:,6]**1.3; X=np.empty((n,d))
    X[:,:6]=X0+SL*A[:,None]+SC*z; X[:,5]=np.maximum(X[:,5],.012); X[:,6]=A; v=u[:,7]; X[:,7]=np.where(v<.5,LRMAX*2*v,LRMIN*(2*v-1))
    if m=='mnu': X[:,8]=MMAX*u[:,8]**1.3
    return X
def c2eta(A,lr): r=10.**lr; e=A/(.5+1.5*r); return r*e,e
def one(x,ton,**k):
    mnu=x[8] if len(x)>8 else 0.; c2,eta=c2eta(x[6],x[7]); H0=H0of(x[0],x[1],x[2],c2,eta,mnu)
    a=run(th=1,H0=H0,ombh2=x[1],omch2=x[2],As=np.exp(x[3])*1e-10,ns=x[4],tau=x[5],lam=c2,eta=eta,ton=ton,mnu=mnu,nl=2,kmax=18000,**k); a.update(H0=H0,c2=c2,eta=eta); return a
def job(a):
    i,x,ton,out=a
    if os.path.exists(out): return 0
    r=one(x,ton,timeout=1200,**(dict(src=FIX) if 'fix/' in out else {}))
    if 'tt' not in r: print('FAIL',i,x,r.get('err'),r.get('out','')[-200:],flush=True); return 1
    om=(x[1]+x[2]+(x[8]/94.07*(3.046/3)**.75 if len(x)>8 else 0))/(r['H0']/100)**2
    np.savez(out,x=x,der=np.array([r['H0'],om,r['s8'],r['c2'],r['eta'],r['t']]),**{k:r[k][:2601].astype('f8') for k in ('tt','te','ee','bb','pp')}); return 0
if __name__=='__main__':
    m,w=sys.argv[1:3]; n,np_=map(int,sys.argv[3:5]); D=HERE+'/design/%s_%s'%(m,w); os.makedirs(D,exist_ok=True); X=points(m,n); t0=time.time(); f=0
    for k,r in enumerate(ThreadPool(np_).imap_unordered(job,[(i,X[i],TON[w],D+'/%04d.npz'%i) for i in range(n)])):
        f+=r
        if k%30==0: print(m,w,k,'fail',f,'%.0fs'%(time.time()-t0),flush=True)
    print('DONE',m,w,f,'%.0fs'%(time.time()-t0),flush=True)
