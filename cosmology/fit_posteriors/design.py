"""CLASS runs on a design of points for each model; one file per point, restartable. usage: design.py <nproc> <threads> <n per model> <model> [model...]
Parameters: 6 LCDM + c2 (+ Sigma m_nu). Same runs (l_max 9100) serve every data combination."""
import os as _os; CROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # folder cosmology/
import sys,os,glob,time
R=CROOT; HERE=R+'/fit_posteriors'
for p in (R+'/setup',R+'/validation',HERE):
    if p not in sys.path: sys.path.insert(0,p)
import numpy as np
from fitlib import BASE,PREC,NU,pool,theory
from aefit import c2crit
AE=R+'/class_aether'; N6=['100*theta_s','omega_b','omega_cdm','ln10^{10}A_s','n_s','tau_reio']
X0=np.array([1.04185,.02238,.1183,3.050,.9690,.0580]); SL=np.array([.18,-.024,-.12,-5.,-.4,-2.]); SC=np.array([3.3e-4,1.7e-4,1.4e-3,.016,.0048,.0075])
C2MAX=.013; MMAX=.45
MODELS={'massless':dict(NU['massless']),'m06':dict(NU['m06']),'mnu':{'N_ur':.00441,'N_ncdm':1,'deg_ncdm':3},'B':{'ae_mu0sq':.1,'N_ncdm':1,'l_max_ncdm':30,'ncdm_fluid_trigger_tau_over_tau_k':60.}}
def names(m): return N6+['c2']+(['mnu'] if m=='mnu' else [])
def points(m,n):
    from scipy.stats import qmc,norm
    d=len(names(m)); u=qmc.Sobol(d,seed={'massless':1,'m06':2,'mnu':3,'B':4}[m]).random(1024)[:n]; lo=norm.cdf(-3.5/1.5)
    z=1.5*norm.ppf(lo+(1-2*lo)*u[:,:6]); c2=C2MAX*u[:,6]; X=np.empty((n,d))
    if m=='B': c2=2.35e-3+(C2MAX-2.35e-3)*u[:,6]
    X[:,:6]=X0+SL*c2[:,None]+SC*z; X[:,5]=np.maximum(X[:,5],.012)
    if m=='B':
        cr=np.array([c2crit(a,b,.1) for a,b in X[:,1:3]]); c2=np.maximum(c2,cr*1.0001)
    X[:,6]=c2
    if m=='mnu': X[:,7]=MMAX*u[:,7]
    return X
def classpar(m,x):
    p={**BASE,**PREC['fit'],'l_max_scalars':9100,**MODELS[m],**{k:float(v) for k,v in zip(N6,x)},'ae_c2':float(x[6])}
    if m=='mnu': p['m_ncdm']=max(float(x[7])/3,1e-5)
    return p
def mem(): return int([l for l in open('/proc/meminfo') if l.startswith('MemAvail')][0].split()[1])/1e6
def job(a):
    m,i,x,out=a
    if os.path.exists(out): return 0
    while mem()<7: time.sleep(20)
    t=theory(classpar(m,x),AE)
    if t is None: print('FAIL',m,i,x,flush=True); return 1
    np.savez(out[:-4]+'.tmp.npz',x=x,**t); os.replace(out[:-4]+'.tmp.npz',out); return 0
if __name__=='__main__':
    np_,th,n=map(int,sys.argv[1:4]); pl=pool(np_,th)
    for m in sys.argv[4:]:
        os.makedirs(HERE+'/design/'+m,exist_ok=True); X=points(m,n); t0=time.time()
        J=[(m,i,X[i],HERE+'/design/%s/%04d.npz'%(m,i)) for i in range(n)]; f=0
        for k,r in enumerate(pl.imap_unordered(job,J,chunksize=1)):
            f+=r
            if k%20==0: print(m,k,'fail',f,'%.0fs'%(time.time()-t0),'mem %.0f'%mem(),flush=True)
        print('DONE',m,f,'%.0fs'%(time.time()-t0),flush=True)
