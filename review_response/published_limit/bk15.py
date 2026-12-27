"""BICEP2/Keck 2015 likelihood (data files of public EFTCosmoMC/CosmoMC, cobaya's BK class), chain over r, lensing-B amplitude AB and 7 foreground parameters.
Gives ln L(AB) marginalised over r and foregrounds, and the r limit. usage: bk15.py <seed> <nstep>"""
import sys,os,logging; logging.disable(logging.WARNING); import numpy as np
from cobaya.component import get_component_class
HERE=os.path.dirname(os.path.abspath(__file__)); D=HERE+'/public_code/EFTCosmoMC/data/BK15'
def make():
    cl=get_component_class('bicep_keck_2018',kind='likelihood'); d={a:b for a,b in cl.get_defaults().items() if a not in('params','prior')}
    d.update(path=D,dataset_file='BK15_dust.dataset',dataset_params={'maps_use':'BK15_95_B BK15_150_B BK15_220_B W023_B P030_B W033_B P044_B P070_B P100_B P143_B P217_B P353_B'.split(),'use_min':1,'use_max':9})
    return cl(d,packages_path=HERE,name='bk15',standalone=False)
FIX=dict(BBTdust=19.6,EEtoBB_dust=2,EEtoBB_sync=2,delta_dust=1.,delta_sync=1.,gamma_corr=0.,gamma_95=0.,gamma_150=0.,gamma_220=0.)
N=['r','AB','BBdust','BBsync','BBalphadust','BBalphasync','BBbetadust','BBbetasync','BBdustsynccorr']; LO=np.array([0,0,0,0,-1,-1,1.04,-4.5,-1.]); HI=np.array([.5,4,15,50,0,0,2.14,-2.,1.]); ST=np.array([.02,.5,1.,1.,.2,.3,.1,.3,.3]); X0=np.array([.02,1.,4.5,1.,-.4,-.6,1.59,-3.1,.2])
if __name__=='__main__':
    sd,ns=map(int,sys.argv[1:]); f=HERE+'/bk15_bb.npz'
    if not os.path.exists(f):
        from oldcamb import run
        a=run(th=4,H0=67.4,ombh2=.02237,omch2=.12,tau=.0544,ns=.9649,As=2.1e-9,r=.05,eft=False,nl=2); print(a.get('err')); np.savez(f,bb=a['bb'][:601],tbb=a['tbb'][:601]/.05)
    z=np.load(f); L=make(); l0=dict(tt=np.zeros(601),te=np.zeros(601),ee=np.zeros(601))
    def lp(x):
        if (x<LO).any() or (x>HI).any(): return -np.inf
        q=dict(zip(N,x)); return L.log_likelihood({**l0,'bb':q['AB']*z['bb']+q['r']*z['tbb']},**{k:v for k,v in q.items() if k not in('r','AB')},**FIX)-.5*((x[6]-1.59)/.11)**2-.5*((x[7]+3.1)/.3)**2
    import time; t=time.time(); print('lnL at start',lp(X0),time.time()-t); rng=np.random.default_rng(sd); x=X0.copy(); v=lp(x); C=np.diag(ST**2)*.15; ch=[]; ac=0
    for i in range(ns):
        if i in (1500,4000,8000): C=np.cov(np.array(ch)[i//3:].T)*2.38**2/9+1e-10*np.eye(9)
        y=x+rng.multivariate_normal(np.zeros(9),C); w=lp(y)
        if np.log(rng.random())<w-v: x,v=y,w; ac+=1
        ch.append(x.copy())
    ch=np.array(ch)[8000:]; np.save(HERE+'/logs/bk15_%d.npy'%sd,ch); print('acc',ac/ns,'%.0fs'%(time.time()-t),dict(zip(N,ch.mean(0).round(3))),'sd AB',ch[:,1].std(),'r95',np.quantile(ch[:,0],.95))
