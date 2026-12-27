"""CPU time (single thread) of one spectrum with the public code as a function of rho=(lambda-1)/eta; lambda-1=3e-4, default switch-on a=.01"""
import resource; from emdesign import *
for lr in map(float,sys.argv[1:]):
    a0=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime; e=3e-4/10**lr; a=run(th=1,H0=67.8,ombh2=.0224,omch2=.12,tau=.055,ns=.965,lam=3e-4,eta=e,ton=1e-2,nl=2,kmax=18000,timeout=3000); print('log10 rho %.1f eta %.0e CPU %.0f s'%(lr,e,resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime-a0),a.get('err',''),a.get('s8'),flush=True)
