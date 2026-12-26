"""Check 7. Slow instabilities: random initial data for the relic hierarchy and eta at z=1e4 (all other fluids unperturbed), c14->0.
Compare the largest later size of phi+psi, theta_u and Psi with the same initial data in the model where the aether is not sourced by relics."""
import numpy as np
from mini import *
from multiprocessing import Pool
mB=mp_bench(.01,.1).mean(keepdims=True); cc=2.43789e-3
def f(x):
    k,fac,seed=x; N=np.linspace(np.log(1e-4),0,300); out=[]
    rng=np.random.default_rng(seed); amp=None
    for nou in (0,2):
        C=Cosmo(mB,c2=cc*fac,nou=nou); R=Run.__new__(Run); ic=Run.ic
        def ric(s,a,ic=ic):
            y=ic(s,a); r=np.random.default_rng(seed); z=np.zeros_like(y); P=z[s.inu:s.inu+C.nq*(C.lnu+1)].reshape(C.nq,C.lnu+1); c=r.normal(size=5); P[:,:5]=c[None,:]*C.dl[:,None]*[1,.3,.3,.1,.1]; return z
        Run.ic=ric
        try: R=Run(C,k,a0=1e-4,Neval=N); 
        finally: Run.ic=ic
        o=R.out(); L=np.abs(o['phi']+o['psi']); Ps=np.abs(R.y[R.inu:R.inu+C.nq*(C.lnu+1)]).max(0); out.append((L,np.abs(o['tu']),Ps,o['drnu']))
    a,b=out; return f'k={k:.0e} c2/crit={fac}: max|phi+psi| {a[0].max():.2e} (not sourced {b[0].max():.2e}); at z=0 {a[0][-1]:.2e} ({b[0][-1]:.2e}); max|Psi| {a[2].max():.2e} ({b[2].max():.2e}); max|theta_u|/k {a[1].max()/k:.1e} ({b[1].max()/k:.1e})'
if __name__=='__main__':
    with Pool(3) as p:
        for r in p.imap(f,[(k,fc,1) for fc in (1.001,1.25) for k in (1e-4,1e-3,3e-3,1e-2,3e-2)]): print(r,flush=True)
