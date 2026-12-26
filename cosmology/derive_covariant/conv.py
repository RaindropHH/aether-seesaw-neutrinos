"""Check 5a. gauge agreement and its convergence (benchmark B, c2=3e-3, k=0.01/Mpc)."""
import numpy as np, sys
from mini import *
from multiprocessing import Pool
mB=mp_bench(.01,.1).mean(keepdims=True)
def f(a):
    n,ck,rk=a; o={}; C=Cosmo(mB,c2=3e-3,**ck); e,de,G=C.disp(1e-6); q=((C.w*e).sum()+(C.w*C.q*de).sum()/3)/(-(C.w*e*C.dl).sum()/3)-1
    for g in 'SN': o[g]=Run(C,.01,gauge=g,**rk).out()
    d=o['N']['phi']/o['S']['phi']-1; return f"{n:18s} quadrature mismatch of rho+P {q:+.1e}  max|phi_N/phi_S-1| {np.abs(d).max():.1e}  00 residual in N {np.abs(o['N']['c00']).max():.1e}  phi(0) {o['S']['phi'][-1]:.7f}"
t=dict(rtol=1e-8,atol=1e-12)
J=[('nq16 xmax20',{},{}),('nq16 x20 rtol1e-8',{},t),('nq24 xmax30',dict(nq=24,xmax=30.),{}),('nq24 x30 rtol1e-8',dict(nq=24,xmax=30.),t),('nq30 x36 rtol1e-8',dict(nq=30,xmax=36.),t),('same, lnu30',dict(nq=24,xmax=30.,lnu=30),t)]
if __name__=='__main__':
    with Pool(6) as p:
        for r in p.imap(f,J): print(r,flush=True)
