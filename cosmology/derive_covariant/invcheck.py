"""Check 8d. Is the S/N mismatch of k S1 - W theta_u (small difference of large terms at low k) numerical? Vary tolerance, start time, momentum grid."""
import numpy as np
from mini import *
from multiprocessing import Pool
mB=mp_bench(.01,.1).mean(keepdims=True); k=1e-3
def f(x):
    rt,a0,nq=x; N=np.linspace(np.log(1e-5),0,300); C=Cosmo(mB,c2=2.6e-3,nq=nq,xmax=1.25*nq if nq<30 else 36.); a,b=[Run(C,k,gauge=g,Neval=N,rtol=rt,atol=rt*1e-4,a0=a0).out() for g in 'SN']; q=[k*o['S1']-o['W']*o['tu'] for o in (a,b)]; i=np.abs(q[0]-q[1]).argmax()
    return f'rtol={rt:.0e} a0={a0:.0e} nq={nq}: max diff {np.abs(q[0]-q[1]).max()/np.abs(q[0]).max():.1e} at z={np.exp(-N[i])-1:.0f}, there |W theta_u^N|/|q|max={abs(b["W"][i]*b["tu"][i])/np.abs(q[0]).max():.1e}; theta_u^N diff {np.abs(a["tu"]+k*k*a["al"]-b["tu"]).max()/np.abs(b["tu"]).max():.1e}, phi diff {np.abs(a["phi"]/b["phi"]-1).max():.1e}'
if __name__=='__main__':
    with Pool(6) as p:
        for r in p.imap(f,[(1e-8,1e-6,24),(1e-10,1e-6,24),(1e-8,1e-7,24),(1e-10,1e-7,30),(1e-10,3e-6,30),(1e-10,1e-6,30)]): print(r,flush=True)
