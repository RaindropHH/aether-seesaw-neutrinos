"""Check 8. (a) super-horizon curvature conservation, (b) mean m' against three channels, (c) homogeneous-tilt limit against the paper's Eq. (tilteom)."""
import numpy as np, sympy as sp
from mini import *
from multiprocessing import Pool
m3=mp_bench(.01,.1); mB=m3.mean(keepdims=True)
def zeta(x):
    k,c2,nou=x; N=np.linspace(np.log(1e-5),0,1500); o=Run(Cosmo(mB,c2=c2,nou=nou),k,Neval=N,rtol=1e-8,atol=1e-12).out(); H=o['H']; Y=H*np.gradient(o['phi'],N,edge_order=2)+H*o['psi']; R=o['phi']+H*Y/(H**2-H*np.gradient(H,N,edge_order=2))
    return f'k={k:.0e} c2={c2:.4e} model={["full","aether not sourced","naive ncdm (no u force)"][{0:0,2:1,1:2}[nou]]:25s}: R(z=1e3,100,10,0)-1 = '+' '.join(f'{R[np.argmin(abs(N-np.log(1/(1+z))))]-1:+.2e}' for z in (1e3,100,10,0.01))
def ch(k):
    N=np.linspace(np.log(1e-5),0,300); a,b=[Run(Cosmo(m,c2=2.6e-3),k,Neval=N).out() for m in (m3,mB)]; L,Lb=a['phi']+a['psi'],b['phi']+b['psi']; return f'k={k:.0e}: 3 channels vs mean, max|d(phi+psi)| {np.abs(L-Lb).max():.1e}, max d theta_u rel {np.abs(a["tu"]-b["tu"]).max()/np.abs(a["tu"]).max():.1e}'
def inv(k):
    N=np.linspace(np.log(1e-5),0,300); C=Cosmo(mB,c2=2.6e-3,nq=24,xmax=30.); a,b=[Run(C,k,gauge=g,Neval=N,rtol=1e-8,atol=1e-12).out() for g in 'SN']; q=[k*o['S1']-o['W']*o['tu'] for o in (a,b)]; tn=a['tu']+k*k*a['al']
    return f'k={k:.0e}: k S1 - W theta_u, gauge S vs N: max rel diff {np.abs(q[0]-q[1]).max()/np.abs(q[0]).max():.1e}; theta_u^N mapped vs evolved {np.abs(tn-b["tu"]).max()/np.abs(b["tu"]).max():.1e}'
if __name__=='__main__':
    t,c14,c2,W=sp.symbols('t c14 c2 W'); A=sp.Function('A')(t); v=sp.Function('v')(t); d=lambda f: sp.diff(f,t); H=d(A)/A; D=lambda f: A*d(f)     # t cosmic, d/dtau=A d/dt
    TA=D(v)+D(A)/A*v; me=c14*(D(TA)+D(A)/A*TA)-3*c2*A**2*d(H)*v-A**2*W*v; pap=c14*(d(d(v))+3*H*d(v)+(2*H**2+d(H))*v)-(3*c2*d(H)+W)*v; print('(c) k->0, Psi=0: khronon eq/a^2 - paper eq =',sp.simplify(me/A**2-pap),flush=True)
    cc=2.43789e-3
    with Pool(3) as p:
        for r in p.imap(zeta,[(k,c,n) for k in (1e-6,1e-5) for c,n in ((3e-3,0),(1.001*cc,0),(3e-3,2),(3e-3,1))]): print(r,flush=True)
        for r in p.imap(ch,(1e-3,1e-2,5e-2)): print(r,flush=True)
        for r in p.imap(inv,(1e-3,3e-3,1e-2)): print(r,flush=True)
