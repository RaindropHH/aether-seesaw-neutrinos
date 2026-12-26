"""Check 5b-5g. Numerical tests with mini.py. One mean m' for the three nearly equal channels of B."""
import numpy as np
from mini import *
from multiprocessing import Pool
mB=mp_bench(.01,.1).mean(keepdims=True); ag=np.geomspace(1e-5,1,3000)
def crit(**kw):
    c=2.4e-3
    for _ in range(8): C=Cosmo(mB,c2=c,**kw); r=np.array([C.ratio(x) for x in ag]); c=r.max()
    return c,1/ag[r.argmax()]-1
def einstein(k):                         # trace and traceless equations are NOT used by the solver
    C=Cosmo(mB,c2=3e-3,nq=24,xmax=30.); N=np.linspace(np.log(1e-5),0,6000); R=Run(C,k,rtol=1e-9,atol=1e-13,a0=1e-6 if k<=.01 else None,Neval=None if 0 else N); o=R.out(); a=np.exp(N); H=o['H']
    dd=lambda f: H*np.gradient(f,N,edge_order=2); X,ep,eta=o['X'],o['ep'],R.y[0]; dK=o['Z']/a
    dPae=C.c2*(dd(dK)/a+3*H/a*dK)/3                 # /(3M^2)
    t1=[2*dd(X),4*H*X,-2*k*k*eta,9*a*a*(o['dp']+dPae)]; t2=[2*dd(X)+6*dd(ep),2*H*(2*X+6*ep),-2*k*k*eta,9*a*a*o['sig']]
    s=slice(20,-20); return f'k={k}: max |trace eq|/sum|terms| {np.max(np.abs(sum(t1)/sum(map(abs,t1)))[s]):.1e}, traceless {np.max(np.abs(sum(t2)/sum(map(abs,t2)))[s]):.1e}; if the c2 pressure is dropped {np.max(np.abs((sum(t1)-9*a*a*dPae)/sum(map(abs,t1)))[s]):.1e}'
def c14t(x):
    k,c14,c2=x; NN=np.linspace(np.log(1e-5),0,400); o0=Run(Cosmo(mB,c2=c2),k,Neval=NN,rtol=1e-8,atol=1e-12).out(); o=Run(Cosmo(mB,c2=c2,c14=c14),k,Neval=NN,method='Radau',rtol=1e-6,atol=1e-12).out(); L0,L=o0['phi']+o0['psi'],o['phi']+o['psi']
    return f'k={k:7.4f} c2={c2:.4e} c14={c14:.0e}: max|D(phi+psi)|/max(phi+psi) {np.abs(L-L0).max()/L0.max():.2e}  max|D theta_u|/max|theta_u| {np.abs(o["tu"]-o0["tu"]).max()/np.abs(o0["tu"]).max():.2e}'
def growthidx(c2):                       # GR+khronon, standard matter only: sub-horizon matter-era growth exponent
    C=Cosmo([0.],c2=c2,h=.677,wb=1e-4,wc=.142+.2,Tg=.5); C.rL=0.; C.H0=0; N=np.linspace(np.log(.02),0,50); k=.3; R=Run(C,k,Neval=N); n=np.gradient(np.log(np.abs(R.y[1])),N); a=np.exp(N)
    return f'c2={c2}: dlnD/dlna = {n[25]:.4f} (a={a[25]:.2f}), {n[-2]:.4f}; analytic (-1+sqrt(1+24c))/4 = {(-1+np.sqrt(1+24*(1+1.5*c2)))/4:.4f}'
def scan(x):
    k,fac,cc=x; N=np.linspace(np.log(1e-5),0,500); a=np.exp(N); c2=cc*fac; o,w,v,g=[Run(Cosmo(mB,c2=c,nou=n),k,Neval=N).out() for c,n in ((c2,0),(c2,2),(c2,1),(1e-9,2))]
    L,Lw,Lv,Lg=[z['phi']+z['psi'] for z in (o,w,v,g)]; i=np.argmin(abs(a-1/262.)); ii=np.argmin(abs(a-1/1090.)); m=lambda A,B: (np.abs(A-B).max()/Lg.max(),(A/B-1)[-1])
    TN=lambda z: z['tu']+k*k*z['al']                      # Newtonian-gauge aether velocity divergence
    r1=np.abs(TN(o)); r0=np.abs(TN(w)); s=(a>1e-4)&(a<.2)
    return (k,fac,TN(o)[i]/TN(w)[i],(r1[s].max()/r0[s].max()),(o['Z']/o['X'])[i],(L/Lw-1)[ii])+m(L,Lw)+m(L,Lv)+m(L,Lg)
def unstable(x):                         # c14 finite, c2 below critical: measured growth against the frozen-relic dispersion relation
    k,c2,c14=x; C=Cosmo(mB,c2=c2,c14=c14); N=np.linspace(np.log(1e-4),np.log(.05),400); o=Run(C,k,Neval=N,method='Radau',a1=.05,rtol=1e-6,atol=1e-14).out(); a=np.exp(N)
    H,hd,W=np.array([C.bg(v)[:3] for v in a]).T; s2=(3*a*a*W-c2*(k*k/C.c+3*a*a*hd))/c14/H**2; G=np.trapezoid(np.sqrt(np.maximum(s2,0)),N); lt=np.log(np.abs(o['tu'])); L=o['phi']+o['psi']
    return f'k={k:7.4f} c2={c2:.3e} c14={c14:.0e}: WKB exponent {G:7.1f}; measured ln|theta_u(z=19)/theta_u(z=1e4)| {lt[-1]-lt[0]:7.1f}; max|phi+psi| {np.abs(L).max():.2e}'
if __name__=='__main__':
    cc,z=crit(); print(f'critical c2 (this cosmology: h=.677 wb=.0224 wc=.12, mean m\' {mB[0]:.6f} eV): {cc:.5e} at z={z:.0f}',flush=True)
    with Pool(6) as p:
        if 0: print('5b unused Einstein equations'); [print('  ',r,flush=True) for r in p.imap(einstein,(.001,.01,.05))]
        if 0: print('5c growth index, standard matter'); [print('  ',r,flush=True) for r in p.imap(growthidx,(0.,.02,.1))]
        print("5e response. k, c2/crit | theta_u^N/theta_u^N(aether not sourced) at z=262, ratio of maxima (4<z<1e4) | a dK/(h'/2) at z=262 | effect of relic source of u on phi+psi: z=1090 (rel), max/max, z=0 (rel) | error of naive ncdm (u force dropped): max, z=0 | full vs c2->0: max, z=0")
        for r in p.imap(scan,[(k,f,cc) for f in (1.0001,1.01,1.1,1.5,4.) for k in (1e-4,3e-4,1e-3,3e-3,1e-2,3e-2,1e-1)]): print('   k=%.0e f=%.4f | %8.3f %7.3f | %7.3f | %+.1e %.1e %+.1e | %.1e %+.1e | %.1e %+.1e'%r,flush=True)
        print('5d finite c14'); [print('  ',r,flush=True) for r in p.imap(c14t,[(k,c,c2) for c2 in (3e-3,cc*1.01) for k in (1e-3,1e-2) for c in (2e-7,2e-6,2e-5)])]
        print('5f below critical'); [print('  ',r,flush=True) for r in p.imap(unstable,[(1e-4,.8*cc,1e-5),(1e-3,.8*cc,1e-5),(5e-3,.8*cc,1e-5),(2e-2,.8*cc,1e-5),(1e-3,.8*cc,1e-6),(1e-3,1.05*cc,1e-5)])]
