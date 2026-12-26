"""KATRIN-like integrated tritium spectrum for zero mass, ordinary mass and the aether seesaw, and what a standard m^2 fit returns.
Simplified response: MAC-E transmission with width 2.8 eV; no scattering losses, no molecular final states, no Doppler effect.
These act identically on all three hypotheses; they change the statistical sensitivity but not the comparison made here."""
import numpy as np, os
from core import *
Q=18574.; ME=510998.95; AL=1/137.036; DE=2.8
def dos_mass(e,m2s,w):
    """standard form used in direct-mass fits, sum_i w_i e sqrt(e^2-m2) theta(e-m)"""
    o=0
    for m2,wi in zip(m2s,w): o=o+wi*np.where(e>np.sqrt(max(m2,0)),e*np.sqrt(np.maximum(e*e-m2,0)),0)
    return o
def dos_as(e,mp2,w,d,filled=True):
    """exact: E^2+m'^2/(1+d) for E>0 (occupied negative-energy pocket); if the pocket is empty use the explicit roots"""
    o=0
    for q,wi in zip(mp2,w):
        if filled or q==0: o=o+wi*np.where(e>0,e*e+q/(1+d),0); continue
        c=1+d; s=e*(1+c)/c; r=np.sqrt(np.maximum(s*s-4*(e*e-q)/c,0)); t=0
        for sg in (-1,1):                       # E in the helicity-minus branch structure: p>0 roots only, plus the opposite-helicity state
            p=(s+sg*r)/2; t=t+np.where(p>0,p*p*np.abs(e-c*p)/(c*np.maximum(r,1e-30)),0)
        o=o+wi*np.where(e>-np.sqrt(q),t,0)
    return o
def fermi(K): p=np.sqrt(K*K+2*K*ME); b=p/(K+ME); x=2*np.pi*2*AL/b; return x/(1-np.exp(-x))*p*(K+ME)
EPS=np.concatenate([np.linspace(-.2,1,2401)[:-1],np.linspace(1,45,8801)])       # neutrino energy grid below the endpoint
WE=np.gradient(EPS)
def integ(rho,U,E0=0.):
    """R(U) = int_U K-spectrum * T(K,U); K=Q+E0-eps"""
    K=Q+E0-EPS; T=np.clip((K-U[:,None])/DE,0,1); return T@(rho*fermi(K)*WE)
if __name__=='__main__':
    out=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'katrin.out'),'w'); pr=lambda *a:(print(*a),print(*a,file=out))
    U=np.concatenate([Q-np.arange(40,0,-1.),Q-np.arange(.5,-.1,-.5),Q+np.array([5,15,30.])]); t=np.where(U>Q-14,3.,1.); t=np.where(U>Q,2.,t)*2e5   # s per step (illustrative)
    r0=integ(dos_mass(EPS,[0],[1]),U); A=100/r0[0]; bg=.14                                                     # ~100 cps at -40 eV; background 0.14 cps (KATRIN table, 2406.13516)
    def asimov_fit(rho,scale=1.,span=40):
        """fit A,E0,bg,m2 of the standard formula to noiseless data; m2<0 continued as eps*sqrt(eps^2-m2)"""
        k=U>=Q-span-.01; y=(A*integ(rho,U)+bg)*t; s=np.sqrt(y)
        def f(x): 
            rh=np.where(EPS>0,np.where(EPS**2>x[3],EPS*np.sqrt(np.maximum(EPS**2-x[3],0)),0),0); return (((A*(1+x[0])*integ(rh,U,x[1])+bg*(1+x[2]))*t-y)/s)[k]
        x,c,cov=lm(f,[0,0,0,-.01 if scale>0 else .01],[1e-3,5e-3,1e-2,2e-2],it=40,tol=1e-14); return x[3],np.sqrt(cov[3,3]),c
    pr('== effective m_beta^2 returned by a standard fit (E0, norm, background free) to noiseless theory spectra')
    for nm,d,mu,d31 in (('A NO',1e-2,0,2.509e-3),('B NO',1e-2,.1,2.509e-3),('A IO',1e-2,0,-2.482e-3),('large mu0^2, NO',1e-2,10.,2.509e-3),('large mu0^2, NO',1e-2,30.,2.509e-3)):
        m=Model('as',delta=d,mu02=mu,d31=d31); w=np.abs(m.U[0])**2; th=-2/(1+d)*(w@m.mp2)
        a=asimov_fit(dos_as(EPS,m.mp2,w,d)); b=asimov_fit(dos_as(EPS,m.mp2,w,d,False)); pr(f'   {nm:16s} d={d:g} mu0^2={mu:g}: formula {th:+.3e}  fit(pocket filled) {a[0]:+.3e} (chi2 {a[2]:.1e})  fit(pocket empty) {b[0]:+.3e} (chi2 {b[2]:.1e})  eV^2')
    pr(f'   statistical error on m^2 of this simplified set-up: {a[1]:.3f} eV^2 (illustrative; the real KATRIN error is +0.13/-0.15 eV^2)')
    pr('== KATRIN (2406.13516): m^2 = -0.14 +0.13 -0.15 eV^2')
    for nm,v in (('massless / benchmark A',-2.4e-5),('benchmark B',-1.0e-3),('mass, NO minimum',8.7e-3**2),('mass, IO minimum',.0495**2)): pr(f'   {nm:26s} m_beta^2={v:+.2e}: pull {(v+.14)/.13:+.3f} sigma')
    lim=.14+1.96*.15; pr(f'   approximate 95% lower limit m^2>{-lim:.2f} eV^2 gives delta*(mu0^2+...) < {lim:.2f} eV^2 (Gaussian extrapolation of the quoted error)')
    # difference between theory and massless rate, relative to statistical error needed
    m=Model('as',delta=1e-2,mu02=.1); w=np.abs(m.U[0])**2; pr(f'   statistics needed to see benchmark B at 1 sigma: sigma(m^2)=1e-3 eV^2, i.e. {0.14/1e-3:.0f} times smaller error than KATRIN has now')
