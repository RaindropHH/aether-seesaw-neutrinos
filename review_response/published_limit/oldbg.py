"""background of Horava gravity as in EFTCAMB (H^2 = F [8piG/3 rho + H0^2 (OmDE-1+1/F)], F=G_c/G_N=(2-eta)/(2+3 lam)), CosmoMC's theta_MC, H0 from theta_MC, distances. lam=lambda-1=c2"""
import numpy as np
c=299792.458; T0=2.7255; Gg=2.47282e-5   # omega_gamma h^2 for 2.7255 K
from functools import lru_cache
GL=lru_cache(None)(np.polynomial.legendre.leggauss)
xq,wq=np.polynomial.laguerre.laggauss(24)
def nuint(y):   # rho_nu(m)/rho_nu(0), y=m/(k T_nu) a; Fermi-Dirac
    y=np.atleast_1d(y); f=wq*np.exp(xq)/(np.exp(xq)+1)*xq**2; return (f*np.sqrt(xq**2+y[...,None]**2)).sum(-1)/(f*xq).sum()
def setup(ob,oc,mnu,neff=3.046):
    og=Gg; onu1=7/8*(4/11)**(4/3)*og*neff/3; Tnu=T0*(4/11)**(1/3)*(neff/3)**.25*8.617333e-5   # 3 equal neutrinos carrying N_eff
    return og,onu1,Tnu
class BG:
    def __init__(s,H0,ob,oc,lam=0.,eta=0.,mnu=0.,neff=3.046):
        s.H0,s.ob,s.oc=H0,ob,oc; h2=(H0/100)**2; s.F=(2-eta)/(2+3*lam); s.og,s.on1,s.T=setup(ob,oc,mnu,neff); s.y=mnu/3/s.T
        s.onu=3*s.on1*(nuint(s.y)[0] if mnu>0 else 1.); s.om=ob+oc+(s.onu if mnu>0 else 0); s.h2=h2
        s.L=h2/s.F-(ob+oc+s.og+s.onu)
    def E2(s,a):   # H^2/(100)^2
        n=3*s.on1*(nuint(s.y*a) if s.y>0 else 1.); return s.F*((s.ob+s.oc)/a**3+(s.og+n)/a**4+s.L)
    def dtda(s,a): return c/100/np.sqrt(s.E2(a))/a**2   # dtau/da in Mpc
    def DM(s,a0,n=400):
        x,w=GL(n); u=np.sqrt(a0)+(1-np.sqrt(a0))*(x+1)/2; return (s.dtda(u**2)*2*u*w).sum()*(1-np.sqrt(a0))/2
    def rs(s,a1,n=200):
        x,w=GL(n); q=np.sqrt(1e-8); u=q+(np.sqrt(a1)-q)*(x+1)/2; a=u**2; return (s.dtda(a)*2*u*w/np.sqrt(3*(1+3e4*a*s.ob))).sum()*(np.sqrt(a1)-q)/2
    def thMC(s):
        zs=1048*(1+.00124*s.ob**-.738)*(1+(.0783*s.ob**-.238/(1+39.5*s.ob**.763))*(s.ob+s.oc)**(.560/(1+21.1*s.ob**1.81))); a=1/(1+zs); return 100*s.rs(a)/s.DM(a)   # CosmoMC form: cs with 3e4 a omega_b
def H0of(th,ob,oc,lam=0.,eta=0.,mnu=0.):
    lo,hi=45.,95.
    from scipy.optimize import brentq
    f=lambda H:BG(H,ob,oc,lam,eta,mnu).thMC()-th
    return brentq(f,lo,hi,xtol=1e-4)
if __name__=='__main__':
    print('Planck 2018 base LCDM check: H0(100thMC=1.04092,.02237,.1200,mnu=.06) =',H0of(1.04092,.02237,.12,mnu=.06),'(67.36 published)')
    print('massless',H0of(1.04092,.02237,.12)); print(BG(70,.0226,.112).DM(1/1090.),BG(70,.0226,.112,.004,.01).F)
