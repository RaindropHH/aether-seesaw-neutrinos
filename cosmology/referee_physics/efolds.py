"""own WKB count of vector-mode e-folds: c1 k^2 + c14 s^2 k^2 + 3 c2 (H^2-H') = K [W0 + sum(-f0' q^2 w^2/v)*A(s/v)], A=int_0^1 dmu (1-mu^2)mu^2/(s^2/v^2+mu^2) (->2/3*1/2.. norm so A(0)=int(1-mu^2)=2/3; times 1/2 =1/3). growth rate per conformal time = s k. density units: 3M^2 (100km/s/Mpc)^2"""
import numpy as np, sys
from vecbound import *
from scipy.optimize import brentq
h2=.68791**2; c=299792.458; H100=100/c
A0=lambda r:(1+r*r)*(1-r*np.arctan(1/r))-1/3. if r>0 else 2/3.        # int_0^1 (1-mu^2)mu^2/(r^2+mu^2) dmu
def chk():
    m,w=np.polynomial.legendre.leggauss(400); m=.5*(m+1); w=.5*w
    return [(r,A0(r),(w*(1-m*m)*m*m/(r*r+m*m)).sum()) for r in (.05,.5,3.)]
print('kernel check',chk())
mB=np.sqrt(.005*(.1+2.509e-3-np.array([0,7.388e-5,2.509e-3])))/T0; mA=np.sqrt(.005*(2.509e-3-np.array([0,7.388e-5,2.509e-3])))/T0
def tab(ms,x):
    a=np.exp(x); rho=P=W0=0; G=[]
    for mi in ms:
        p=y/a; e,v=disp(p,mi,.01); w=1-v*e/p; rho+=ONU*(WT*a*e).sum()/a**4; P+=ONU*(WT*y*v).sum()/3/a**4; W0+=-ONU*(fp*y*a*e*w).sum()/3/a**4; G.append((-ONU*fp*y*y*w*w/v/a**4,v))
    m=(.0222602+.1181326)/a**3+4/3*0; g=1; om=(.0222602+.1181326)/a**3+OG/a**4+rho; ol=h2-(.0222602+.1181326)-OG-0
    return a,om,(.0222602+.1181326)/a**3+4/3*OG/a**4+rho+P,W0,G
xs=np.linspace(np.log(1/4000),0,700); 
def N(ms,c2,c1,c14,k):
    g=1+1.5*c2; T=[tab(ms,x) for x in xs]; OL=g*h2-T[-1][1]; s0=0
    for (a,om,rp,W0,G) in T:
        H=a*H100*np.sqrt((om+OL)/g)
        if k<H: continue
        K=3*a*a*H100**2; X=1.5*a*a*H100**2*rp/g
        F=lambda s:K*(W0+sum((q*np.array([A0(s/vv) for vv in np.unique(np.round(v,6))]).mean()/2).sum() for q,v in G))-3*c2*X-c1*k*k-c14*s*s*k*k
        if F(1e-6)<=0: continue
        s=30. if F(30.)>0 else brentq(F,1e-6,30.,xtol=1e-6); s0+=s*k/H*(xs[1]-xs[0])
    return s0
for n,ms,c2,c1,c14,k in (('B',mB,2.470e-3,2e-7,2e-7,.07),('B',mB,2.470e-3,3.5e-4,0,.003),('B',mB,2.470e-3,3.5e-4,0,.002),('B',mB,2.470e-3,3.5e-4,0,.0015),('B',mB,2.470e-3,3.5e-4,0,.001),('B',mB,2.470e-3,1e-4,0,.004),('B',mB,3.45e-3,2e-7,2e-7,.07),('B',mB,3.0e-3,2e-7,2e-7,.07),('A',mA,2.803e-4,2e-7,2e-7,.02),('A',mA,2.803e-4,2e-7,2e-7,.03)):
    print(n,c2,c1,c14,'k=%g'%k,'e-folds %.2f'%N(ms,c2,c1,c14,k),flush=True)
