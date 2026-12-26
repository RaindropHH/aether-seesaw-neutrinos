import numpy as np
rng=np.random.default_rng(1)
GF=1.1664e-23; d31=2.509e-3; hc=1.97327e-7; hs=6.582e-16; Gpc=3.0857e25
# A. sign kappa=-c<0 : nu -> chi nu_b nubar_b. collinear phase space
# |M|^2 = 32 GF^2 th2(k)(p.k3)(k1.k2), th2=d31/(2 c x1^2 p^2)
N=4_000_000
def I():
    x=rng.dirichlet([1,1,1],N); x1,x2,x3=x.T   # area of simplex 1/2
    # units: Q=2c x1 p^2 ; S=K^2/(x1(1-x1)) + q^2(1-x1)/(x2x3)
    f=rng.random(N); Q=2*x1            # in units c p^2
    K2=f*Q*x1*(1-x1); q2=(1-f)*Q*x2*x3/(1-x1)
    # int d2K d2q delta(Q-S) = pi^2 * J * Q * int df (times azimuth average)
    J=x1*(1-x1)*x2*x3/(1-x1)
    ph=2*np.pi*rng.random(N); K=np.sqrt(K2);q=np.sqrt(q2)
    r3=x3/(1-x1); r2=x2/(1-x1)
    k3sq=(r3*K)**2+q2-2*r3*K*q*np.cos(ph)
    pk3=k3sq/(2*x3)
    # k1=-K, k2=r2K+q
    dx=-K/x1-(r2*K+q*np.cos(ph))/x2; dy=-(q*np.sin(ph))/x2
    k12=x1*x2/2*(dx**2+dy**2)
    M=32*pk3*k12/(2*x1**2)            # * GF^2 c^2 p^4 * d31/(c p^2)
    w=0.5*np.pi**2*J*Q*M/(x1*x2*x3)   # Q,J carry c p^2 once
    val=w*(2*np.pi)**-5/8
    return val.mean(),val.std()/N**.5
C,e=I(); print(f"A. Gamma(nu->chi nu nubar, one distinct flavour) = {C:.3e}(+-{e:.0e}) GF^2 d31 c^2 p^3")
for E,L,n in ((1e14,1e3,'100 TeV,1Gpc'),(6e15,1e3,'6 PeV,1 Gpc'),(2.2e17,1e3,'220 PeV,1Gpc')):
    c=np.sqrt(hc/Gpc/(C*2*GF**2*d31*E**3)); print(f"   {n}: need c=|kappa| < {c:.1e} (2 flavours)")
c0=1; print("   decay length c=1, 1 PeV: %.1e m"%(hc/(2*C*GF**2*d31*1e45)))
# B. N_eff: static-approx active->chi production, both signs. p=3.15T
def geff(T): 
    return np.interp(np.log10(T),[5,6,7,8,8.3,9,9.7,10.5,11],[10.75,10.75,10.75,17,50,70,80,90,100])
Mpl=1.22e28
def dN(kap,B=22.,m2=d31):
    T=np.geomspace(1e6,8e10,6000);p=3.15*T
    GW=0.92*1.27*GF**2*p*T**4*np.where(T>1e8,3,1)
    GW=np.minimum(GW,1e-2*T)
    H=1.66*np.sqrt(geff(T))*T**2/Mpl
    Vt=-B*GF**2*p*T**4
    De=kap*p-Vt                        # chi - nu detuning
    a2=abs(kap)*m2/2
    P=2*a2/(De**2+4*a2+(GW/2)**2)      # <P>=1/2 sin^2 2theta_M w/ damping
    R=GW/2*P*2/H /1.0
    dil=(10.75/geff(T))**(4/3)
    f=0
    lt=np.log(T)
    y=0.0
    for i in range(len(T)-1,0,-1):
        y=y+(1-y)*(1-np.exp(-R[i]*(lt[i]-lt[i-1])))
        y=y*(geff(T[i])/geff(T[i-1]))**(-0) 
        if i>1: y*= (geff(T[i-1])/geff(T[i]))**(4/3)
    return y
print("B. order-of-magnitude Delta N_eff per chi species (kappa>0 | kappa<0)")
for k in (1e-14,1e-13,1e-12,1e-11,1e-10,1e-9,1e-8,1e-6): print(f"   |kappa|={k:.0e}  {dN(k):.1e} | {dN(-k):.1e}   (B=80: {dN(k,80):.1e} | {dN(-k,80):.1e})")
# C. supernova core resonance kappa p = V
for rho,E in ((3e14,1e7),(3e14,3e7),(3e14,1e8),(1e12,1.5e7)):
    V=7.63e-14*rho*0.35; k=V/E; a2=k*d31/2
    R=1e4/hc; gam=4*a2/(V/R)
    print(f"C. rho={rho:.0e} E={E/1e6:.0f}MeV V={V:.2g} eV resonance at |kappa|={k:.1e}; LZ gamma~{gam:.1g}")
# D. radiative c_L in active doublet: dv = 2 y^2/(16pi^2) ln(L/mu), y^2=kappa d31/v^2
v=246e9
for ln in (1,32):
    A=2*d31/v**2/(16*np.pi**2)*ln; print(f"D. log={ln}: dc_L = {A:.1e}*kappa ; IceCube c4<2e-31 -> kappa<{2e-31/A:.1e}; if aligned, ratio of E- to 1/E-term at 10TeV = {A*2*1e26/d31:.1e} kappa")
# E. cosmology: energy per relic nu, lower branch, p0=3.15*1.95K
T0=1.676e-4;p=3.15*T0
for k in (1e-6,1e-4,1e-2,1.):
    s=0
    for m2 in (d31,d31-7.5e-5):
        a=np.sqrt(k*m2/2); E=((2+k)*p-np.sqrt((k*p)**2+4*a*a))/2; s+=E-p
    print(f"E. kappa={k:.0e}: sum(E-p) today = {s:.2e} eV   (standard NO min: +0.0587 rest energy)")
