"""Largest reheating temperature that keeps S out of equilibrium, from freeze-in rates of rates.py.  GeV units.
z = rho_S/rho_S(eq).  dz/dlnT = -(Q/(H rho_eq))(1-z^2), Q/(H rho_eq)=k T^m -> z=tanh(k T_RH^m/m) for instant reheating.
Delta N_eff = N_S z (10.75/106.75)^(4/3).  'thermal' = event rate per equilibrium S equals H at T_RH.
Also: reheating by a decaying oscillating field (matter domination first), solved numerically."""
import numpy as np
from math import pi
from scipy.special import zeta
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from rates import R6,R8,Rg,tot
M=2.435e18; gs=106.75; r=10.75/gs; dN1=r**(4/3); H1=(pi**2*gs/90)**.5/M; neq=2*.75*zeta(3)/pi**2; req=2*7/8*pi**2/30     # per Weyl species, S+Sbar
print('Delta N_eff per S species %.4f ; two (A) %.4f ; three (B) %.4f ; n_S/n_nu = %.4f ; T_S/T_nu = %.4f'%(dN1,2*dN1,3*dN1,r,r**(1/3)))
print('H = %.3f T^2/M'%(H1*M))
ops={'dim6: S current x all SM fermions':(tuple(R6['fermion']),3,2),'dim6: S current x one Weyl field':(tuple(v/45 for v in R6['fermion']),3,2),'dim6: S current x Higgs current':(tuple(R6['scalar']),3,2),'dim8: T_S.T_SM':(tot(R8),7,4)}
def kT(RQ,C,L,n): return RQ[1]*C**2/L**(2*n)/(H1*req)       # coefficient of T^m
def Tz(z,RQ,m,n,C,L): return (np.arctanh(z)*m/kT(RQ,C,L,n))**(1/m)
def Tth(RQ,m,n,C,L): return (1/(2*RQ[0]*C**2/L**(2*n)/(neq*H1)))**(1/m)
C0={'1':1.,'delta=.01':1e-2,'1/16pi^2':1/(16*pi**2),'delta/16pi^2':1e-2/(16*pi**2)}
Ls=[1e9,3e9,1e10,2e10,5e10,1e11,3e11,1e12]
if __name__=='__main__':
    for N,name in ((3,'three S (B)'),(2,'two S (A)')):
        for nm,(RQ,m,n) in ops.items():
            if N==2 and 'all' not in nm and 'dim8' not in nm: continue
            print('\n%s ; %s : T_RH[GeV] for Delta N_eff=.05 | thermalisation. * = above Lambda/10 (contact form not reliable), ** = above Lambda'%(nm,name)); print('  Lambda     '+''.join('%-24s'%c for c in C0))
            for L in Ls:
                o='  %.0e    '%L
                for c in C0.values():
                    a,b=Tz(.05/(N*dN1),RQ,m,n,c,L),Tth(RQ,m,n,c,L); f=lambda t:'%.1e%s'%(t,'**' if t>L else '*' if t>L/10 else ''); o+='%-24s'%(f(a)+' | '+f(b))
                print(o)
    print('\nscaling: dim 6 T ~ (Lambda^4/C^2)^(1/3), dim 8 T ~ (Lambda^8/C^2)^(1/7)')
    print('\ncoefficient C below which Delta N_eff<.05 for every T_RH up to x Lambda (three S)')
    for nm,(RQ,m,n) in ops.items(): print('  %-36s'%nm,'  '.join('Lambda=%.0e: %.1e (x=1), %.1e (x=.1)'%(L,*[(np.arctanh(.05/(3*dN1))*m/kT(RQ,1.,L,n)/(x*L)**m)**.5 for x in (1,.1)]) for L in (1e9,2e10,5e10,1e12)))
    print('\nsequestering: contact term C/L^2 S-current x psi-current gives the matter field a speed shift ~ C^2 delta/(16pi^2)^2 (two loops); T_S.T_psi: ~ C delta/16pi^2 (one loop). Order of magnitude, O(1) factor unknown')
    # 5.1e-6: flavour entry over eta/24 X0 in gravity_leakage.tex, Table 'size' and Eq. (eta), Lambda=1e10 (6.4e-30/1.25e-24 for A, 5.6e-29/1.10e-23 for B)
    k2=.01/(16*pi**2)**2; k1=.01/(16*pi**2); print('  C=1: dim 6 %.1e , dim 8 %.1e'%(k2,k1))
    for nm,l in (('photon-electron 6e-21',6e-21),('electron-photon 3e-20',3e-20),('flavour: Higgs-lepton 1.5e-28/5.1e-6',1.5e-28/5.1e-6),('T_S.T_SM equal for all SM fields: speed of gravity 1.4e-15 (dim 8 column)',1.4e-15)): print('  limit %-40s C(dim6)<%.1e  C(dim8)<%.1e'%(nm,(l/k2)**.5,l/k1))
    for c6,c8 in ((2.7e-7,4.7e-16),(1.2e-7,9.5e-17),(8.6e-9,2.2e-11)):
        print('  with these C: T_RH(.05) at Lambda=2e10, dim 6 all fermions (C=%.1e) %.1e ; dim 8 (C=%.1e) %.1e'%(c6,Tz(.05/(3*dN1),*ops['dim6: S current x all SM fermions'],c6,2e10),c8,Tz(.05/(3*dN1),*ops['dim8: T_S.T_SM'],c8,2e10)))
    print('\nmediator of mass Lambda on shell (T_RH>=Lambda), vector coupled with g_SM to 45 Weyl fields: inverse-decay rate Gamma(X->SM)=45 g^2 L/24pi equals H(L) at g_SM = '+', '.join('%.1e (L=%.0e)'%((H1*L*L/(45*L/(24*pi)))**.5,L) for L in (1e9,2e10,5e10,1e12)))
    RQ=tot(Rg); k=RQ[1]/M**4/(H1*req); print('\ngraviton exchange: Delta N_eff(three S) = %.2e (T_RH/1e15 GeV)^3 ; T_RH for .05: %.1e GeV ; thermal %.1e GeV'%(3*dN1*k*1e45/3,(np.arctanh(.05/(3*dN1))*3/k)**(1/3),(neq*H1/(2*RQ[0]/M**4))**(1/3)))
    V=(1.5*pi**2*2.1e-9*.036)**.25*M; print('   largest T after inflation: V^(1/4)<%.2e GeV for r<.036, A_s=2.1e-9 -> T<%.1e GeV'%(V,(30*V**4/(pi**2*gs))**.25))
    for t in (1e10,1e12,1e14,6e15): print('   T_RH=%.0e: Delta N_eff = %.1e'%(t,3*dN1*np.tanh(k*t**3/3)))
    # decaying matter: rho_phi, rho_R, rho_S ; Gamma=H(T_RH) definition: rho_R(T_RH) with Gamma=H1*T_RH^2 ; start at H=1e6 Gamma
    def md(kc,m,TR,x0=1e6):
        G=H1*TR**2; c=pi**2*gs/30
        def f(N,y):
            ph,R,z=np.exp(min(y[0],600)),np.exp(min(y[1],600)),np.clip(y[2],0,1); H=((ph+R)/3)**.5/M; T=(R/c)**.25
            dlR=-4+G*ph/(H*R); return [-3-G/H,dlR,min(kc*T**m*(H1*T*T/H),300.)*(1-z*z)-z*(4+dlR)]   # z=rho_S/rho_eq(T): rho_S redshifts as a^-4, rho_eq as rho_R
        H0=x0*G; p0=3*M**2*H0**2; s=solve_ivp(f,(0,np.log(x0)*2/3+5),[np.log(p0),np.log(p0*1e-6),0.],method='LSODA',rtol=1e-6,atol=1e-8,max_step=.1); return s.y[2,-1]
    print('\nreheating by perturbative decay, Gamma=H1 T_RH^2 (T_max/T_RH ~ (H_i/Gamma)^(1/4)), Lambda=2e10, C=1: T_RH for Delta N_eff=.05, against instant reheating')
    for nm,(RQ,m,n) in ops.items():
        k=kT(RQ,1.,2e10,n); t0=Tz(.05/(3*dN1),RQ,m,n,1.,2e10); o=[]
        for x0 in (1e2,1e4,1e8): o.append(brentq(lambda l:md(k,m,np.exp(l),x0)-.05/(3*dN1),np.log(t0/8),np.log(t0*4),xtol=1e-3))
        print('  %-36s instant %.2e ; decay '%(nm,t0),', '.join('%.2e (H_i/Gamma=%.0e)'%(np.exp(q),x) for q,x in zip(o,(1e2,1e4,1e8))))
    print('\nenergy fraction B of the inflaton going into S directly: Delta N_eff = %.2f B/(1-B); <.05 needs B<%.3f, .14 needs B=%.3f'%(gs/1.75*dN1,.05/(gs/1.75*dN1+.05),.1408/(gs/1.75*dN1+.1408)))
    print('H at T=1e10 GeV: %.1f GeV'%(H1*1e20))
