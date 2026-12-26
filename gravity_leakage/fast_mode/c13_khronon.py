"""Khronon (u=grad T): one-loop Delta c13 from the single spin-0 mode, own derivation, metric not quantised, c13=0.
T=t+chi on ds^2=dt^2-gam_ij dx dx:  L=(M^2 c14/2) sqrt(gam)[ |d_i chi'|^2 - l^2 (Lap chi)^2 ],  l=s0.  There is NO transverse mode.
Phase-space measure: pi=M^2 c14 (-Lap)chi', so H=sum over modes of (p^2+w^2 q^2)/2 with w=l sqrt(lambda), lambda=spectrum of the scalar Laplacian.
Delta c13=[Delta(M^2)_grad-Delta(M^2(1-c13))_kin]/M^2 in units X0=L^2/(16 pi^2 M^2).
Shear: chi_k is one oscillator with m(t)=k(t)^2, w=l k(t), k'/k=-B_LL, k(t) physical wave number.  <B_LL^2>=2/15 tr B^2."""
import sympy as sp, numpy as np
from scipy.integrate import quad, solve_ivp
R=sp.Rational; l,t=sp.symbols('l t',positive=True)
def general(l,t): return -l/3+4*t/3-R(3,5)/l-R(12,5)/t+R(8,5)/(l+t)                  # |k| cut-off, general vector (Eq. k13k)
def energy(l,t): return 1/(6*l)-R(2,3)/t-(12*l**4+12*l**3*t-8*l**2*t**2+7*l*t**3+7*t**4)/(10*l**3*t**3*(l+t))
print('== 1. wave-number cut-off: adiabatic perturbation theory')
# |<2|d_t 0>|=(sqrt2/4)|d ln(m w)/dt|, m w ~ k^3 -> 3 B_LL sqrt2/4 ; Delta L=|..|^2/(2w) ; int d3k/(2pi)^3 1/k = 4 L^2/(16 pi^2) ; Delta L=(1/2)Delta(M^2(1-c13)) trB^2
kin=2*R(2,15)*(3*sp.sqrt(2)/4)**2/(2*l)*4; grad=-2*l*R(1,6); K=sp.simplify(grad-kin)
print('kinetic',sp.simplify(kin),' gradient',grad,' k13(khronon) =',sp.expand(K))
print('general vector minus khronon at large t:',sp.series((general(l,t)-K).subs(t,1/sp.Symbol('x',positive=True)),sp.Symbol('x',positive=True),0,2),' -> diverges as 4t/3: the limit c1->oo is NOT the khronon with this cut-off')
print('== 2. same kinetic term from exact numerical evolution of one oscillator (no perturbation theory)')
# L=m(q'^2-w^2 q^2)/2 ; ground-state effective Lagrangian from the Ermakov/phase: width eq. m=k^2,w=lk, k=exp(-b(t)), b=eps sin(Om t)
def num(lv,eps=.05,Om=.1):
    # exact vacuum phase: X=sqrt(m)|f| obeys X''+(l^2k^2-k''/k)X=1/X^3, S_eff=-(1/2)int dt/X^2 ; k=exp(-b), b=eps sin(Om t) sin^4(pi t/TT)
    tt=sp.Symbol('tt'); TT=2*np.pi/Om*4; b=eps*sp.sin(Om*tt)*sp.sin(sp.pi*tt/TT)**4; b0,b1,b2=[sp.lambdify(tt,sp.diff(b,tt,n),'numpy') for n in (0,1,2)]
    f=lambda T,y:[y[1],1/y[0]**3-(lv**2*np.exp(-2*b0(T))-(b1(T)**2-b2(T)))*y[0],1/y[0]**2-lv*np.exp(-b0(T)),b1(T)**2]
    y=solve_ivp(f,(0,TT),[lv**-.5,0,0,0],method='DOP853',rtol=1e-12,atol=1e-14,max_step=.5/lv).y[:,-1]; return -.5*y[2]/y[3]
for lv in (1.,3.): print('  l=%g: numerical %.6f, %.6f (slower) ; formula 9/(16 l) = %.6f'%(lv,num(lv),num(lv,Om=.05),9/16/lv))
print('== 3. energy (proper-time) cut-off; X=sqrt(m)q has the Euclidean operator D=-d_t^2+l^2 k^2+k\'\'/k ; heat kernel to order B^2')
# k''/k=(ln k)''+((ln k)')^2 -> <B_LL^2> per B^2 after dropping the total derivative: but e^{-T l^2k^2} multiplies it, so integrate by parts:
# (ln k)''=-B_LL', d_t e^{-T l^2 k^2}=2T l^2 k^2 B_LL e^{..}  =>  int(-B_LL')e = +int 2 T l^2 k^2 B_LL^2 e
T,k=sp.symbols('T k',positive=True); a=R(2,15); A=l*l*k*k
t1=-T*a*(1+2*T*A)                                   # -T*(k''/k)
# K-part: tau-dependence of A: standard  -T^3/12 (dA/dt)^2 (after integration by parts) , dA/dt=-2 A B_LL
t2=-T**3/12*4*A**2*a
F=sp.integrate(sp.expand((t1+t2)*sp.exp(-T*A)*k**2),(k,0,sp.oo))/(2*sp.pi**2)/sp.sqrt(4*sp.pi*T)
# Gamma_E=-(1/2)int dT/T K ; graviton S_E=(1/2)M^2 trB^2 ; int_{1/L^2} dT/T T^-1 = L^2 ; units L^2/16pi^2
bk=sp.simplify(-F*T*16*sp.pi**2); 
print('  beta_kin =',bk,' ; beta_grad = 1/(6 l)'); EK=sp.simplify(1/(6*l)-bk); print('  k13(khronon, energy cut-off) =',EK,' ; limit t->oo of the general vector formula =',sp.simplify(sp.limit(energy(l,t),t,sp.oo)),' ; difference',sp.simplify(EK-sp.limit(energy(l,t),t,sp.oo)))
print('== 4. gradient part checked on S^3 (radius 1): scalar lam=n(n+2), deg (n+1)^2 ; coexact lam=(n+1)^2, deg 2n(n+2)')
def s3(spec,L,s):
    n=np.arange(1,40*L); lam,dg=spec(n); q=np.sqrt(lam); return .5*(dg*q*np.exp(-(q/L)**s)).sum()
for nm,spec,a_ in (('scalar',lambda n:(n*(n+2.),(n+1.)**2),1/6),('coexact',lambda n:((n+1.)**2,2*n*(n+2.)),-2/3)):
    for s in (2,4):
        o=[]; Ls=(60,120)
        for L in Ls: o.append(s3(spec,L,s))
        c2=(16*o[0]-o[1])/(16*Ls[0]**2-Ls[1]**2); I=quad(lambda x:x*np.exp(-x**s),0,np.inf)[0]   # E=v a R V L^2/(16 pi^2), L^2=2I, R=6, V=2pi^2
        print('  %-8s profile exp(-x^%d): a = %.5f (expected %.5f)'%(nm,s,c2/(2*I)*16*np.pi**2/(6*2*np.pi**2),a_))
