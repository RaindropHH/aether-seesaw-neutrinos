"""Amplitudes and thermal rates for SM SM -> S Sbar.  Massless particles, tree level, explicit spinors; S speed 1 inside the matrix elements (error O(delta)).
Output: |M|^2 averaged over angle, then event rate R and energy rate Q with Fermi/Bose distributions for the initial state (no final-state blocking).
Operators, for ONE hidden Weyl field S:  dim 6  C/L^2 (Sbar g^mu S) J_mu ;  dim 8  C/L^4 T_S^{mu nu} T^SM_{mu nu} ;  graviton: C/L^4 -> 1/(M^2 s)."""
import numpy as np
from scipy.special import zeta
from math import gamma,pi
g=np.diag([1.,-1,-1,-1]); s0=np.eye(2,dtype=complex); sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.+0j,-1])
SB=[s0,-sx,-sy,-sz]   # sigmabar^mu
def chi(th,ph,h):     # unit helicity spinors, sigma.n chi = h chi
    return np.array([np.cos(th/2),np.exp(1j*ph)*np.sin(th/2)]) if h>0 else np.array([-np.exp(-1j*ph)*np.sin(th/2),np.cos(th/2)])
def ang(p): r=np.linalg.norm(p[1:]); return np.arccos(np.clip(p[3]/r,-1,1)),np.arctan2(p[2],p[1])
def uL(p): return np.sqrt(2*p[0])*chi(*ang(p),-1)     # left-handed particle of momentum p; antiparticle spinor v_L(p) is the same function
def cur(a,b): return np.array([a.conj()@S@b for S in SB])   # <..| psibar g^mu P_L psi |..>
def pair(E,th,ph):
    n=np.array([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)]); return np.r_[E,E*n],np.r_[E,-E*n]
def T_f(p,q):   # psi(p) psibar(q) -> vacuum, T^{mu nu}=(i/4)(psibar g^mu <-> d^nu psi + mu<->nu)
    J=cur(uL(q),uL(p)); d=p-q; return .25*(np.outer(J,d)+np.outer(d,J)),J
def pol(p,h): 
    th,ph=ang(p); e1=np.array([0,np.cos(th)*np.cos(ph),np.cos(th)*np.sin(ph),-np.sin(th)]); e2=np.array([0,-np.sin(ph),np.cos(ph),0.]); return (e1+1j*h*e2)/2**.5
def T_v(p,q,h1,h2):
    a,b=pol(p,h1),pol(q,h2); F=np.outer(p,a)-np.outer(a,p); G=np.outer(q,b)-np.outer(b,q)   # F^{mu nu} up to -i each
    X=F@g@G.T; X=X+X.T     # -(F^{mu l}G^nu_l + ..): sign irrelevant
    return -X            # trace part drops against the traceless T_S
def T_s(p,q): return -(np.outer(p,q)+np.outer(q,p)).astype(complex)   # complex scalar, phi phi* -> vacuum
E=.5; s=1.; x,w=np.polynomial.legendre.leggauss(24); ph=.7
PH=np.arange(12)*2*pi/12+.1
def avg(f): return sum(wi*f(*pair(E,np.arccos(xi),ph)) for xi,wi in zip(x,w) for ph in PH)/2/len(PH)
k1,k2=pair(E,.3,1.1); lo=lambda A:g@A@g
Tin={'fermion':[T_f(k1,k2)[0]],'vector':[T_v(k1,k2,a,b) for a in(1,-1) for b in(1,-1)],'scalar':[T_s(k1,k2)]}; Jin={'fermion':[T_f(k1,k2)[1]],'scalar':[(k1-k2).astype(complex)]}
a8={n:avg(lambda p,q:sum(abs(np.sum(lo(T)*T_f(p,q)[0].conj()))**2 for T in Ts)) for n,Ts in Tin.items()}
a6={n:avg(lambda p,q:sum(abs(J@g@T_f(p,q)[1].conj())**2 for J in Js)) for n,Js in Jin.items()}
a8s={n:avg(lambda p,q:sum(abs(np.sum(lo(T)*T_s(p,q)))**2 for T in Ts)) for n,Ts in Tin.items()}  # scalar final state, for the check
# number of initial states: complex scalars 2, Weyl 45, vectors 12 (identical particles: 1/2 in the initial phase space; helicity sum runs over both orders)
Nst={'scalar':2,'fermion':45,'vector':12*.5}
I=lambda n,st:gamma(n+1)*zeta(n+1)*(1-2.**-n if st=='F' else 1)      # int x^n/(e^x+-1)
st={'scalar':'B','fermion':'F','vector':'B'}
def RQ(a,n,sp):   # <|M|^2>=a s^n  (coefficient of coupling^2 T^(2n+4)): event rate and energy rate (coefficient of T^(2n+5))
    ca=2.**n*2**(n+1)/(n+1)/2*1.            # <s^n>/(E1E2)^n , s=2E1E2(1-c): average of (1-c)^n = 2^n/(n+1)
    ca=2.**n*2.**n/(n+1); A=lambda m:I(m+1,st[sp])/(4*pi**2)
    return a*ca*A(n)**2/(8*pi)*Nst[sp], a*ca*2*A(n)*A(n+1)/(8*pi)*Nst[sp]
R6={n:RQ(a6[n],2,n) for n in a6}; R8={n:RQ(a8[n],4,n) for n in a8}; Rg={n:RQ(a8[n],2,n) for n in a8}
tot=lambda R:tuple(sum(v[i] for v in R.values()) for i in (0,1))
if __name__=='__main__':
    print('angle-averaged |M|^2 / s^2 (dim 6, C=L=1):',a6,' analytic 4/3, 2/3'); print('angle-averaged |M|^2 / s^4 (T.T contact):',a8,' expected from the spin-2 widths m^3/(320 pi, 80 pi, 480 pi)L^2 of a Weyl pair, vector pair, complex scalar: .0125, .1, .00833')
    print('event rate R / T^8 , energy rate Q / T^9, one S species, summed over the SM:'); print(' dim 6',{k:('%.3e'%v[0],'%.3e'%v[1]) for k,v in R6.items()}); print(' graviton (1/M^4)',{k:('%.3e'%v[0],'%.3e'%v[1]) for k,v in Rg.items()}); print(' dim 8 (R/T^12)',{k:('%.3e'%v[0],'%.3e'%v[1]) for k,v in R8.items()})
    r=sum(RQ(a8s[n],4,n)[0] for n in a8s); r2=sum(RQ(a8s[n],2,n)[0] for n in a8s)
    print('CHECK against arXiv:1803.01866 App. (scalar final state, spin-2 with T.T/(L^2 m^2)): R/T^12 mine (complex scalar) %.4g , theirs 205511 pi^7/57153600=%.4g, ratio %.3f'%(r,205511*pi**7/57153600,205511*pi**7/57153600/r))
    print('  light mediator, R/T^8: mine %.4g, theirs 11351 pi^3/124416000=%.4g, ratio %.3f . Same powers of T; their coefficients are 7-8 times smaller (conventions for state sums not traced; it would raise the dim-8 T_RH by 8^(1/7)=1.35). My normalisation rests on the width check above; ratio of ratios %.3f'%(r2,11351*pi**3/124416000,11351*pi**3/124416000/r2,(205511*pi**7/57153600/r)/(11351*pi**3/124416000/r2)))
