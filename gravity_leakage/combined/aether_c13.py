"""Step 2. Aether self-loop contribution to c13, own derivation (metric not quantised, c13=0 classically).
With c13=0:  c1[(Du)^2-D_a u^m D_m u^a] = (c1/2)F^2, a_m=u^a F_am.  For g=dt^2-gam_ij dx dx, u=dt, det gam const:
 L=(M^2 c14/2) sqrt(gam)[ |w'|^2 - t^2 F_ij F^ij/2 - l^2 (div w)^2 ],  l=s_L, t=s_T.  (No Christoffel symbols: exact in gam.)
STATIC gam(x): energies are l sqrt(lam) on exact 1-forms (= scalar Laplacian) and t sqrt(lam) on coexact 1-forms (Hodge). Heat coefficients of R:
   scalar 1/6 ; 1-form tr(R/6-Ric)=-1/2 ; coexact -1/2-1/6=-2/3.
SHEAR gam=exp(2 b(t)), tr b'=0: orthonormal frame W: L=1/2|W'+BW|^2 - W K W/2, B=b', K=t^2(k^2-kk)+l^2 kk, k'=-B k (physical k).
Graviton: L=(M^2/2) tr B^2 (1-c13) - gradient M^2.  Delta c13 = [Delta(M^2)_grad - Delta(M^2(1-c13))_kin]/M^2, unit L^2/(16pi^2)."""
import sympy as sp, numpy as np
l,t,k,T,x=sp.symbols('l t k T x',positive=True); R=sp.Rational
# angular averages for traceless symmetric B with tr B^2=1:  BLL^2: 2/15 ; |B_LT|^2 (sum over 2 T): 1/5 ; tr(B_TT^2)=1-2/5-2/15 ; (tr B_TT)^2=BLL^2
aLL,aLT=R(2,15),R(1,5); aTT=1-2*aLT-aLL
print('== A. proper-time (energy) regulator: independent check of calc_hidden')
# second order in B of Tr exp(-tau D), D=-d^2+B^2-B'+K(tau):  (4 pi T)^(-1/2){ -T tr B^2 e^-TK + T^2 int dx tr(B e^-TxK K' e^-T(1-x)K) - T^3/2 int x(1-x) tr(K' e^-TxK K' e^-T(1-x)K)}
# K'= d/dt[t^2 (k.k) 1+(l^2-t^2) kk], k'=-Bk : (k.k)'=-2k^2 BLL, (kk)'=-(Bk k+k Bk)
KLL,KTT,KLT=-2*l**2,-2*t**2,-(l**2-t**2)                 # in units k^2; multiply BLL, BLL, B_LT
A=sp.symbols('A',positive=True)
# each term: (coefficient, power of T, power n of k^2, x-weight g(x), stiffness: L,T or 'mix'=x l^2+(1-x)t^2)
terms=[(-(aLL+aLT),1,0,1,'L'),(-(aTT+aLT),1,0,1,'T'),
       (aLL*KLL,2,1,1,'L'),(-aLL*KTT,2,1,1,'T'),(2*aLT*KLT,2,1,1,'mix'),
       (-aLL*KLL**2/2/6,3,2,1,'L'),(-2*aLL*KTT**2/2/6,3,2,1,'T'),(-aLT*KLT**2,3,2,x*(1-x),'mix')]
def xint(F,g):       # int_0^1 dx g(x) F(A), A=t^2+x(l^2-t^2)
    xx=(A-t**2)/(l**2-t**2); e=sp.expand(sp.expand(g*1+0*x).subs(x,xx)*F) if g!=1 else F
    return sp.integrate(e,(A,t**2,l**2))/(l**2-t**2)
def val(F,g,s): return F.subs(A,l**2)*1 if s=='L' else F.subs(A,t**2) if s=='T' else xint(F,g)
heat=lambda n:sp.gamma(n+R(3,2))/2*A**(-n-R(3,2))/(2*sp.pi**2)/sp.sqrt(4*sp.pi)*16*sp.pi**2            # int d3k/(2pi)^3 k^(2n) e^(-T A k^2), T=1
tot=sp.factor(sp.simplify(sum(c*val(heat(n),g,s) for c,p,n,g,s in terms)))
sc=sp.simplify(-aLL*4/2/6*heat(2).subs(A,1)); print('scalar normalisation:',sc)
bk=sp.factor(sp.simplify(tot*R(1,6)/sc)); bg=R(1,6)/l-R(2,3)/t
print('beta_grad =',bg,'\nbeta_kin  =',bk)
bhid=-(20*l**4*t**2+36*l**4+15*l**3*t**3+36*l**3*t-5*l**2*t**4-24*l**2*t**2+21*l*t**3+21*t**4)/(30*l**3*t**3*(l+t))
print('beta_13 (mine) - beta_13 (calc_hidden) =',sp.simplify(sp.together(bg-bk-bhid)),flush=True)
print('== B. cut-off on wave number |k|<L, all frequencies')
# adiabatic vacuum Lagrangian: sum |M_n|^2/E_n with M=<n|V|0>+i<n|H0'|0>/E_n, V=-p Q A, Q_LT=2B_LT,Q_TL=0
LL=(aLL*R(9,4))/2/(2*l); TT=((aTT)+(-aLL)+aLL/2)/2/(2*t)      # sum_ij over T of |B_ij+delta_ij BLL/2|^2 = trBTT^2 + BLL trBTT + BLL^2/2
LT=aLT*l/(t*(l+t)); kin=sp.simplify(8*(LL+TT+LT)); grad=-2*(l/6-2*t/3)
print('kinetic:',sp.expand(kin),'  gradient:',grad)
c13K=sp.simplify(grad-kin); print('Delta c13 = L^2/(16pi^2M^2) x',sp.expand(grad),'- (',sp.apart(kin,l),')')
print('scalar field in the same scheme:',sp.simplify(-2*R(1,6)-8*aLL*R(1,4)/2/2),'(calc_hidden hand value: -16/40=',R(-16,40),')')
# same kinetic term from the trace of part A at fixed k: Gamma_E=-1/2 int dT/T (4 pi T)^(-1/2) T^p e^(-TA k^2) k^(2n)  (Schwinger = all frequencies)
fix=lambda p,n:-R(1,2)*sp.gamma(p-R(1,2))*A**(R(1,2)-p)/sp.sqrt(4*sp.pi)
k2=sp.simplify(8*sum(c*val(fix(p,n),g,s) for c,p,n,g,s in terms)); print('Hamiltonian minus Schwinger form of the kinetic term:',sp.simplify(k2-kin),flush=True)
M=2.4e18; fE=sp.lambdify((l,t),bhid); fK=sp.lambdify((l,t),c13K)
print('zero of the |k| result at t/l ->',[z for z in sp.solve(sp.limit(c13K.subs(t,x*l)/l,l,sp.oo),x)])
for nm,c2 in (('A',2.8e-4),('B',2.4e-3)):
    s=np.sqrt(c2/2e-7); print(nm,'s_L=%.1f'%s)
    for tt in (1.,3.,s/4,s): print('   s_T=%6.1f: energy cut-off %+.3f ; |k| cut-off %+.2f ; [calc_hidden upper estimate s_L^2 x beta = %.0f]   Dc13 at 1e11 GeV: %+.1e ; %+.1e'%(tt,fE(s,tt),fK(s,tt),s*s*fE(s,tt),fE(s,tt)*(1e11/M)**2/16/np.pi**2,fK(s,tt)*(1e11/M)**2/16/np.pi**2))
