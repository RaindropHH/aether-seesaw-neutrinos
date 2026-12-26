"""Direct one-loop check of the Yukawa part of the speed RGEs (Euclid, first order in c).
Convention: every species has E=(1-c_X)p, i.e. fermion kinetic (1+c)g0 p0+g.p ; scalar (1+2c)p0^2+p^2."""
import sympy as sp
from sympy import Rational as R
cf,cs,cg,lam=sp.symbols('cf cs cg lam'); n=sp.symbols('n0:4'); p=sp.symbols('p0:4')
def dfac(m):
    o=1
    while m>1:o*=m;m-=2
    return o
def avg(e):   # average over unit S^3
    P=sp.Poly(sp.expand(e),*n); o=0
    for m,co in P.terms():
        if any(a%2 for a in m): continue
        N=sum(m); num=1
        for a in m:num*=dfac(a-1)
        den=1
        for j in range(N//2): den*=(4+2*j)
        o+=co*R(num,den)
    return sp.expand(o)
def first(e):  # linear order in c's
    e=sp.expand(e); s=sp.Symbol('s'); e=sp.expand(e.subs({cf:s*cf,cs:s*cs,cg:s*cg}))
    return e.coeff(s,0)+e.coeff(s,1)
# --- fermion self energy: Int kslash_hat/khat^2 * 1/D(p-k); log term linear in p; k=|k| n
nn=sum(a*a for a in n)
kh=[(1+cf)*n[0]]+list(n[1:]);  ikh2=1-2*cf*n[0]**2         # 1/khat^2 on unit sphere, 1st order
iDs=1-2*cs*n[0]**2                                          # 1/D(k)
lin=2*((1+2*cs)*n[0]*p[0]+sum(n[i]*p[i] for i in (1,2,3)))  # -(D(p-k)-D(k)) linear in p
a=[]
for mu in range(4):
    e=first(avg(first(kh[mu]*ikh2*iDs*iDs*lin))); a.append(sp.simplify(e.coeff(p[mu],1)))
norm=a[1].subs({cf:0,cs:0}); d=sp.expand((a[0]-a[1])/norm)
print('fermion: LI coefficient',norm,'(gives Y^2/16pi^2 ln(L/mu) pslash);  a0-as =',d,'=> dc_psi/dlnmu = Y^2/16pi^2 [c_psi - (%s)]'%d)
# --- scalar self energy: tr[ khat (p+k)hat ]/(khat^2 (k+p)hat^2), log term quadratic in p
x=sp.Symbol('x')
def pair(c1,c2):
    A=[(1+c1)*n[0]]+list(n[1:]); B0=[(1+c2)*n[0]]+list(n[1:]); q=[(1+c2)*p[0]]+list(p[1:])
    A2=1-2*c1*n[0]**2                             # 1/A^2
    b2=1+2*c2*n[0]**2; ib=1-2*c2*n[0]**2          # B0^2 , 1/B0^2
    l=2*sum(B0[i]*q[i] for i in range(4)); s=sum(t*t for t in q)
    # 1/(b2+x l+x^2 s) to x^2
    inv=[ib, -l*ib**2, -s*ib**2+l**2*ib**3]
    num=[sum(A[i]*B0[i] for i in range(4)), sum(A[i]*q[i] for i in range(4))]
    return A2*(num[0]*inv[2]+num[1]*inv[1])
e=first(avg(first(pair(cf,cg))))
b0=e.coeff(p[0],2); bs=e.coeff(p[1],2); N=bs.subs({cf:0,cg:0}); d=sp.expand(sp.simplify((b0-bs)/N))
print('scalar : LI coefficient',N,'; (b0-bs) =',d,'=> dc_H/dlnmu = (2 gamma_H)[c_H - (%s)/2]'%d,', 2gamma_H=2 N_c y^2/16pi^2')
