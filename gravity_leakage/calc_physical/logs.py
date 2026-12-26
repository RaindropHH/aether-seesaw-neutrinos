"""Step 7. Regulator-independent logs. Aether part of the exchange (c13=0) is one scalar mode coupled to the polarisation
 h* = diag(w^2+k^2, k^2, k^2, 0) (k along z, k=1):  Delta K^-1 = C(w) h* h*^T,  C=2c14 c2/(3c14c2 w^2+c14c2+2c14 w^2-2c2).
 dE^2 = (1/2) int d4k_E/(2pi)^4 C n_A,  n_A = b^T N_raw h with external leg on shell, p^2=m^2.
 Coefficient of ln(Lambda/mu) = (1/(8 pi^3 M^2)) int dy [C n_A]_{4th order in (p,m)}."""
import sympy as sp, sys
from integrals import I1, s, y, c14
E,p,m,l,w,e,f,c,sn,cp=sp.symbols('E p m l w e f c s_n c_p'); xi=sp.symbols('xi')
R=sp.Rational; a=w**2+1
kl=[w,0,0,-1]; eta=[1,-1,-1,-1]
def sersq(F):  # F(eps) diag metric function -> first order coefficient f1, and mixed second order coefficient (b,h)
    x=sp.symbols('x'); G=sp.series(F(x),x,0,3).removeO(); return sp.expand(G.coeff(x,1)),sp.expand(2*G.coeff(x,2))
g=lambda x:[1+a*x,-1+x,-1+x,-1]
sq=lambda x:sp.sqrt((1+a*x)*(1-x)**2)
A=[sersq(lambda x,i=i:sq(x)/g(x)[i]) for i in range(4)]                 # sqrt g g^{ii}
V=[sersq(lambda x,i=i:sq(x)*(1/sp.sqrt(1+a*x) if i==0 else (1/sp.sqrt(1-x) if i<3 else 1))) for i in range(4)] # sqrt g |e_i^i|
Q=sersq(sq)
# F^2 weights sqrt g g^{ii} g^{jj}
G2={(i,j):sersq(lambda x,i=i,j=j:sq(x)/g(x)[i]/g(x)[j]) for i in range(4) for j in range(i+1,4)}
pl=[E,-p*sn*cp,-p*sn*sp.Symbol('s_p'),-p*c]
def finish(raw,num4):
    pass
def order4(num,den_s):
    """num polynomial in E,p,m ; tree denominators 1/(kk + 2 s p.k)  -> collect 4th order after scaling"""
    kk=w**2-1; pk=E*w-p*c
    P=sp.Poly(sp.expand(num.subs({E:l*E,p:l*p,m:l*m},simultaneous=True)),l); out=0
    for j in range(5):
        co=P.coeff_monomial(l**j)
        if co!=0: out+=co*(-2*den_s*pk/kk)**(4-j)/kk
    return out
def avg(ex):
    sP=sp.Symbol('s_p'); ex=sp.expand(sp.numer(sp.together(ex)))/sp.denom(sp.together(ex))
    n,d=sp.fraction(sp.together(ex)); P=sp.Poly(sp.expand(n),sn,cp,sP,c); o=0
    df=lambda q: sp.factorial2(q-1) if q>0 else 1
    for (i,j,k_,q),co in P.terms():
        if i!=j+k_ : raise ValueError
        if j%2 or k_%2 or q%2: continue
        o+=co*sp.Integer(df(j)*df(k_)*df(q))/ (df(j+k_+q+2) if j+k_+q else 1)
    return sp.cancel(sp.expand(o.subs(E**2,p**2+m**2)).subs(E**4,(p**2+m**2)**2).subs(E,sp.sqrt(p**2+m**2))/d)
def scalar():
    tot=0; R1=w**2*a-(w**2-1)*(a-2)          # k_m k_n h^{mn}-k^2 h ; trace h= a-2
    for s_ in (1,-1):
        q=[pl[i]+s_*kl[i] for i in range(4)]
        J=sum(A[i][0]*q[i]*pl[i] for i in range(4))-Q[0]*m**2+xi*R1
        tot-=order4(J*J,s_)
    return tot                               # seagull is exactly 2nd order in (p,m)
def fermion():
    tot=0
    for s_ in (1,-1):
        q=[pl[i]+s_*kl[i] for i in range(4)]; M=[(pl[i]+q[i])/2 for i in range(4)]
        v=[V[i][0]*M[i]*(1) for i in range(4)] # coefficient of gamma^i (upper frame index), e_i^i>0
        S=-Q[0]*m
        # vertex = v_i gamma^i + S ;  Tr[(p+m)(v+S)(q+m)(v+S)]/2 with slashes  x=x_i gamma^i
        d=lambda x,z: sum(eta[i]*x[i]*z[i] for i in range(4))
        # Tr[p v q v]/4 = 2(p.v)(q.v)-(p.q)v^2 ; + S^2 p.q + m^2 (v^2+S^2) + 2 m S (p.v+q.v)
        T=2*(2*d(pl,v)*d(q,v)-d(pl,q)*d(v,v)+S**2*d(pl,q)+m**2*(d(v,v)+S**2)+2*m*S*(d(pl,v)+d(q,v)))
        tot-=order4(T,s_)
    return tot
def photon():
    sP=sp.Symbol('s_p'); tot=0
    # massless: sum over eps_i=e_i-n(n.e_i), p on shell m=0 (E=p); photon is soft: V ~ O(p), J.J ~ exact polynomial
    n=[sn*cp,sn*sP,c]
    for i in range(3):
        ep=[0]+[-((1 if i==j else 0)-n[i]*n[j]) for j in range(3)]
        F=[[pl[a_]*ep[b_]-ep[a_]*pl[b_] for b_ in range(4)] for a_ in range(4)]
        W=lambda a_,b_: G2[(min(a_,b_),max(a_,b_))][0] if a_!=b_ else 0
        for s_ in (1,-1):
            q=[pl[j]+s_*kl[j] for j in range(4)]
            J=[-sum(q[a_]*W(a_,b_)*F[a_][b_] for a_ in range(4)) for b_ in range(4)]
            tot+=order4(sum(eta[b_]*J[b_]**2 for b_ in range(4)),s_)
    return tot/2                              # per polarisation
if __name__=='__main__':
    name=sys.argv[1]; r=avg({'S':scalar,'F':fermion,'V':photon}[name]())
    if name=='V': r=sp.cancel(r.subs(m,0))
    # C in terms of s0: C = -(2c14/(2-c14)) s^2/(s^2+y^2) with w=iy ; drop prefactor c14/(2-c14)
    f_=sp.expand(sp.together(r).subs(w,sp.I*y)); n,d=sp.fraction(sp.cancel(sp.together(f_)))
    P=sp.Poly(n,p,m,xi)
    print(name,'dE^2 = c14/(2-c14)/(8 pi^3 M^2) ln(L/mu) * sum of:')
    for (i,j,k_),co in P.terms():
        g_=sp.cancel(-2*s**2*co/d/(s**2+y**2))
        big=sp.degree(sp.numer(sp.together(g_)),y)-sp.degree(sp.denom(sp.together(g_)),y)
        if big>-2: print(f'  p^{i} m^{j} xi^{k_}: freq. integral diverges, degree',big); continue
        J=I1(g_); print(f'  p^{i} m^{j} xi^{k_}:',J,'  s->oo:',sp.limit(J,s,sp.oo), ' /s:',sp.limit(J/s,s,sp.oo))
