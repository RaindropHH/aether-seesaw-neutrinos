"""Check 1. Brute force: exact plane-symmetric metric + aether, covariant derivatives from Christoffels, vary the action, linearise, compare with equations.md.
ds2=a^2[-N^2dt^2+A^2(dx+b dt)^2+B^2(dy^2+dz^2)], u=cosh(X)n+sinh(X)e_x, signature (-+++), t=conformal time.
S=M^2/2 int sqrt(-g)[R-c1(Du)^2-c2(D.u)^2-c3 DuDu^T+c4 acc^2]+S_matter; M=1; c1,c3=-c1,c4=c14-c1 kept general (c13=0)."""
import sympy as sp, itertools, sys
t,x,e=sp.symbols('t x e'); c1,c2,c14=sp.symbols('c1 c2 c14')
a=sp.Function('a')(t); F=lambda n: sp.Function(n)(t,x)
n_,A_,B_,b_,X_=map(F,'n_ A_ B_ b_ X_'.split()); c=(t,x,sp.Symbol('y'),sp.Symbol('z')); R4=range(4)
def T(ex):                                      # truncate at O(e^2)
    ex=ex.doit() if hasattr(ex,'doit') else sp.sympify(ex); o=[ex.subs(e,0)]; q=ex
    for m in (1,2): q=sp.diff(q,e); o.append(q.subs(e,0)/m)
    return sum(sp.expand(sp.simplify(v))*e**m for m,v in enumerate(o))
def P_(*fs):                                    # truncated product
    r=sp.Integer(1)
    for f in fs: r=sp.expand(r*f); r=sum(r.coeff(e,m)*e**m for m in range(3))
    return r
N,A,B,b=1+e*n_,1+e*A_,1+e*B_,e*b_; iN,iA,iB=[T(1/v) for v in (N,A,B)]; ch,sh=1+e**2*X_**2/2,e*X_
g=sp.zeros(4); g[0,0]=sp.expand(a**2*(-N**2+A**2*b**2)); g[0,1]=g[1,0]=sp.expand(a**2*A**2*b); g[1,1]=a**2*A**2; g[2,2]=g[3,3]=a**2*B**2
gi=sp.zeros(4); gi[0,0]=-P_(iN,iN)/a**2; gi[0,1]=gi[1,0]=P_(b,iN,iN)/a**2; gi[1,1]=(P_(iA,iA)-P_(b,b,iN,iN))/a**2; gi[2,2]=gi[3,3]=P_(iB,iB)/a**2
gi=gi.applyfunc(sp.expand); sg=P_(a**4,N,A,B,B)
assert (g*gi).applyfunc(P_)==sp.eye(4)
G=[[[P_(sp.Rational(1,2),sum(P_(gi[l,s],sp.diff(g[s,m],c[n])+sp.diff(g[s,n],c[m])-sp.diff(g[m,n],c[s])) for s in R4)) for n in R4] for m in R4] for l in R4]
u=[P_(-ch*a,N)+P_(sh*a,A,b),P_(sh*a,A),0,0]; uu=[sum(P_(gi[m,n],u[n]) for n in R4) for m in R4]
mm=lambda p,q: sp.Matrix(4,4,lambda i,j: sum(P_(p[i,k],q[k,j]) for k in R4))
D=sp.Matrix(4,4,lambda m,n: P_(sp.diff(u[n],c[m]) if u[n]!=0 else 0)-sum(P_(G[l][m][n],u[l]) for l in R4))       # D_m u_n
Dm=mm(gi,D); tr=sum(Dm[i,i] for i in R4); DU=mm(Dm,gi)                                    # D^m u_n, D.u, D^m u^n
K1=sum(P_(DU[m,n],D[m,n]) for m in R4 for n in R4); K3=sum(P_(Dm[m,n],Dm[n,m]) for m in R4 for n in R4)
ac=[sum(P_(uu[m],D[m,n]) for m in R4) for n in R4]; K4=sum(P_(gi[m,n],ac[m],ac[n]) for m in R4 for n in R4)
# Einstein-Hilbert in ADM form (total derivatives dropped)
kx=P_(sp.diff(a*A,t)-sp.diff(a*A*b,x),iA,iN)/a**2; ky=P_(sp.diff(a*B,t)-b*sp.diff(a*B,x),iB,iN)/a**2
Bx=sp.diff(B,x); R3=-(4*P_(sp.diff(P_(Bx,iA),x),iA,iB)+2*P_(Bx,Bx))/a**2
LEH=P_(sg,R3+P_(kx,kx)+2*P_(ky,ky)-P_(kx+2*ky,kx+2*ky))
L=sp.expand((LEH+P_(sg,-c1*K1-c2*P_(tr,tr)+c1*K3+(c14-c1)*K4))/2)
L1,L2=L.coeff(e,1),L.coeff(e,2); print('u^2+1 =',sp.expand(sum(P_(uu[m],u[m]) for m in R4)+1))
def EL(L,f):
    r=sp.diff(L,f)
    for v in (t,x): r-=sp.diff(sp.diff(L,sp.diff(f,v)),v)
    for v,w in ((t,t),(x,x),(t,x)): r+=sp.diff(sp.diff(L,sp.diff(f,v,w)),v,w)
    return sp.expand(r)
flds=dict(zip('N A B b X'.split(),(n_,A_,B_,b_,X_)))
E0={k:EL(L1,f) for k,f in flds.items()}; E={k:EL(L2,f) for k,f in flds.items()}
def lin(ex,sub): return ex.subs({f:sub.get(k,0) for k,f in flds.items()}).doit()
V=F('V')                                       # aether velocity, u_i=a v_i ; theta_u=dV/dx
H=sp.diff(a,t)/a; Hp=sp.diff(H,t); hd=sp.diff(H/a,t)/a                                    # hd = cosmic Hdot
def d(f,*v): return sp.diff(f,*v)
ok=True
def chk(name,ex):
    global ok
    r=sp.simplify(sp.expand(ex)); ok&=(r==0); print(f'  {name}: residual = {r}')
print('background'); z=E0['N']; chk('Friedmann: 3(1+3c2/2)H^2 = rho',z/a**4-3*(1+sp.Rational(3,2)*c2)*H**2/a**2)      # EL_N + dSm/dN(-a^4 rho)=0
z=E0['A']; chk('Raychaudhuri: P=-(1+3c2/2)(2Hdot+3H^2)',z/a**4-(1+sp.Rational(3,2)*c2)*(2*hd+3*H**2/a**2))
# matter sources: EL_N=a^4 rho(1+..), EL_A=-a^4 N B^2 Px, EL_B=-2a^4 N A B Py, EL_b=-a^4 T^0_x, EL_X=a^4 N A B^2 (Q-F)_x  (see equations.md)
C=1+sp.Rational(3,2)*c2; rho=3*C*H**2/a**2; P=-C*(2*hd+3*H**2/a**2)
for nm in ('synchronous','newtonian'):
    print(nm)
    if nm[0]=='s':
        h,eta=F('h'),F('eta'); s=dict(N=0,A=(h+4*eta)/2,B=-eta,X=V); dK=(d(V,x)+d(h,t)/2)/a; acc=d(V,t)+H*V; psi=0
        g00=-d(eta,x,x)-H*d(h,t)/2                                   # = -a^2 drho_tot/2   (k^2 -> -dx^2)
        g0=-d(eta,t,x)                                               # d/dx of it is k^2 eta'; k^2 eta' = a^2/2 d_x T^0_x
        gtr=d(h,t,t)+2*H*d(h,t)+2*d(eta,x,x); gsl=d(h,t,t)+6*d(eta,t,t)+2*H*(d(h,t)+6*d(eta,t))+2*d(eta,x,x)
        dP=-gtr/a**2/3; pi=-gsl/a**2/3                               # dP_tot ; (rho+P)sigma
    else:
        phi,psi=F('phi'),F('psi'); s=dict(N=psi,A=-phi,B=-phi,X=V); dK=(d(V,x)-3*d(phi,t)-3*H*psi)/a; acc=d(V,t)+H*V+d(psi,x)
        g00=-d(phi,x,x)+3*H*(d(phi,t)+H*psi); g0=-d(d(phi,t)+H*psi,x)
        dP=2/a**2*(d(phi,t,t)+H*(d(psi,t)+2*d(phi,t))+(2*Hp+H**2)*psi-d(phi-psi,x,x)/3); pi=-2/(3*a**2)*d(phi-psi,x,x)
    drho=-2/a**2*g00-(-3*c2*H/a*dK+c14/a**2*d(acc,x))                # matter+nu part = Einstein side - aether part
    T0x=2/a**2*g0-c2/a*(-d(dK,x))                                    # real-space version of (c2/2)k^2(...)
    dPm=dP-c2*(d(dK,t)/a-3*hd*psi+3*H/a*dK)
    # variation of matter action, first order (theta_i=-(dx)V: signs handled by gradient form); sigma: (rho+P)sigma=-(Pxx-P) *... Pi^x_x=-(rho+P)sigma
    Px=dPm-pi; Py=dPm+pi/2
    l=lambda k: lin(E[k],s)
    chk('00',l('N')/a**4-(drho+rho*(s['A']+2*s['B'])))
    chk('xx',l('A')/a**4+(Px+P*(s['N']+2*s['B'])))
    chk('yy',l('B')/a**4+2*(Py+P*(s['N']+s['A']+s['B'])))
    chk('0x',l('b')/a**4+T0x)
    DxK=d(dK,x)+3*a*hd*V                                             # coordinate component D_x K  (u_x u^0 d_t K = V*3*(H/a)')
    chk('khronon',l('X')/a**4-(c2*DxK/a-c14/a**2*(d(acc,t)+H*acc)))  # EL_X/a^4 = (Q-F)
print('ALL ZERO' if ok else 'FAILURES')
