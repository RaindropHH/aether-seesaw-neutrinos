"""One-loop quadratic divergences of the aether sector in the decoupling limit
(background metric g and background u; fluctuation w of u; metric NOT quantised),
from the heat kernel  K(t)=Tr exp(-tD), D = quadratic operator of w.

Euclidean conventions: S_E = -(M^2/2) Int sqrt g [ R + c1 (D_a u_b)^2 + c2 (D.u)^2
      + c3 D_a u_b D_b u_a + c4 (u.D u)^2 ],  u.u=1.
 K(t) = (1/16 pi^2) Int sqrt g [ K0 t^-2 + t^-1 B ],  B = bR R + b1 .. + b4 ..
 Gamma_E = -1/2 Int_{1/L^2} dt/t K  =>  Delta(M^2)=bR L^2/16pi^2, Delta(M^2 c_i)=b_i L^2/16pi^2.
 D is normalised to (d_tau)^2 with unit coefficient, so L is an ENERGY cut-off; a momentum
 cut-off L_k corresponds to L = s_L L_k.
 c13=0 classically: c1=al sT^2, c3=-c1, c2=al sL^2, c4=al(1-sT^2) (al=c14).
Backgrounds are plane waves eps*f, f=cos(q x_dir), to order eps^2 q^2.
usage: aether_heat.py MODEL   MODEL in {scalar, disformal, aether}
"""
import sympy as sp, sys, itertools, time
from sympy import Rational as R
eps,f0,f1,f2=sp.symbols('eps f0 f1 f2'); q=sp.Symbol('q')
sL,sT=sp.symbols('s_L s_T',positive=True)
X=sp.symbols('tau x y z'); p=sp.symbols('w kx ky kz'); ik=sp.Symbol('ik')   # ik=1/k^2
model=sys.argv[1] if len(sys.argv)>1 else 'aether'
F=sp.Function('F')
def tr2(e):  # truncate at eps^2
    e=sp.expand(sp.series(e,eps,0,3).removeO()) if e.has(eps) else e
    return e
# ---------------- backgrounds: metric scale factors h_mu (g=diag h^2), tilt angle, direction of f
def bg(name):
    E=lambda s:sp.exp(s*eps*F(X[d]))
    if name=='P1': d=3; return d,[1+eps*F(X[d]),1,1,1],0,None
    if name=='P2t':d=0; return d,[1,E(1),E(-1),1],0,None
    if name=='P2z':d=3; return d,[1,E(1),E(-1),1],0,None
    if name=='P3': d=0; return d,[1,E(1),E(1),E(1)],0,None
    if name=='P4': d=3; return d,[1,E(1),E(1),E(1)],0,None
    if name=='P5a':d=2; return d,[1,1,1,1],eps*F(X[d]),1   # u_x(y)
    if name=='P5b':d=3; return d,[1,1,1,1],eps*F(X[d]),3   # u_z(z)
    if name=='P5c':d=0; return d,[1,1,1,1],eps*F(X[d]),3   # u_z(tau)
def quad(name):
    """returns Hessian blocks of L2 in jets, at orders eps^0..2"""
    d,h,th,ax=bg(name)
    g=[sp.sympify(a)**2 for a in h]; gi=[1/a for a in g]; sg=sp.prod(h)
    Gam=[[[sp.S(0)]*4 for _ in range(4)] for _ in range(4)]
    for m,a,b in itertools.product(range(4),repeat=3):
        s=0
        if m==a: s+=sp.diff(g[m],X[b])
        if m==b: s+=sp.diff(g[m],X[a])
        if a==b: s-=sp.diff(g[a],X[m])
        Gam[m][a][b]=sp.simplify(gi[m]*s/2)
    # tetrad e_0=u, e_i (upper index)
    e=[[ (1/sp.sympify(h[m]) if m==a else sp.S(0)) for m in range(4)] for a in range(4)]
    if ax is not None:
        c,s=sp.cos(th),sp.sin(th); e0=[0]*4; e1=[0]*4
        e0[0]=c;e0[ax]=s;e1[0]=-s;e1[ax]=c; e[0]=e0;e[ax]=e1
    nf={'scalar':1,'disformal':1,'aether':3}[model]
    ch=sp.symbols('c0:%d'%nf); dch=[sp.symbols('c%dd0:4'%a) for a in range(nf)]
    jets=[[ch[a]]+list(dch[a]) for a in range(nf)]
    # w = g^{-1/4} chi
    rho=sg**R(-1,2); 
    w=[rho*c for c in ch]; dw=[[rho*dch[a][m]+sp.diff(rho,X[m])*ch[a] for m in range(4)] for a in range(nf)]
    def sub(e_):
        e_=sp.sympify(e_)
        e_=e_.subs(sp.Derivative(F(X[d]),(X[d],2)),f2).subs(sp.Derivative(F(X[d]),X[d]),f1).subs(F(X[d]),f0)
        return tr2(e_)
    out=[]
    if model in('scalar','disformal'):
        # scalar on ghat^{mu nu}=sL^2 g^{mu nu}+(1-sL^2)u u (disformal), measure sqrt g
        L=0
        for m in range(4):
            for n in range(4):
                gg=(gi[m] if m==n else 0)
                if model=='disformal': gg=sL**2*gg+(1-sL**2)*e[0][m]*e[0][n]
                L+=sg*gg*dw[0][m]*dw[0][n]
        coeff=lambda A,B: sp.diff(L,A,B)
    else:
        c1=sT**2;c3=-c1;c2=sL**2;c4=1-sT**2
        # u' = e0 (1 - w^2/2) + w_i e_i ; N1[a][b] linear, N2 quadratic part of nabla_a u'^b, N0 background
        ns=lambda v: [[sp.diff(v[b],X[a])+sum(Gam[b][a][c]*v[c] for c in range(4)) for b in range(4)] for a in range(4)]
        De=[ns(e[i]) for i in range(4)]
        w2=sum(x*x for x in w)
        up0=e[0]; up1=[sum(w[i]*e[i+1][b] for i in range(3)) for b in range(4)]; up2=[-w2/2*e[0][b] for b in range(4)]
        N0=De[0]
        N1=[[sum(w[i]*De[i+1][a][b]+dw[i][a]*e[i+1][b] for i in range(3)) for b in range(4)] for a in range(4)]
        N2=[[-w2/2*De[0][a][b]-sum(w[i]*dw[i][a] for i in range(3))*e[0][b] for b in range(4)] for a in range(4)]
        # quadratic part of each invariant
        def q2(A0,A1,A2,B0,B1,B2): return A0*B2+A1*B1+A2*B0
        L=0
        for a in range(4):
            for b in range(4):
                L+=c1*gi[a]*g[b]*q2(N0[a][b],N1[a][b],N2[a][b],N0[a][b],N1[a][b],N2[a][b])
                L+=c3*q2(N0[a][b],N1[a][b],N2[a][b],N0[b][a],N1[b][a],N2[b][a])
        T=[sum(M[a][a] for a in range(4)) for M in (N0,N1,N2)]
        L+=c2*q2(*T,*T)
        for b in range(4):
            A0=sum(up0[a]*N0[a][b] for a in range(4))
            A1=sum(up1[a]*N0[a][b]+up0[a]*N1[a][b] for a in range(4))
            A2=sum(up2[a]*N0[a][b]+up1[a]*N1[a][b]+up0[a]*N2[a][b] for a in range(4))
            L+=c4*g[b]*q2(A0,A1,A2,A0,A1,A2)
        L=sg*L
        coeff=lambda A,B: sp.diff(L,A,B)
    H=[[None]*nf for _ in range(nf)]
    for a in range(nf):
        for b in range(nf):
            M=sp.zeros(5,5)
            for A in range(5):
                for B in range(5):
                    M[A,B]=sub(coeff(jets[a][A],jets[b][B]))
            H[a][b]=M
    return d,nf,H
def run(name):
    d,nf,H=quad(name)
    def order(e_,n): return sp.expand(e_).coeff(eps,n)
    def Dmat(n,pl,pr,prof):
        vl=sp.Matrix([1]+[-sp.I*a for a in pl]); vr=sp.Matrix([1]+[sp.I*a for a in pr])
        M=sp.zeros(nf,nf)
        for a in range(nf):
            for b in range(nf):
                Hn=H[a][b].applyfunc(lambda e_:prof(order(e_,n)))
                M[a,b]=sp.expand((vl.T*Hn*vr)[0]/2)
        return M
    prof1=lambda s:(lambda e_: sp.expand(e_).subs({f0:R(1,2),f1:s*sp.I*q/2,f2:-q**2/2}))
    def prof2(e_):
        P=sp.Poly(e_,f0,f1,f2); o=0
        for (a,b,c),co in P.terms():
            if (a,b,c)==(2,0,0): o+=co/2
            elif (a,b,c)==(0,2,0): o+=co*q**2/2
            elif (a,b,c)==(1,0,1): o-=co*q**2/2
            elif (a,b,c) in((1,1,0),(0,0,1),(1,0,0),(0,1,0)): pass
            elif (a,b,c)==(0,0,0): assert co==0
            else: raise ValueError((a,b,c))
        return o
    p0=list(p); pp=list(p); pm=list(p); pp[d]=p[d]+q/2; pm[d]=p[d]-q/2
    D0=Dmat(0,p0,p0,lambda e_:e_)
    if nf==3:
        chk=sp.expand(D0-(p[0]**2*sp.eye(3)+sT**2*(p[1]**2+p[2]**2+p[3]**2)*sp.eye(3)+(sL**2-sT**2)*sp.Matrix(3,3,lambda i,j:p[i+1]*p[j+1])))
        assert chk==sp.zeros(3,3),chk
    D2=Dmat(2,p0,p0,prof2)
    D1=Dmat(1,pp,pm,prof1(1)); D1b=Dmat(1,pm,pp,prof1(-1))
    def tq(e_):
        P=sp.Poly(sp.expand(e_),q); return sum(co*q**m for (m,),co in P.terms() if m<=2)
    # 1/k^2 at shifted momenta
    kk=lambda v:v[1]**2+v[2]**2+v[3]**2
    def ikser(sgn):
        if d==0: return ik
        x=sgn*p[d]*q*ik+q**2*ik/4
        return tq(ik*(1-x+x**2))
    def PL(v,iks): return sp.Matrix(3,3,lambda i,j:tq(v[i+1]*v[j+1]*iks))
    if nf==1: Ps={'L':(sp.eye(1),sp.eye(1),sp.eye(1))}
    else:
        a,b,c=PL(pp,ikser(1)),PL(pm,ikser(-1)),PL(p0,ik); I3=sp.eye(3)
        Ps={'L':(a,b,c),'T':(I3-a,I3-b,I3-c)}
    if model=='scalar': s2={'L':sp.S(1)}
    elif model=='disformal': s2={'L':sL**2}
    else: s2={'L':sL**2,'T':sT**2}
    if d==0: da={k_:p[0] for k_ in s2}; dq={k_:R(1,4) for k_ in s2}
    else: da={k_:s2[k_]*p[d] for k_ in s2}; dq={k_:s2[k_]/4 for k_ in s2}   # A(p+-q/2)=A0 +- da q + dq q^2
    res={k_:0 for k_ in s2}     # polynomial multiplying exp(-A0_k)
    for k_ in s2: res[k_]+= -sp.expand((Ps[k_][2]*D2).trace())
    iD=sp.Symbol('iD') # 1/(sL^2-sT^2)
    def mm(A,B): return (A*B).applyfunc(tq)
    for Xk in s2:
        for Yk in s2:
            T=tq(mm(mm(Ps[Xk][0],D1),mm(Ps[Yk][1],D1b)).trace())   # X at p+, Y at p-
            if Xk==Yk:
                dd=da[Xk]; res[Xk]+=tq(T*(1-dq[Xk]*q**2+dd**2*q**2/6))
            else:
                # (e^-A - e^-B)/(B-A), A=X(p+),B=Y(p-)
                sg=1 if Xk=='L' else -1        # A0-B0=sg*(sL^2-sT^2)k^2
                inv=-sg*iD*ik                  # 1/(B0-A0)
                de=-(da[Xk]+da[Yk])*q+(dq[Yk]-dq[Xk])*q**2   # (B-A)-(B0-A0)
                x=de*inv; I=tq(inv*(1-x+x**2))
                eA=1-da[Xk]*q-dq[Xk]*q**2+da[Xk]**2*q**2/2
                eB=1+da[Yk]*q-dq[Yk]*q**2+da[Yk]**2*q**2/2
                res[Xk]+=tq(tq(T*I)*eA); res[Yk]-=tq(tq(T*I)*eB)
    def dfac(n):
        o=1
        while n>1:o*=n;n-=2
        return o
    tot=0
    for k_ in s2:
        s=sp.sqrt(s2[k_]); P=sp.Poly(sp.expand(res[k_]),*p,ik,q)
        for (a,i,j,l,n,m),co in P.terms():
            if a%2 or i%2 or j%2 or l%2: continue
            N=i+j+l; ang=R(dfac(i-1)*dfac(j-1)*dfac(l-1),dfac(N+1)); b=R(N,2)-n
            rad=sp.gamma(b+R(3,2))*s**(-(2*b+3))/2*4*sp.pi*ang
            tot+=co*q**m*sp.gamma(R(a+1,2))*rad/(2*sp.pi)**4
    tot=sp.simplify(sp.together(sp.expand(tot*16*sp.pi**2).subs(iD,1/(sL**2-sT**2))))
    tot=sp.expand(tot)
    return sp.factor(sp.simplify(tot.coeff(q,0))),sp.factor(sp.simplify(tot.coeff(q,2)))
if __name__=='__main__':
    names=sys.argv[2:] or ['P1','P2t','P2z','P3','P4','P5a','P5b','P5c']
    for n in names:
        t0=time.time(); a,b=run(n)
        print(n,'| q^0:',a,'| q^2:',b,'| %.0fs'%(time.time()-t0),flush=True)
