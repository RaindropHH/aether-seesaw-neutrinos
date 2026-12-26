"""sqrt(ghat) R(ghat) for ghat = u u + s^-2 (g - u u) (Euclidean), on the same backgrounds as aether_heat.py,
giving classically the induced c_i of a field living on ghat; compared with Foster gr-qc/0502066 eq.(37), c'=0."""
import sympy as sp
eps,s=sp.symbols('eps s',positive=True); X=sp.symbols('tau x y z'); F=sp.Function('F')
def ricci_scalar(g):
    gi=g.inv(); n=4
    G=[[[sum(gi[a,e]*(sp.diff(g[e,b],X[c])+sp.diff(g[e,c],X[b])-sp.diff(g[b,c],X[e])) for e in range(n))/2 for c in range(n)] for b in range(n)] for a in range(n)]
    Ric=lambda b,c: sum(sp.diff(G[a][b][c],X[a])-sp.diff(G[a][b][a],X[c])+sum(G[a][a][e]*G[e][b][c]-G[a][c][e]*G[e][b][a] for e in range(n)) for a in range(n))
    return sum(gi[b,c]*Ric(b,c) for b in range(n) for c in range(n))
def avg(L,d):
    """eps^2 coefficient, integrate by parts: F F'' -> -F'^2 ; returns coefficient of F'^2"""
    f=F(X[d]); a,b,c=sp.symbols('a b c')
    L=sp.series(sp.expand(L),eps,0,3).removeO().coeff(eps,2)
    L=sp.expand(sp.simplify(L).subs(sp.Derivative(f,(X[d],2)),c).subs(sp.Derivative(f,X[d]),b).subs(f,a))
    return sp.simplify(L.coeff(b,2)-L.coeff(a,1).coeff(c,1))
def bgd(name):
    f=lambda d: eps*F(X[d]); e=sp.exp
    u=[1,0,0,0]
    if name=='P1': d=3;h=[1+f(3),1,1,1]; u=[1/(1+f(3)),0,0,0]
    if name=='P2t':d=0;h=[1,e(f(0)),e(-f(0)),1]
    if name=='P2z':d=3;h=[1,e(f(3)),e(-f(3)),1]
    if name=='P3': d=0;h=[1]+[e(f(0))]*3
    if name=='P4': d=3;h=[1]+[e(f(3))]*3
    if name[:2]=='P5':
        h=[1]*4; d,ax={'P5a':(2,1),'P5b':(3,3),'P5c':(0,3)}[name]; u=[sp.cos(f(d)),0,0,0]; u[ax]=sp.sin(f(d))
    return d,h,u
if __name__=='__main__':
    r={}
    for n in ['P1','P2t','P2z','P3','P4','P5a']:   # P5b,P5c: sympy too slow; quantum loop gives 0 there = Foster c123=c14=0
        d,h,u=bgd(n); g=sp.diag(*[sp.sympify(a)**2 for a in h]); ul=g*sp.Matrix(u)
        gh=(g/s**2+(1-1/s**2)*ul*ul.T).applyfunc(sp.simplify)
        r[n]=sp.factor(sp.simplify(avg(sp.prod([sp.sympify(a) for a in h])/s**3*ricci_scalar(gh),d)/2))   # <F'^2>=q^2/2
        print(n,'sqrt(ghat) R(ghat)/6 | q^2:',sp.factor(r[n]/6),flush=True)
    bR=-r['P2z']; c13=sp.factor((r['P2t']+bR)/bR); c2=sp.factor(sp.simplify((2*r['P3']-3*c13*bR-6*bR)/9/bR)); c1=sp.factor(2*r['P5a']/bR)
    B=s**2; F=dict(c1=-(1-B)**2/(2*B),c2=(1-B)/B,c13=-(1-B)/B)
    print('c13,c2,c1 =',c13,c2,c1,'; minus Foster(37):',[sp.simplify(a-b) for a,b in ((c13,F['c13']),(c2,F['c2']),(c1,F['c1']))],'; P4-bR',sp.simplify(r['P4']-bR))
