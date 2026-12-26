"""Step 3. t_AB(y) = Tr[K^{-1}(N_A-N_B)] averaged over direction of p, y=w_E/k, split into spin 2,1,0; units 1/(M^2 k^2)... (M=1,k=1)
 d(c_A^2-c_B^2) = int d4k_E/(2pi)^4 t_AB(y)/(M^2 k^2)."""
import sympy as sp, pickle
import modes
from matter import load,pairs,n1,n2,n3,w,xi
c1,c2,c3,c4=modes.c1,modes.c2,modes.c3,modes.c4
KK=modes.K().subs({modes.w:w,modes.k:1})
ix={p:i for i,p in enumerate(pairs)}
def sphavg(e):
    P=sp.Poly(sp.expand(e),n1,n2,n3); out=0
    df=lambda m: sp.factorial2(m-1) if m>0 else 1
    for (a,b,c),co in P.terms():
        if a%2 or b%2 or c%2: continue
        out+=co*sp.Integer(df(a)*df(b)*df(c))/df(a+b+c+2) if a+b+c else co
    return out
def avgN(M): 
    def f(e):
        num,den=sp.fraction(sp.together(e)); return sp.cancel(sphavg(num)/den)
    return M.applyfunc(f)
def col(d):
    v=sp.zeros(13,1)
    for i,x in d.items(): v[i]=x
    return v
# physical gauge 1: h_zi=0 (i=x,y,z). physical gauge 2: aether-comoving w^i=0 , h_0z=0
G={'2':[[col({ix[(1,2)]:1})],[col({ix[(1,1)]:1,ix[(2,2)]:-1})]],
 '1':[[col({ix[(0,1)]:1}),col({10:1})],[col({ix[(0,2)]:1}),col({11:1})]],
 '0':[[col({ix[(0,0)]:1}),col({ix[(1,1)]:1,ix[(2,2)]:1}),col({12:1})]],
 '1b':[[col({ix[(0,1)]:1}),col({ix[(1,3)]:1})],[col({ix[(0,2)]:1}),col({ix[(2,3)]:1})]],
 '0b':[[col({ix[(0,0)]:1}),col({ix[(1,1)]:1,ix[(2,2)]:1}),col({ix[(3,3)]:1})]]}
def tr(sector,N):
    N13=sp.zeros(13,13); N13[:10,:10]=N; t=0
    for block in G[sector]:
        P=sp.Matrix.hstack(*block)
        k_=(P.T*KK*P); n_=P.T*N13*P
        t+=(k_.inv()*n_).trace()
    return t
def subsc(e): return e.subs({c3:c13-c1,c4:c14-c1})
c13,c14=sp.symbols('c13 c14'); y=sp.symbols('y',positive=True)
if __name__=='__main__':
    N={A:avgN(load(A)) for A in 'SFV'}
    # off-diagonal cross-sector N irrelevant because K^{-1} is block diagonal
    res={}
    for A,B in (('S','F'),('V','F')):
        D=N[A]-N[B]
        for s in ('2','1','0','1b','0b'):
            res[A+B,s]=sp.factor(sp.cancel(sp.together(subsc(tr(s,D)))).subs(w,sp.I*y))
        print(A,B,'gauge independence: spin1',sp.simplify(res[A+B,'1']-res[A+B,'1b']),' spin0',sp.simplify(res[A+B,'0']-res[A+B,'0b']))
        for s in '210': print(' ',s,res[A+B,s])
        gr=[sp.factor(sp.limit(sp.cancel(res[A+B,s].subs({c1:0,c13:0,c2:0})),c14,0)) for s in '210']
        print('  GR limit by spin',gr,' total ',sp.factor(sum(gr)))
    pickle.dump(res,open('traces.pkl','wb'))
