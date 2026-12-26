"""delta v_s = (1/M^2) int d^4k_E/(2pi)^4 I_s ;  I_s = -<M_s>/(2P^2), <h_A h_B> = -2 (K^-1)_AB, w^2=-k4^2.
Pieces: v2 = O(p^2) speed (quadratic div.);  m2 = coefficient of m^2 (log div.); e2 = coefficient of P^2 (log div., dim-6).
Differences to the photon are gauge independent. c3=-c1, c4=c14-c1."""
import sympy as sp, pickle, random, sys
from propagator import *
from propagator import w,q
R=pickle.load(open('kernels.pkl','rb'))
P,mu,K2,xi,c14=sp.symbols('P mu K2 xi c14')
def piece(v,name):
    v=sp.expand(v[2 if name=='v2' else 4].subs(q,1))
    p=sp.Poly(v,P,mu)
    return p.coeff_monomial({'v2':P**2,'m2':P**2*mu,'e2':P**4}[name])
def I(s,name,W):
    r=0
    for (t,(i,j)),v in R.items():
        if t==s: r+=W[i,j]*piece(v,name)
    return -r/2
def diffs(sub,names=('v2','m2','e2')):
    Kq=quad(L).subs(sub).subs(q,1); W=-2*inverse(Kq)
    out={}
    for n in names:
        g=I('g',n,W) if n!='m2' else 0
        for s in 'Hf':
            e=sp.Poly(sp.expand((I(s,n,W)-g)),xi) if s=='H' else None
            if s=='f': out[s,n]=[sp.factor(sp.cancel(sp.together((I(s,n,W)-g).subs(K2,w**2-1))))]
            else: out[s,n]=[sp.factor(sp.cancel(sp.together(co.subs(K2,w**2-1)))) for co in (e.coeff_monomial(1),e.coeff_monomial(xi),e.coeff_monomial(xi**2))]
    return out
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='gauge':
        random.seed(2); r=lambda a=30,b=97: sp.Rational(random.randint(1,a),b)
        C={c1:r(),c2:r(),c3:r(),c4:r()}; ref=None
        for t in range(3):
            G={g0:1,g1:1,be:1} if t==0 else {g0:r()+1,g1:r()+2,be:r()}
            d=diffs({**C,**G})
            if ref is None: ref=d
            print('gauge',t,{k:all(sp.cancel(a-b)==0 for a,b in zip(d[k],ref[k])) for k in d},flush=True)
        d=diffs({c1:0,c2:0,c3:0,c4:0,g0:1,g1:1,be:1})
        print('GR limit c=0 (q=1):'); 
        for k in d: print('  ',k,d[k])
    else:
        d=diffs({c3:-c1,c4:c14-c1,g0:1,g1:1,be:1},(mode,))
        pickle.dump(d,open(f'integrand_{mode}.pkl','wb'))
        for k in d: print(k,'(q=1; H list = xi^0,xi^1,xi^2)\n   ','\n    '.join(map(str,d[k])),flush=True)
