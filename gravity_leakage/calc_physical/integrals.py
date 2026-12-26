"""Step 5. Regulator integrals. d(c_A^2-c_B^2)= Lambda^2/(8 pi^3 M^2) * J,
 J_O4 = int dy t(y)/(1+y^2)  (any O(4)-symmetric profile f(K_E^2/L^2), Lambda^2:=int 2K dK f)
 J_sp = int dy t(y)          (cut-off on |k| only, all frequencies), aether part only (GR part subtracted)."""
import sympy as sp,pickle
from trace import c1,c2,c13,c14,y
from matter import xi
s=sp.symbols('s',positive=True); R=sp.Rational
out=pickle.load(open('aether.pkl','rb')); res=pickle.load(open('traces.pkl','rb'))
c2s=sp.solve(s**2*c14*(2+3*c2)-c2*(2-c14),c2)[0]
def I1(f): # residues in upper half plane, f(y) rational without xi
    f=sp.cancel(sp.together(f)); 
    if f==0: return 0
    num,den=sp.fraction(sp.factor(f)); a=0
    for b,m in sp.factor_list(den,y)[1]:
        if sp.degree(b,y)!=2: raise ValueError(b)
        r=sp.I if b==y**2+1 else sp.I*s
        g=sp.cancel(sp.together(num*(y-r)**m/den),extension=sp.I)
        a+=sp.diff(g,y,m-1).subs(y,r)/sp.factorial(m-1)
    return sp.factor(sp.simplify(sp.expand(2*sp.pi*sp.I*a)))
def Int(f):
    n,d=sp.fraction(sp.cancel(sp.together(f))); P=sp.Poly(n,xi)
    return sum(I1(c/d)*xi**m[0] for m,c in P.terms())
if __name__=='__main__':
    g=(3*y**2-1)/(1+y**2)**2
    print('GR part int: O(4)',I1(g/(1+y**2)),' spatial',I1(g))
    for P in ('VF','SF'):
        d=sp.cancel(out[P].subs(c2,c2s)*(2-c14)/c14)     # remove overall c14/(2-c14)
        J4=Int(d/(1+y**2)); Js=Int(d)
        print(P,'[x c14/(2-c14)] J_O4 =',J4,'\n    s->oo:',sp.factor(sp.limit(J4.subs(xi,xi),s,sp.oo)) if P=='VF' else sp.factor(sum(sp.limit(c,s,sp.oo)*xi**m[0] for m,c in sp.Poly(J4,xi).terms())))
        print('   J_sp =',Js); 
        lead=[(m[0],sp.limit(c/s,s,sp.oo),sp.limit(sp.simplify(c-s*sp.limit(c/s,s,sp.oo)),s,sp.oo)) for m,c in sp.Poly(Js,xi).terms()]
        print('    s->oo:',sp.factor(sum(a*xi**m for m,a,b in lead)),'* s + (',sp.factor(sum(b*xi**m for m,a,b in lead)),')')
        pickle.dump((J4,Js),open(f'J_{P}.pkl','wb'))
    for P in ('SF','VF'):
        f=sum(sp.diff(res[P,a],c13).subs(c13,0) for a in '210')
        f=sp.cancel(sp.limit(sp.cancel(f),c14,0))
        print(P,'d/dc13 (c14->0):',sp.factor(f),' J_O4:',sp.factor(Int(f/(1+y**2))))
