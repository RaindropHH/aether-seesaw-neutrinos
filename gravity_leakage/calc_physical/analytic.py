"""Step 4. Aether part t - t_GR, closed forms and regulator integrals."""
import sympy as sp, pickle
from trace import c1,c2,c13,c14,y,tr,avgN,subsc,KK,ix,col
from matter import xi,w,load
R=sp.Rational
res=pickle.load(open('traces.pkl','rb'))
s=sp.symbols('s',positive=True)
out={}
for P in ('SF','VF'):
    tot=sum(res[P,a] for a in '210')
    gr=sum(sp.limit(sp.cancel(res[P,a].subs({c1:0,c13:0,c2:0})),c14,0) for a in '210')
    d=sp.factor(sp.cancel(tot.subs(c13,0)-gr)); out[P]=d
    print(P,'c13=0 aether part =',d)
    # rewrite with s0^2=c2(2-c14)/(c14(2+3c2))
    c2s=sp.solve(s**2*c14*(2+3*c2)-c2*(2-c14),c2)[0]
    print('   in terms of s0:',sp.factor(sp.cancel(d.subs(c2,c2s))))
    print('   c14->0 at fixed c2, d/dc14:',sp.factor(sp.limit(d/c14,c14,0)))
    print('   c2->oo:',sp.factor(sp.limit(d,c2,sp.oo)),'  c2=0:',sp.factor(d.subs(c2,0)))
    # linear in c13 at c14,c2 small, spin by spin
    L13={a:sp.factor(sp.diff(res[P,a],c13).subs(c13,0)) for a in '21'}
    print('   d/dc13 spin2:',L13['2'],' spin1:',L13['1'])
    print('   d/dc13 spin0 at c13=0:',sp.factor(sp.diff(res[P,'0'],c13).subs(c13,0)))
pickle.dump(out,open('aether.pkl','wb'))
# Newton constant check: static exchange h00-h00
Ks=sp.Matrix.hstack(col({ix[(0,0)]:1}),col({ix[(1,1)]:1,ix[(2,2)]:1}),col({12:1}))
K0=subsc(Ks.T*KK*Ks).subs(w,0)
# at w=0 w3 decouples; 
D=K0[:2,:2].inv()[0,0]; print('static D00,00 =',sp.factor(D),' ratio to GR',sp.factor(D/D.subs(c14,0)))
# rank-one structure of the aether part of the exchange, gauge h_zi=0
Kf=subsc(Ks.T*KK*Ks); Di=Kf.inv()[:2,:2]; DG=sp.Matrix([[0,-R(1,2)],[-R(1,2),(1-w**2)/2]]).inv()
dD=(Di.subs(c13,0)-DG).applyfunc(lambda e: sp.factor(sp.cancel(e))); print('Delta D (h00,psi) =',dD,' det',sp.simplify(dD.det()))
