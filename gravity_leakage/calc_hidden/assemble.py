"""Assemble beta_i(sL,sT) from aeth_*.out, run the three redundancy checks, scan numbers."""
import sympy as sp, glob, re
s_L,s_T=sp.symbols('s_L s_T',positive=True); r={}
for f in glob.glob('aeth_*.out'):
    n,a,b,_=open(f).read().split('|'); r[n.strip()]=sp.sympify(b.split(':')[1],locals={'s_L':s_L,'s_T':s_T})
bR=-r['P2z']; b13=sp.factor(sp.simplify(r['P2t']+bR)); b2=sp.factor(sp.simplify((2*r['P3']-3*b13-6*bR)/9))
b1=sp.factor(2*r['P5a']); b14=sp.factor(2*r['P1']); b123=2*r['P5b']
print('check P4-bR   =',sp.simplify(r['P4']-bR)); print('check P5c-P1  =',sp.simplify(r['P5c']-r['P1'])); print('check b123-(b13+b2) =',sp.simplify(b123-b13-b2))
B=dict(R=bR,c13=b13,c2=b2,c1=b1,c14=b14)
if __name__=='__main__':
    for k,v in B.items():
        print('beta_'+k,'=',v); print('   s_L=s_T=1:',v.subs({s_L:1,s_T:1}),
          '| s_L->inf at fixed s_T:',sp.factor(sp.series(sp.expand(v.subs(s_L,1/sp.Symbol('x',positive=True))),sp.Symbol('x',positive=True),0,1)) )
