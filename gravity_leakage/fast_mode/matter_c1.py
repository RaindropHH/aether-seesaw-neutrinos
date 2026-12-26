"""Do the matter loops at c13=0 depend on c1?  (1) method 1 (13x13 matrix) with symbolic c1: derivative; (2) explicit c1 values at the benchmarks, up to 1000*c2;
(3) khronon: the fields u_x,u_y (transverse to k) are removed, because u_i=d_i chi; <hh> must be the same."""
import sys,os; sys.dont_write_bytecode=True; P=__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__)))+'/calc_covariant'; sys.path.insert(0,P); H=os.getcwd(); os.chdir(P)
import integrand as I, sympy as sp; os.chdir(H)
from propagator import *
from propagator import w,q
R=sp.Rational; G={g0:R(3,2),g1:R(7,5),be:R(3,4)}
d=I.diffs({c3:-c1,c4:I.c14-c1,g0:1,g1:1,be:1})
print('(1) d/dc1 of every coefficient (speed, m^2 log, p^2 log; Higgs xi^0..2 and fermion, minus photon), generic c2,c14, gauge (1,1,1):',{k:[sp.simplify(sp.diff(x,c1)) for x in v] for k,v in d.items()},' free of c1:',all(not x.has(c1) for v in d.values() for x in v),flush=True)
for nm,C2,cs in (('A',R(2803,10**7),(R(2,10**7),R(29,10**6),R(2803,10**7),R(2803,10**4))),('B',R(247,10**5),(R(2,10**7),R(35,10**5),R(247,10**5),R(247,100)))):
    ref=None
    for x in cs:
        e=I.diffs({c1:x,c2:C2,c3:-x,c4:R(2,10**7)-x,**G},('v2',)); ref=ref or e; print('(2)',nm,'c1=%.3g'%float(x),'identical to c1=2e-7:',all(sp.cancel(a-b)==0 for k in e for a,b in zip(e[k],ref[k])),flush=True)
K=quad(L).subs({c3:-c1,c4:I.c14-c1,**G}).subs(q,1); keep=[i for i in range(13) if NAMES[i] not in('v1','v2')]
print('(3) indices: the code uses u^m; khronon needs u_i=d_i chi, i.e. u_T(lower)=0 -> v^i_T=h_0i^T (from u_i=g_i0+g_ij v^j)')
# impose v1=h01, v2=h02 (signature +---: u_1=h01-v1)
S=sp.eye(13)[:, :]; S=S.as_mutable()
for v_,h_ in (('v1','h01'),('v2','h02')): i,j=NAMES.index(v_),NAMES.index(h_); S[i,i]=0; S[i,j]=1
Kr=(S.T*K*S).extract(keep,keep).applyfunc(sp.expand)
Wf=inverse(K); hh=[i for i in range(10)]
from sympy.polys.matrices import DomainMatrix
Wk=sp.zeros(13); nk=[NAMES[i] for i in keep]
for b in (['h00','h03','h33','h11','h22','v3'],['h01','h13'],['h02','h23'],['h12']):
    i=[nk.index(x) for x in b]; inv=DomainMatrix.from_Matrix(Kr.extract(i,i)).to_field().inv().to_Matrix()
    for a,x in enumerate(b):
        for c,y in enumerate(b): Wk[NAMES.index(x),NAMES.index(y)]=inv[a,c]
D=(Wf-Wk).extract(hh,hh).applyfunc(lambda x:sp.cancel(sp.together(x)))
print('    <h h>(general vector) - <h h>(khronon), all 10x10 components, symbolic c1,c2,c14, gauge (3/2,7/5,3/4): zero =',D==sp.zeros(10),flush=True)
