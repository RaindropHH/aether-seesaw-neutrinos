"""Quadratic Einstein-aether action about eta, u=(1,0,0,0); metric (+,-,-,-).
S = -(M^2/2) int sqrt(-g) [R + c1 (D_a u^m)(D^a u_m) + c2 (D.u)^2 + c3 D_a u^m D_m u^a + c4 (u.D u)^2],  u^2=1
g = eta + h (lower indices), u^m = (1,0)+v^m; linear constraint v^0 = -h00/2 (D u=0 on the background, so
only the linear part of D u and the linear constraint enter the quadratic action).
Lower-index momentum k_a=(w,0,0,-q). Returned matrices are for L/(M^2/2) = 1/2 Phi(-k).K.Phi(k)."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix
w,q=sp.symbols('w q')
c1,c2,c3,c4=sp.symbols('c1 c2 c3 c4')
g0,g1,be=sp.symbols('g0 g1 beta')      # gauge fixing strengths g0=1/alpha_time, g1=1/alpha_space
eta=sp.diag(1,-1,-1,-1)
PAIRS=[(a,b) for a in range(4) for b in range(a,4)]
H=sp.symbols('h00 h01 h02 h03 h11 h12 h13 h22 h23 h33'); V=sp.symbols('v1 v2 v3')
FIELDS=list(H)+list(V); NAMES=[str(f) for f in FIELDS]
hl=sp.zeros(4)
for s,(a,b) in zip(H,PAIRS): hl[a,b]=s; hl[b,a]=s
kl=sp.Matrix([w,0,0,-q]); ku=eta*kl
def EH(h):
    hu=eta*h*eta; tr=(eta*h).trace(); k2=(kl.T*ku)[0]; d=h*ku; dd=(d.T*eta*d)[0]
    return sp.Rational(1,4)*k2*sum(hu[a,b]*h[a,b] for a in range(4) for b in range(4))-dd/2+(d.T*ku)[0]*tr/2-k2*tr**2/4
def Kae(h,v):
    x=sp.Matrix(4,4,lambda a,m: kl[a]*v[m]+sp.Rational(1,2)*eta[m,m]*(kl[a]*h[m,0]+kl[0]*h[m,a]-kl[m]*h[a,0]))
    t1=sum(eta[a,a]*eta[m,m]*x[a,m]**2 for a in range(4) for m in range(4))
    t2=sum(x[a,a] for a in range(4))**2
    t3=sum(x[a,m]*x[m,a] for a in range(4) for m in range(4))
    t4=sum(eta[m,m]*x[0,m]**2 for m in range(4))
    return c1*t1+c2*t2+c3*t3+c4*t4
def GF(h):
    d=h*ku; tr=(eta*h).trace(); F=[d[n]-be*kl[n]*tr/2 for n in range(4)]
    return g0*F[0]**2/2-g1*sum(F[i]**2 for i in (1,2,3))/2
VF=[-H[0]/2]+list(V)
L_noGF=sp.expand(EH(hl)-Kae(hl,VF)); L=sp.expand(L_noGF+GF(hl))
quad=lambda L: sp.hessian(L,FIELDS)
BLOCKS={'S':['h00','h03','h33','h11','h22','v3'],'V1':['h01','h13','v1'],'V2':['h02','h23','v2'],'T':['h12']}
ix=lambda ns:[NAMES.index(n) for n in ns]
def inverse(K):
    P=sp.zeros(13)
    for b in BLOCKS.values():
        i=ix(b); dm=DomainMatrix.from_Matrix(K.extract(i,i)).to_field(); inv=dm.inv().to_Matrix()
        for a,ia in enumerate(i):
            for c,ic in enumerate(i): P[ia,ic]=inv[a,c]
    return P
def det(K,b):
    i=ix(BLOCKS[b]); dm=DomainMatrix.from_Matrix(K.extract(i,i)); cp=dm.charpoly()
    return sp.factor(dm.domain.to_sympy(cp[-1])*(-1)**len(i))
if __name__=='__main__':
    xl=sp.Matrix(sp.symbols('x0:4')); dh=kl*xl.T+xl*kl.T; dv=[-kl[0]*eta[m,m]*xl[m] for m in range(4)]
    print('constraint compatible with diffeo:',sp.expand(dv[0]+dh[0,0]/2)==0)
    K0=quad(L_noGF); vec=sp.Matrix([dh[a,b] for a,b in PAIRS]+dv[1:])
    print('gauge invariance residual:',set((K0*vec).applyfunc(sp.expand)))
    K=quad(L)
    allowed={(a,b) for bl in BLOCKS.values() for a in bl for b in bl}
    print('block structure ok:',all(K[i,j]==0 or (NAMES[i],NAMES[j]) in allowed for i in range(13) for j in range(13)))
    c13=c1+c3;c14=c1+c4;c123=c1+c2+c3
    known={'T':1/(1-c13),'V1':(2*c1-c1**2+c3**2)/(2*c14*(1-c13)),'S':c123*(2-c14)/(c14*(1-c13)*(2+c13+3*c2))}
    print('TT normalisation h12:',sp.factor(K[ix(['h12'])[0],ix(['h12'])[0]]))
    import random; random.seed(1); R=lambda: sp.Rational(random.randint(1,40),random.randint(41,97))
    x=sp.symbols('x')
    for trial in range(4):
        C={c1:R(),c2:R(),c3:-R(),c4:R(),g0:R()+1,g1:R()+2,be:R()}
        for b in ('T','V1','S'):
            Kb=K.subs(C).subs(q,1); d=sp.Poly(sp.expand(det(Kb,b)),w)
            sp2=known[b].subs(C)
            print(trial,b,'det degree',d.degree(),' det at known pole =',sp.nsimplify(d.as_expr().subs(w,sp.sqrt(sp2))).expand(),
                  ' factors:',sp.factor(d.as_expr()) if trial==0 else '',flush=True)
