"""Strong coupling at finite c1: dependence on the excluded forward/backward angle.
Independent of strong_fast.py: the covariant action (c1,c2,c3=-c1,c4=c14-c1) is expanded numerically, and the khronon uses u=grad T/|grad T|.
A general vector lets two waves exchange a gapless spin-1 wave, so the 2->2 amplitudes grow as 1/sin^2(theta) and the s-wave average diverges logarithmically.
LL->LL, in units k^2/M^2 c2^.5 c14^-1.5 and for c14<<c1,c2<<1:  4-2(c2/c1)(1+cos^2)/sin^2 .
strong_fast.py averages with a 10-point Gauss rule, which acts like a cut at about 6 degrees. Here the cut is explicit."""
import numpy as np
from mpmath import mp,mpf,mpc,matrix
mp.dps=50
g=[1,-1,-1,-1]
class P: # multilinear polynomial in eps_i, dict mask->coef ; momentum lookups global
    def __init__(s,d): s.d=d
    def __add__(a,b):
        if not isinstance(b,P): b=P({0:mpc(b)})
        r=dict(a.d)
        for k,v in b.d.items(): r[k]=r.get(k,0)+v
        return P(r)
    __radd__=__add__
    def __mul__(a,b):
        if not isinstance(b,P): return P({k:v*b for k,v in a.d.items()})
        r={}
        for k,v in a.d.items():
            for l,w in b.d.items():
                if k&l==0: r[k|l]=r.get(k|l,0)+v*w
        return P(r)
    __rmul__=__mul__
    def __neg__(a): return a*(-1)
    def __sub__(a,b): return a+(-b)
def D(A,m,K): return P({S:-1j*g[m]*K[S][m]*v if m==0 else 1j*K[S][m]*v for S,v in A.d.items() if S})  # d_mu of exp(-i w t + i k x)
def sqrtinv(X,p): # (1+X)^p to 4th order
    r=P({0:mpc(1)}); t=P({0:mpc(1)}); c=mpf(1)
    for n in range(1,5): t=t*X; c=c*(p-n+1)/n; r=r+t*c
    return r
def Ksum(legs):
    n=len(legs); return {S:[sum((legs[i][m] for i in range(n) if S>>i&1),mpf(0)) for m in range(4)] for S in range(1<<n)}
def lag(ul,K,c): # ul lower-index u_mu
    c1,c2,c3,c4=c; du=[[D(ul[n],m,K) for n in range(4)] for m in range(4)]
    L=P({})
    for a in range(4):
        for m in range(4):
            L=L+du[a][m]*du[a][m]*(c1*g[a]*g[m])+du[a][m]*du[m][a]*(c3*g[a]*g[m])
    div=P({})
    for a in range(4): div=div+du[a][a]*g[a]
    L=L+div*div*c2
    for m in range(4):
        acc=P({})
        for a in range(4): acc=acc+ul[a]*du[a][m]*g[a]
        L=L+acc*acc*(c4*g[m])
    return L*mpf(-0.5)
def u_khr(K,n,amps):
    chi=P({1<<i:mpc(amps[i]) for i in range(n)}); dT=[D(chi,m,K) for m in range(4)]; dT[0]=dT[0]+1
    X=(D(chi,0,K)*2)
    for m in range(4): X=X+D(chi,m,K)*D(chi,m,K)*g[m]
    N=sqrtinv(X,mpf(-1)/2); return [d*N for d in dT]
def u_vec(K,n,pol): # pol: u_i lower
    ui=[P({1<<i:mpc(pol[i][j]) for i in range(n)}) for j in range(3)]
    X=P({})
    for x in ui: X=X+x*x
    return [sqrtinv(X,mpf(1)/2)]+ui
def V(legs,kind,c,data):
    K=Ksum(legs); n=len(legs); u=u_khr(K,n,data) if kind=='k' else u_vec(K,n,data); return lag(u,K,c).d.get((1<<n)-1,mpc(0))
def amp(legs,kind,c,data):
    tot=V(legs,kind,c,data)
    for a,b,e,f in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        q=[legs[a][m]+legs[b][m] for m in range(4)]; mq=[-x for x in q]
        if kind=='k':
            Kq=V([mq,q],'k',c,[1,1]); tot-=V([legs[a],legs[b],mq],'k',c,[data[a],data[b],1])*V([legs[e],legs[f],q],'k',c,[data[e],data[f],1])/Kq
        else:
            E=[[1,0,0],[0,1,0],[0,0,1]]
            A=matrix([V([legs[a],legs[b],mq],'v',c,[data[a],data[b],x]) for x in E]); B=matrix([V([legs[e],legs[f],q],'v',c,[data[e],data[f],x]) for x in E])
            KK=matrix(3,3)
            for i in range(3):
                for j in range(3): KK[i,j]=V([mq,q],'v',c,[E[i],E[j]])
            tot-=(A.T*mp.inverse(KK)*B)[0]
    return tot
def cm(cos,c1,c2,c14,kind): # LL->LL, k=1, units k^2/M^2 c2^.5 c14^-1.5, canonical (M^2/2)c14 k^2|chi'|^2 -> phi=M sqrt(c14) k chi ; v^-3 factor
    s=mp.sqrt(c2/c14); sn=mp.sqrt(1-cos*cos); eps=mpf(10)**-12; nm=lambda v:mp.sqrt(sum(x*x for x in v))
    k1=[mpf(0),mpf(0),mpf(1)]; k2=[eps,2*eps,-1+3*eps]; P_=[a+b for a,b in zip(k1,k2)]; W=nm(k1)+nm(k2); n=[sn,mpf(0),mpf(cos)]
    r=(W*W-nm(P_)**2)/(2*(W-sum(a*b for a,b in zip(P_,n)))); k3=[r*x for x in n]; k4=[a-b for a,b in zip(P_,k3)]; legs=[]; pol=[]
    for sg,v in zip((1,1,-1,-1),(k1,k2,k3,k4)): legs.append([sg*s*nm(v)]+[sg*x for x in v]); pol.append([1j*sg*x for x in v])
    c=(c1,c2,-c1,c14-c1); a=amp(legs,kind,c,[1]*4 if kind=='k' else pol)
    a=a/c14**2/s**3  # M^2 * (1/(M sqrt(c14)))^4
    return a/(mp.sqrt(c2)*c14**mpf(-1.5))
def Mij(i,j,z,c1,c14,c2):
    c=(c1,c2,-c1,c14-c1); l,t=mp.sqrt(c2/c14),mp.sqrt(c1/c14); eps=mpf(10)**-13
    def pr(kind,cos,sg):
        sn=mp.sqrt(1-cos*cos); n=[sn,mpf(0),cos]; e1=[cos,mpf(0),-sn]; e2=[mpf(0),mpf(1),mpf(0)]; k=1/(l if kind=='L' else t); r=1/mp.sqrt(2)
        lg=lambda s,p:([sg*mpf(1)]+[sg*s*k*x for x in n],p)
        if kind=='L': return [(1,lg(1,[1j*sg*x for x in n]),lg(-1,[-1j*sg*x for x in n]))]
        if kind=='T+': return [(r,lg(1,e1),lg(-1,e1)),(r,lg(1,e2),lg(-1,e2))]
        return [(r,lg(1,e1),lg(-1,e2)),(-r,lg(1,e2),lg(-1,e1))]
    tot=0
    for a,x1,x2 in pr(i,mpf(1),1):
        for b,y1,y2 in pr(j,mpf(z),-1): tot+=a*b*amp([x1[0],x2[0],y1[0],y2[0]],'v',c,[x1[1],x2[1],y1[1],y2[1]])
    return (tot/c14**2).real

def pw(i,j,c1,c14,c2,z0s):       # J=0 partial wave over |cos|<z0, coefficient of w^2/M^2 ; variable artanh(cos)
    v=lambda q:mp.sqrt((c2 if q=='L' else c1)/c14); nf=(32*mp.pi)*(v(i)*v(j))**mpf(1.5)
    ys=[mpf(0)]+sorted(mp.atanh(z) for z in z0s); x,w=np.polynomial.legendre.leggauss(7); cum=[0.]
    for a,b in zip(ys,ys[1:]):
        t=0
        for xx,ww in zip(x,w): z=mp.tanh((a+b)/2+(b-a)/2*mpf(xx)); t+=mpf(ww)*Mij(i,j,z,c1,c14,c2)*(1-z*z)
        cum.append(cum[-1]+float(t*(b-a)/2/nf))
    d={float(y):c for y,c in zip(ys,cum)}; return [d[float(mp.atanh(z))] for z in z0s]
ANG=(10,6,3,1,.1); CH=(('L','L'),('L','T+'),('T+','T+'),('T-','T-'))
def job(a):
    nm,c2,c1=a; c1,c2,c14=mpf(c1),mpf(c2),mpf('2e-7'); z0=[mp.cos(mp.radians(q)) for q in ANG]; R=[pw(*ch,c1,c14,c2,z0) for ch in CH]
    u=float(c14)**.75*float(c2)**-.25; l,t=float(mp.sqrt(c2/c14)),float(mp.sqrt(c1/c14)); k=lambda a,v:np.sqrt(.5/abs(a))/v/u; o=[]
    for n,q in enumerate(ANG):
        LL,LT,TT,OO=[r[n] for r in R]; ev=np.abs(np.linalg.eigvalsh([[LL,LT],[LT,TT]])).max(); s=(k(LL,l),k(TT,t),k(OO,t),k(ev,t))
        o.append('%s c1/c2=%.3g cut %4.1f deg: LL %.3f TT even %.3f odd %.2f coupled %.3f | smallest %.3f = %.2e GeV'%(nm,float(c1/c2),q,*s,min(s),min(s)*u*2.4e18))
    return '\n'.join(o)
if __name__=='__main__':
    from multiprocessing import Pool
    print('== khronon, and general vector with c1->oo: LL amplitude at cos=0, .3, .7')
    for c2 in ('2.803e-4','2.47e-3'): print('  c2=%s'%c2,[mp.nstr(cm(mpf(z),mpf(0),mpf(c2),mpf('2e-7'),'k').real,7) for z in (0,.3,.7)],[mp.nstr(cm(mpf(z),mpf('1e6'),mpf(c2),mpf('2e-7'),'v').real,7) for z in (0,.3,.7)])
    print('== finite c1 (B, c1=3.5e-4): (amplitude-4)(c1/c2) sin^2 against -2(1+cos^2)')
    for z in ('0','.5','.9','.99','.999'): z=mpf(z); print('  cos=%s  %.4f  %.4f'%(mp.nstr(z,3),float((cm(z,mpf('3.5e-4'),mpf('2.47e-3'),mpf('2e-7'),'v').real-4)*mpf('3.5e-4')/mpf('2.47e-3')*(1-z*z)),float(-2*(1+z*z))))
    print('== wave number at |a0|=1/2 in units M c14^.75 c2^-.25, c14=2e-7')
    with Pool(4) as p:
        for r in p.imap(job,[('A','2.803e-4','2.9e-5'),('A','2.803e-4','2.803e-4'),('B','2.47e-3','3.5e-4'),('B','2.47e-3','2.47e-3')]): print(r,flush=True)
