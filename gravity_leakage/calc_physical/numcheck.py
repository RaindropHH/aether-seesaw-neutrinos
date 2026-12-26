"""Independent numeric check: numpy, finite external momentum p, 13x13 K inverted with a random covariant-type gauge-fixing term,
numeric average over directions of p. Compare with closed form t_AB(y). No symbolic N used: metric expansion done by exact matrix functions + complex step-free polarization."""
import numpy as np, sympy as sp, pickle, modes
rng=np.random.default_rng(3); eta=np.diag([1.,-1,-1,-1]); pairs=modes.pairs
Kf=sp.lambdify((modes.w,modes.k,modes.c1,modes.c2,modes.c3,modes.c4),modes.K(),'numpy')
def bas(i):
    a,b=pairs[i]; m=np.zeros((4,4),complex); m[a,b]=m[b,a]=1; return m
def invsq(m,pw):  # function of matrix via series is not needed: use exact 2nd-order polarisation through finite matrices
    pass
def second(fun,X,Y,h=1e-3):
    """mixed second derivative d2 fun(aX+bY)/da db at 0, 4th order stencil"""
    c={1:2/3,-1:-2/3,2:-1/12,-2:1/12}
    return sum(c[i]*c[j]*fun(h*(i*X+j*Y)) for i in c for j in c)/h**2
def first(fun,X,h=1e-3):
    c={1:2/3,-1:-2/3,2:-1/12,-2:1/12}; return sum(c[i]*fun(h*i*X) for i in c)/h
def ginv(h): return np.linalg.inv(eta+h)
def sq(h): return np.sqrt(-np.linalg.det(eta+h)+0j)
def sG(h): return sq(h)*ginv(h)                      # sqrt g g^{mn}
def viel(h):                                        # sqrt g e_a^m (index a raised): e^{am}=eta^{ab}(1+eta h)^{-1/2}
    X=eta@h; I=np.eye(4); Y=I.copy().astype(complex); Z=(I+X).astype(complex)
    # Denman-Beavers for sqrt(1+X)
    A=(I+X).astype(complex); B=I.astype(complex)
    for _ in range(12): A,B=(A+np.linalg.inv(B))/2,(B+np.linalg.inv(A))/2
    return sq(h)*B@eta                               # (1+eta h)^{-1/2} eta = symmetric e^{m a}
def sGG(h): g=ginv(h); return sq(h)*np.einsum('ma,nb->mnab',g,g)
B=[bas(i) for i in range(10)]
c=lambda f:([first(f,b) for b in B],[[second(f,B[i],B[j]) for j in range(10)] for i in range(10)])
S1,S2=c(sG); F1,F2=c(viel); V1,V2=c(sGG)
def N(A,p,kl):
    """p,kl lower-index; exact in p. returns 10x10 N/T00-normalised (p^0=|p|)"""
    out=np.zeros((10,10),complex); ku=eta@kl; E=p[0]
    if A=='S':
        for i in range(10):
            for j in range(10): out[i,j]=p@S2[i][j]@p
        for s in (1,-1):
            q=p+s*kl; q2=q@eta@q; J=np.array([q@S1[i]@p for i in range(10)]); out-=np.outer(J,J)/q2
        return out/(2*E*E)
    if A=='F':
        for i in range(10):
            for j in range(10): out[i,j]=2*p@F2[i][j]@p
        for s in (1,-1):
            q=p+s*kl; q2=q@eta@q; m=(p+q)/2; a=np.array([m@F1[i] for i in range(10)]) # a^mu
            pa=a@p; qa=a@q; pq=p@eta@q
            T=2*(np.outer(pa,qa)+np.outer(qa,pa)-pq*(a@eta@a.T)); out-=T/q2
        return out/(2*E*E)
    if A=='V':
        n=-p[1:]/E; t=np.array([1.,.3,.2]); e1=np.cross(n,t); e1/=np.linalg.norm(e1); e2=np.cross(n,e1)
        for e in (e1,e2):
            el=np.array([0,*(-e)]); F=np.outer(p,el)-np.outer(el,p)
            for i in range(10):
                for j in range(10): out[i,j]+=-.5*np.einsum('mn,mnab,ab',F,V2[i][j],F)
            for s in (1,-1):
                q=p+s*kl; q2=q@eta@q; J=np.array([-np.einsum('m,mnab,ab->n',q,V1[i],F) for i in range(10)]); out+=J@eta@J.T/q2
        return out/(4*E*E)
def t(A,Bb,y,cs,p=1e-3,seed=0):
    r=np.random.default_rng(seed); w=1j*y; kl=np.array([w,0,0,-1.],complex)
    K=np.array(Kf(w,1.,*cs),complex)
    G=np.zeros((13,4),complex)
    for m in range(4):
        x=np.zeros(4); x[m]=1
        for i,(a,b) in enumerate(pairs): G[i,m]=kl[a]*x[b]+kl[b]*x[a]
        if m: G[9+m,m]=-kl[0]*eta[m,m]
    gf=r.normal(size=(4,13)); gfm=gf.astype(complex)
    # delta-function gauge gf.X=0 : bordered inverse
    big=np.block([[K,gfm.T],[gfm,np.zeros((4,4))]]); D=np.linalg.inv(big)[:10,:10]
    tot=0; x,wt=np.polynomial.legendre.leggauss(6); ph=2*np.pi*(np.arange(8)+.5)/8
    for c_,wc in zip(x,wt):
        for f in ph:
            sn=np.sqrt(1-c_*c_); n=np.array([sn*np.cos(f),sn*np.sin(f),c_]); pl=p*np.array([1,*(-n)])
            tot+=wc/2/8*np.trace(D@(N(A,pl,kl)-N(Bb,pl,kl)))
    return tot
if __name__=='__main__':
    res=pickle.load(open('traces.pkl','rb')); from trace import c1,c2,c13,c14,y; from matter import xi
    for cs in ((.03,.2,.05,.07),(1e-3,2.8e-4,-1e-3,-1e-3+2e-7),(.1,.3,-.1,-.05)):
        for P,(A,Bb) in (('SF','SF'),('VF','VF')):
            f=sum(res[P,a] for a in '210').subs({c1:cs[0],c2:cs[1],c13:cs[0]+cs[2],c14:cs[0]+cs[3],xi:0})
            for yy in (.4,2.):
                print(cs,P,yy,'numeric (2 random gauges, p=1e-3):',*[np.round(t(A,Bb,yy,cs,seed=s),6) for s in (0,1)],' closed form:',round(float(f.subs(y,yy)),6))
