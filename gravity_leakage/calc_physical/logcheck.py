"""Numeric check of logs.py: exact finite (p,m) forward amplitude contracted with h*, mp precision, 4th-order part by Richardson,
frequency integral by quadrature. gamma matrices explicit for the fermion; metric functions differentiated numerically."""
from mpmath import mp,mpf,mpc,matrix,quad,inf,pi,sqrt,legendre
import numpy as np, sys
mp.dps=30
def nodes(n):
    x,w=np.polynomial.legendre.leggauss(n); out=[]
    for a,b in zip(x,w):   # polish
        a=mpf(float(a)); a=mp.findroot(lambda t:legendre(n,t),a); d=mp.diff(lambda t:legendre(n,t),a); out.append((a,2/((1-a*a)*d*d)))
    return out
ND=nodes(5)
eta=[1,-1,-1,-1]
def amp(A,w,E,p,m,xi,c):
    sn=sqrt(1-c*c); a=w*w+1
    g1=[a,1,1,0]   # h_{mu mu}
    f=lambda x:[eta[i]+x*g1[i] for i in range(4)]
    sq=lambda x: sqrt((1+a*x)*(1-x)**2)
    d1=lambda F:mp.diff(F,0); d2=lambda F:mp.diff(F,0,2)
    kl=[w,0,0,-1]; tot=0
    if A in 'S':
        G=[(d1(lambda x:sq(x)/f(x)[i]),d2(lambda x:sq(x)/f(x)[i])) for i in range(4)]; q0,q2_=d1(sq),d2(sq)
        pl=[E,-p*sn,0,-p*c]; R1=w*w*a-(w*w-1)*(a-2)
        tot=sum(G[i][1]*pl[i]**2 for i in range(4))-q2_*m*m
        for s in (1,-1):
            q=[pl[i]+s*kl[i] for i in range(4)]; J=sum(G[i][0]*q[i]*pl[i] for i in range(4))-q0*m*m+xi*R1
            tot-=J*J/(sum(eta[i]*q[i]**2 for i in range(4))-m*m)
    if A=='F':
        I2=np.eye(2); Z2=np.zeros((2,2)); sg=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
        gam=[np.block([[I2,Z2],[Z2,-I2]])]+[np.block([[Z2,x],[-x,Z2]]) for x in sg]
        gam=[matrix(x.tolist()) for x in gam]; I=mp.eye(4)
        ee=lambda i:(lambda x: sq(x)/sqrt(abs(1)*(f(x)[i]*eta[i])))
        V=[(d1(ee(i)),d2(ee(i))) for i in range(4)]; q0,q2_=d1(sq),d2(sq)
        pl=[E,-p*sn,0,-p*c]; sl=lambda v:sum((v[i]*gam[i] for i in range(4)),mp.zeros(4))   # v_i gamma^i, e_i^i>0
        P=sl(pl)+m*I; tr=lambda X:sum(X[i,i] for i in range(4))
        tot=tr(P*(sl([V[i][1]*pl[i] for i in range(4)])-q2_*m*I))/2
        for s in (1,-1):
            q=[pl[i]+s*kl[i] for i in range(4)]; W=sl([V[i][0]*(pl[i]+q[i])/2 for i in range(4)])-q0*m*I
            tot-=tr(P*W*(sl(q)+m*I)*W)/2/(sum(eta[i]*q[i]**2 for i in range(4))-m*m)
    if A=='V':
        n=[sn,0,c]; pl=[E,-p*sn,0,-p*c]
        for e in ([0,1,0],[-c,0,sn]):
            el=[0]+[-x for x in e]; F=[[pl[i]*el[j]-el[i]*pl[j] for j in range(4)] for i in range(4)]
            W=[[ (d1(lambda x:sq(x)/f(x)[i]/f(x)[j]),d2(lambda x:sq(x)/f(x)[i]/f(x)[j])) for j in range(4)] for i in range(4)]
            t=-sum(W[i][j][1]*F[i][j]**2 for i in range(4) for j in range(4))/2
            for s in (1,-1):
                q=[pl[i]+s*kl[i] for i in range(4)]; J=[-sum(q[i]*W[i][j][0]*F[i][j] for i in range(4)) for j in range(4)]
                t+=sum(eta[j]*J[j]**2 for j in range(4))/sum(eta[i]*q[i]**2 for i in range(4))
            tot+=t/2
    return tot
def n4(A,y,pr,mr,xi):
    """4th-order part, scale lam: f=lam^0 a0+lam^2 a2+lam^4 a4+lam^6.. (odd vanish after averaging)"""
    def f(l): 
        p,m=l*pr,l*mr; E=sqrt(p*p+m*m); return sum(wt/2*amp(A,1j*y,E,p,m,xi,c) for c,wt in ND)
    h=mpf('0.004'); xs=[h*j for j in range(1,7)]; M=matrix(6,6); b=matrix(6,1)
    for i,x in enumerate(xs):
        b[i]=f(x)
        for j in range(6): M[i,j]=x**(2*j)
    return (mp.lu_solve(M,b)[2]).real
if __name__=='__main__':
    import sympy as sp
    from logs import scalar,fermion,photon,avg,E,p,m,w,xi
    for A,fn,cases in (('S',scalar,((1,0,0),(1,.7,0),(1,.7,.25))),('F',fermion,((1,0,0),(1,.7,0))),('V',photon,((1,0,0),))):
        r=avg(fn()); r=r.subs(m,0) if A=='V' else r
        for pr,mr,x in cases:
            for yy in (.5,3.):
                a=n4(A,mpf(yy),mpf(pr),mpf(mr),mpf(x)); b=complex(r.subs({w:sp.I*yy,p:pr,m:mr,xi:x})).real
                print(A,'p,m,xi=',pr,mr,x,'y=',yy,' numeric',mp.nstr(a,10),' symbolic',round(b,10))
