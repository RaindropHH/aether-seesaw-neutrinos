"""Expand M_s(p;k) to O(lam^4) (p->lam p, m->lam m), average over directions of p and polarisation.
Output: Q[s][order][(A,B)] with <M_s> = sum_{A<=B} W_AB * Q_AB."""
import sympy as sp, pickle, sys
from multiprocessing import Pool
from matter import *
from propagator import PAIRS,w,q
lam,p0,P,ct,st,cf,sf,mu,K2,xi=sp.symbols('lam p0 P ct st cf sf mu K2 xi')
kv=sp.Matrix([w,0,0,q]); pv=lam*sp.Matrix([p0,P*st*cf,P*st*sf,P*ct])
eps=[sp.Matrix([0,ct*cf,ct*sf,-st]),sp.Matrix([0,-sf,cf,0])]
PK=p0*w-P*ct*q
def avg(e):
    """average over azimuth and cos(theta)"""
    po=sp.Poly(sp.expand(e),st,cf,sf,ct); r=0
    for (a,b,c,d),co in po.terms():
        if b%2 or c%2: continue
        # azimuth <cos^b sin^c>
        az=sp.factorial2(b-1)*sp.factorial2(c-1)/sp.factorial2(b+c) if b+c>0 else sp.Integer(1)
        if b+c>0: az=sp.factorial2(b-1 if b else -1)*sp.factorial2(c-1 if c else -1)/sp.factorial2(b+c)
        assert a%2==0
        f=sp.integrate(sp.expand((1-ct**2)**(a//2)*ct**d),(ct,-1,1))/2
        r+=co*az*f
    return sp.expand(r)
def onshell(e,massive):
    po=sp.Poly(sp.expand(e),p0); r=0
    for (n,),co in po.terms():
        assert n%2==0,(n,co)
        r+=co*(P**2+(mu if massive else 0))**(n//2)
    return sp.expand(r)
def job(a):
    s,(i,j)=a
    x,y=sp.symbols('x y'); h=sp.zeros(4)
    A,B=PAIRS[i],PAIRS[j]
    if i==j: h[A]=x; h[A[::-1]]=x
    else: h[A]=x; h[A[::-1]]=x; h[B]=y; h[B[::-1]]=y
    pick=(lambda e: sp.expand(e).coeff(x,2)) if i==j else (lambda e: sp.expand(e).coeff(x,1).coeff(y,1))
    m2=lam**2*mu
    if s=='H': ts=[scalar(h,pv,kv,xi,m2)]; wt=1
    if s=='f': ts=[fermion(h,pv,kv,m2)]; wt=1
    if s=='g': ts=[photon(h,pv,kv,e) for e in eps]; wt=sp.Rational(1,2)
    out={2:0,4:0}
    for sg,num,_ in ts:
        sg=pick(sg); num=pick(num)
        po=sp.Poly(num,lam)
        for o in (2,4):
            r=sp.expand(sg).coeff(lam,o)
            # (p+k)^2-m^2 = K2 + 2 lam PK on shell
            for (n,),co in po.terms():
                if n<=o: r+=co*(-2*PK)**(o-n)/K2**(o-n+1)
            out[o]+=wt*r
    res={}
    for o in out:
        e=out[o].subs(sf**2,1-cf**2) if False else out[o]
        res[o]=onshell(avg(e),s!='g')
    return (s,(i,j)),res
# nonzero <hh> blocks (indices into PAIRS): scalar 00,03,33,11,22 ; vector (01,13),(02,23) ; tensor 12
idx={'00':0,'01':1,'02':2,'03':3,'11':4,'12':5,'13':6,'22':7,'23':8,'33':9}
blk=[['00','03','33','11','22'],['01','13'],['02','23'],['12']]
if __name__=='__main__':
    prs=[(idx[b[i]],idx[b[j]]) for b in blk for i in range(len(b)) for j in range(i,len(b))]
    jobs=[(s,p) for s in 'Hfg' for p in prs]
    with Pool(4) as po: R=dict(po.map(job,jobs,chunksize=1))
    pickle.dump(R,open('kernels.pkl','wb')); print(len(R),'kernels'); print(R[('g',(0,0))]); print(R[('H',(5,5))][2]); print(R[('f',(5,5))][2]);print(R[('g',(5,5))][2])
