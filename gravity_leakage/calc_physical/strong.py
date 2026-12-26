"""Step 6. Strong coupling of the spin-0 aether mode: tree 2->2 amplitude in the decoupling limit (flat metric, c13=0, hypersurface-orthogonal).
T=t+chi, u_m=d_m T/|dT|,  L/M^2 = 1/2[c14 a^2 - c2 (d.u)^2], a^2=-a_m a^m >0.
Exact multilinear algebra: fields = polynomials in nilpotent eps_i with plane waves e^{-i k_i x}."""
import numpy as np, itertools
from mpmath import mp, mpf, mpc
mp.dps=40
def mul(A,B,n=4):
    o={}
    for a,x in A.items():
        for b,z in B.items():
            if a&b==0: o[a|b]=o.get(a|b,0)+x*z
    return o
def add(*L):
    o={}
    for A in L:
        for a,x in A.items(): o[a]=o.get(a,0)+x
    return o
def sc(c,A): return {a:c*x for a,x in A.items()}
def lag(ks,c14,c2):
    """return dict subset->coefficient of L for chi=sum eps_i e^{-ik_i x}; ks list of (w,kx,ky,kz) upper"""
    n=len(ks); K={}
    for S in range(1<<n): K[S]=[sum((ks[i][m] for i in range(n) if S>>i&1),mpf(0)) for m in range(4)]
    d=lambda m,A:{S:(-1j*K[S][0] if m==0 else 1j*K[S][m])*x for S,x in A.items() if S}   # d_m e^{-iwt+ikx}
    chi={1<<i:mpc(1) for i in range(n)}
    dT=[d(m,chi) for m in range(4)]; dT[0]=add({0:mpc(1)},dT[0])
    g=[1,-1,-1,-1]
    X=add(*[sc(g[m],mul(dT[m],dT[m])) for m in range(4)])       # 1+eps
    e=dict(X); e[0]=e[0]-1; e={k:v for k,v in e.items() if k}
    P={0:mpc(1)}; inv={0:mpc(1)}; c=mpf(1)
    for j in range(1,5):
        P=mul(P,e); c=c*(-mpf(1)/2-(j-1))/j; inv=add(inv,sc(c,P))
    u=[mul(dT[m],inv) for m in range(4)]                         # lower
    div=add(*[sc(g[m],d(m,u[m])) for m in range(4)])
    a=[add(*[sc(g[l],mul(u[l],d(l,u[m]))) for l in range(4)]) for m in range(4)]
    a2=add(*[sc(-g[m],mul(a[m],a[m])) for m in range(4)])
    return add(sc(c14/2,a2),sc(-c2/2,mul(div,div)))
def amp(k,cos,c14,c2,frac=None,boost=0):
    s=mp.sqrt(mpf(c2)/c14); c=mpf(cos); sn=mp.sqrt(1-c*c)
    n=[(0,0,1),(0,0,-1),(sn,0,c),(-sn,0,-c)]
    sg=[1,1,-1,-1]
    ks=[[sg[i]*s*k]+[sg[i]*k*mpf(x) for x in n[i]] for i in range(4)]
    full=(1<<4)-1
    V4=lag(ks,mpf(c14),mpf(c2))[full]; tot=V4; ex=0
    for (a,b,c_,d_) in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        q=[ks[a][m]+ks[b][m] for m in range(4)]
        V=lag([ks[a],ks[b],[-x for x in q]],mpf(c14),mpf(c2))[7]
        W=lag([ks[c_],ks[d_],q],mpf(c14),mpf(c2))[7]
        q2=q[1]**2+q[2]**2+q[3]**2
        if abs(q2)<mpf(10)**-25: continue      # s channel at rest: K->0 with V->0, handled by boosting
        Kq=q2*(c14*q[0]**2-c2*q2)
        ex-=V*W/Kq
    tot+=ex
    Z=c14*k*k
    return tot/Z**2/s**3, V4/Z**2/s**3      # canonical, time rescaled; units k^2/M^2
def amp_gen(k1,k2,k3,c14,c2):
    """general kinematics, all incoming 3-momenta given (k4 fixed) - on-shell energies supplied"""
    pass
if __name__=='__main__':
    print('check L2:',lag([[mpf(3),0,0,mpf(2)],[-mpf(3),0,0,-mpf(2)]],mpf('.1'),mpf('.2'))[3],' expect',4*(.1*9-.2*4))
    for c14,c2 in ((mpf('2e-7'),mpf('2.8e-4')),(mpf('2e-7'),mpf('2.4e-3')),(mpf('2e-9'),mpf('2.8e-4')),(mpf('2e-11'),mpf('2.8e-4'))):
        s=mp.sqrt(c2/c14); nrm=mp.sqrt(c2)/c14**mpf(1.5)
        print('c14,c2,s',mp.nstr(c14,3),mp.nstr(c2,3),mp.nstr(s,5),' M\'/(k^2/M^2)/[c2^.5 c14^-1.5]:',[ (float(co),mp.nstr(amp(mpf(1),co,c14,c2)[0]/nrm,6),mp.nstr(amp(mpf(1),co,c14,c2)[1]/nrm,6)) for co in (0,.3,.7)])
