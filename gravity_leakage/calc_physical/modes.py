"""Step 1. Quadratic Einstein-aether action, k along z, signature (+,-,-,-).
L = -(M^2/2)[R + c1 (D_a u_m)^2 + c2 (D.u)^2 + c3 D_a u^m D_m u^a + c4 (u.D u)^2], M=1 here (reduced Planck).
Fields ~ e^{-i w t + i k z}. Quadratic form  L2 = 1/2 X^dag K X  (time averaged convention: d_mu -> -i k_mu).
Returns K for 10 metric components + 3 aether components w^i (u^0 = 1 - h00/2)."""
import sympy as sp
w,k=sp.symbols('w k',real=True)
c1,c2,c3,c4=sp.symbols('c1 c2 c3 c4',real=True)
eta=sp.diag(1,-1,-1,-1)
kl=[w,0,0,-k]          # k_mu (lower): phase e^{-i k_mu x^mu}
ku=[w,0,0,k]
pairs=[(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
def hsyms(tag):
    s=sp.symbols(' '.join(f'{tag}{a}{b}' for a,b in pairs))
    H=sp.zeros(4,4)
    for (a,b),x in zip(pairs,s): H[a,b]=x;H[b,a]=x
    return list(s),H
hs,H=hsyms('h'); hb,Hb=hsyms('b')         # b = complex conjugate amplitudes
ws=list(sp.symbols('w1 w2 w3')); wb=list(sp.symbols('v1 v2 v3'))
def lin(H,W,kk):
    """linear D_a u^m for amplitude with derivative d_a -> -i kk_a"""
    I=sp.I
    d=lambda a,X:-I*kk[a]*X
    u=[-H[0,0]/2]+list(W)
    A=sp.zeros(4,4) # A[a,m] = D_a u^m
    for a in range(4):
        for m in range(4):
            G=sp.Rational(1,2)*eta[m,m]*(d(a,H[m,0])+d(0,H[m,a])-d(m,H[a,0]))
            A[a,m]=d(a,u[m])+G
    return A
def bil():
    """return bilinear form B(b,h) such that L2 = 1/2 * [B] with K=d2B/db dh"""
    r=range(4); e=eta
    km=[-x for x in kl]
    hu=e*H*e; hbu=e*Hb*e
    k2=w**2-k**2
    tr=sum(e[a,a]*H[a,a] for a in r); trb=sum(e[a,a]*Hb[a,a] for a in r)
    hh=sum(H[a,b]*hbu[a,b] for a in r for b in r)
    # d_l h d^l h -> k^2 |h|^2 ;  dm h^{mn} dn h -> kk h tr
    kh=[sum(ku[a]*H[a,b] for a in r) for b in r]; khb=[sum(ku[a]*Hb[a,b] for a in r) for b in r]
    khk=sum(kh[b]*ku[b] for b in r); khkb=sum(khb[b]*ku[b] for b in r)
    # L_EH=(1/8)[(dh)^2-(d tr)^2+2 d_m h^mn d_n tr -2 (d_m h^{ml})^2]; quadratic Q -> 1/2 X^dag K X
    EH=sp.Rational(1,8)*2*(k2*hh-k2*tr*trb+(khk*trb+khkb*tr)-2*sum(e[b,b]*kh[b]*khb[b] for b in r))
    A=lin(H,ws,kl); B=lin(Hb,wb,km)
    t1=sum(e[a,a]*e[m,m]*A[a,m]*B[a,m] for a in r for m in r)
    t2=sum(A[a,a] for a in r)*sum(B[a,a] for a in r)
    t3=sum(A[a,m]*B[m,a] for a in r for m in r)
    t4=sum(e[m,m]*A[0,m]*B[0,m] for m in r)
    AE=-sp.Rational(1,2)*2*(c1*t1+c2*t2+c3*t3+c4*t4)
    return sp.expand(EH+AE)
def K():
    b=bil(); X=hs+ws; Y=hb+wb
    return sp.Matrix(13,13,lambda i,j: sp.expand(sp.diff(b,Y[i],X[j])))
if __name__=='__main__':
    KK=K()
    # gauge invariance: dh_mn = k_m xi_n + k_n xi_m (times -i), delta u^m = -(xi.d u - u.d xi)= u^0 d_0 xi^m
    xi=sp.symbols('x0:4'); g=[]
    for (a,b) in pairs: g.append(kl[a]*xi[b]+kl[b]*xi[a])
    # h->L_xi g : u^m -> L_xi u^m = -d_0 xi^m
    for i in (1,2,3): g.append(-kl[0]*eta[i,i]*xi[i])
    print('gauge residual', sp.simplify(KK*sp.Matrix(g)).T)
    c13,c14=sp.symbols('c13 c14')
    ix={p:i for i,p in enumerate(pairs)}
    # spin-2: h12
    print('spin2', sp.factor(KK[ix[(1,2)],ix[(1,2)]]))
    # spin-1: gauge h13=0: h01,w1
    v=[ix[(0,1)],10]; Kv=KK.extract(v,v); print('spin1 det', sp.factor(Kv.det()))
    # spin-0: gauge h03=h33=0 : h00, psi (h11=h22=psi), w3
    P=sp.zeros(13,3); P[ix[(0,0)],0]=1; P[ix[(1,1)],1]=1;P[ix[(2,2)],1]=1; P[12,2]=1
    Ks=(P.T*KK*P).applyfunc(sp.expand); print('spin0 K',Ks); print('spin0 det', sp.factor(Ks.det()))
