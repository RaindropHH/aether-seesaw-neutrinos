"""Independent numerical check. Long-wavelength wave in a random metric: effective medium (homogenisation).
Uses no expansion code from matter.py/kernels.py: second-order metric functions are obtained by finite differences of the
exact sqrt(-g) g^-1, sqrt(-g) g^-1 g^-1, sqrt(-g) e. Off-shell (constant dphi, constant F, dSigma/dp). Random gauge."""
import numpy as np, sympy as sp, itertools, sys
from propagator import quad,L,w,q,c1,c2,c3,c4,g0,g1,be,PAIRS
Kf=sp.lambdify((w,q,c1,c2,c3,c4,g0,g1,be),quad(L),'numpy')
eta=np.diag([1.,-1,-1,-1]); I4=np.eye(4)
def basis(i):
    h=np.zeros((4,4)); a,b=PAIRS[i]; h[a,b]=h[b,a]=1; return h
def funcs(h):
    g=eta+h; gi=np.linalg.inv(g); sg=np.sqrt(-np.linalg.det(g))
    X=np.linalg.inv(I4+eta@h)                       # (eta g)^-1 ; e^mu_a = sqrt(X) eta
    lam,U=np.linalg.eig(X); e=(U@np.diag(np.sqrt(lam.astype(complex)))@np.linalg.inv(U)).real@eta
    return sg*gi, sg*np.einsum('ma,nb->mnab',gi,gi), sg*e
EPS=2e-3
def d1(h):  # 4th-order
    f=lambda x:funcs(x*h); return [(8*(a-b)-(c-d))/(12*EPS) for a,b,c,d in zip(f(EPS),f(-EPS),f(2*EPS),f(-2*EPS))]
def d2(h):  # coefficient of eps^2
    f=lambda x:funcs(x*h); return [(16*(a+b)-(c+d)-30*z)/(24*EPS**2) for a,b,c,d,z in zip(f(EPS),f(-EPS),f(2*EPS),f(-2*EPS),f(0))]
B=[basis(i) for i in range(10)]
D1=[d1(b) for b in B]
D2={}
for i in range(10):
    D2[i,i]=d2(B[i])
for i in range(10):
    for j in range(i): D2[i,j]=D2[j,i]=[(x-y-z)/2 for x,y,z in zip(d2(B[i]+B[j]),D2[i,i],D2[j,j])]
def speeds(k4,qq,C,G):
    """integrand contributions dv_s(k) for scalar(xi=0), photon, fermion"""
    W=-2*np.linalg.inv(np.array(Kf(1j*k4,qq,*C,*G),dtype=complex))[:10,:10]
    k=np.array([1j*k4,0,0,qq]); kl=eta@k; k2=k@kl
    S2=np.zeros((4,4),complex); X2=np.zeros((4,)*4,complex); E2=np.zeros((4,4),complex)
    for i in range(10):
        for j in range(10):
            if abs(W[i,j])<1e-14: continue
            S2+=W[i,j]*D2[i,j][0]; X2+=W[i,j]*D2[i,j][1]; E2+=W[i,j]*D2[i,j][2]
    # scalar: C^{mn}=<B>-<A k k A>/k2
    Ak=np.array([D1[i][0]@kl for i in range(10)])
    S2-=np.einsum('ij,im,jn->mn',W,Ak,Ak)/k2
    vs=-(S2[0,0]+(S2[1,1]+S2[2,2]+S2[3,3])/3)/2
    # photon: L=-1/4 chi FF ; quadratic form for const F0
    chi1=np.array([D1[i][1] for i in range(10)])
    def Leff(F):
        val=-0.25*np.einsum('mnab,mn,ab->',X2,F,F)
        J=-np.einsum('m,imnab,ab->in',kl,chi1,F)            # cross term L= A1_n* J^n ; response with propagator
        # K_A^-1=-eta/k2 ; L2=-1/2 J K^-1 J
        return val+0.5*np.einsum('ij,in,jm,nm->',W,J,J,eta)/k2
    eps=0;mu=0
    for i in range(1,4):
        F=np.zeros((4,4)); F[i,0]=1;F[0,i]=-1; eps+=2*Leff(F)/3
    for i,j in ((1,2),(2,3),(3,1)):
        F=np.zeros((4,4)); F[i,j]=1;F[j,i]=-1; mu+=-2*Leff(F)/3
    # A1 J coupling: chi1 antisymmetrised is automatic since F antisymmetric and chi_mnab F_ab antisym in mn
    vg=(mu-eps)/2
    # fermion: Sigma_a gamma^a
    A1=np.array([D1[i][2] for i in range(10)])               # A[mu,a]
    def Sig(p):                                              # returns upper-a components of coefficient (index a upper)
        qv=p+k; ql=eta@qv; a=np.einsum('ima,m->ia',A1,eta@(2*p+k)/2)     # a^a (a index raised by e^mu_a eta)
        al=a@eta; q2=qv@ql
        aq=a@ql
        t=np.einsum('ij,i,ja->a',W,aq,a)*2-np.einsum('ij,ib,jb->',W,a,al)*qv
        return np.einsum('ma,m->a',E2,eta@p)-t/q2
    h=1e-3
    dS=lambda m: (8*(Sig(h*I4[m])-Sig(-h*I4[m]))-(Sig(2*h*I4[m])-Sig(-2*h*I4[m])))[m]/(12*h)
    al=dS(0); bb=sum(dS(i) for i in (1,2,3))/3               # coefficient gamma_a Sig^a: Sig^0=al p^0, Sig^i=bb p^i
    vf=bb-al
    return np.array([vs,vg,vf])
def angular(C,G,n=400):
    """A for O(4) cutoff: (2/pi) int_0^pi sin^2 th I(k4=cos, q=sin)"""
    x,wt=np.polynomial.legendre.leggauss(n); th=np.pi/4*(x+1); wt=wt*np.pi/4  # 0..pi/2, symmetric
    r=sum(2*ww*np.sin(t)**2*speeds(np.cos(t),np.sin(t),C,G) for t,ww in zip(th,wt))*2/np.pi
    return r.real
def closed(C2,C14):
    s=np.sqrt(C2*(2-C14)/(C14*(2+3*C2)))
    AH=-2*C2*(s+5)/(3*s*(3*C2+2)*(s+1)**2); Af=-C2*(3*s*s+9*s+8)/(6*s*(3*C2+2)*(s+1)**3); return s,AH,Af
if __name__=='__main__':
    for C2,C14,C1 in ((0.3,0.2,0.1),(0.5,0.05,0.4),(0.1,0.3,-0.05)):
        for G in ((1,1,1),(1.7,0.6,0.8)):
            r=angular((C1,C2,-C1,C14-C1),G,80); s,AH,Af=closed(C2,C14)
            print(f'c2={C2} c14={C14} c1={C1} gauge={G}: H-g {r[0]-r[1]:+.8f} (closed {AH:+.8f})   f-g {r[2]-r[1]:+.8f} (closed {Af:+.8f})  photon alone {r[1]:+.5f}',flush=True)
