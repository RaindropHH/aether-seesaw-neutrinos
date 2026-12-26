"""Referee route 2: Einstein part. Exact forward on-shell amplitude at p=1e-3 k with explicit gamma matrices, exact metric functions (finite differences), de Donder <hh>."""
import numpy as np, scipy.linalg as sl
eta=np.diag([1.,-1,-1,-1]); I2=np.eye(2); s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1.+0j,-1])]
g=[np.kron(np.diag([1,-1]),I2).astype(complex)]+[np.kron(np.array([[0,1],[-1,0]]),x) for x in s]
P=[(a,b) for a in range(4) for b in range(a,4)]
def B(i): h=np.zeros((4,4)); a,b=P[i]; h[a,b]=h[b,a]=1; return h
def fn(h):
    G=eta+h; gi=np.linalg.inv(G); r=np.sqrt(-np.linalg.det(G)); e=sl.sqrtm(np.linalg.inv(np.eye(4)+eta@h)).real@eta
    return np.concatenate([(r*gi).ravel(),(r*e).ravel(),(r*np.einsum('ma,nb->mnab',gi,gi)).ravel()])
e=4e-3; f0=fn(0*eta)
d1=lambda h:(8*(fn(e*h)-fn(-e*h))-(fn(2*e*h)-fn(-2*e*h)))/(12*e)
d2=lambda h:(16*(fn(e*h)+fn(-e*h))-(fn(2*e*h)+fn(-2*e*h))-30*f0)/(24*e*e)
D1=np.array([d1(B(i)) for i in range(10)]); q=[d2(B(i)) for i in range(10)]; D2=np.zeros((10,10,len(f0)))
for i in range(10):
    for j in range(10): D2[i,j]=q[i] if i==j else (d2(B(i)+B(j))-q[i]-q[j])/2
sp_=lambda v:(v[...,:16].reshape(v.shape[:-1]+(4,4)),v[...,16:32].reshape(v.shape[:-1]+(4,4)),v[...,32:].reshape(v.shape[:-1]+(4,)*4))
A1,E1,X1=sp_(D1); 
Wdd=np.zeros((10,10))
for i,(m,n) in enumerate(P):
    for j,(a,b) in enumerate(P): Wdd[i,j]=eta[m,a]*eta[n,b]+eta[m,b]*eta[n,a]-eta[m,n]*eta[a,b]
def speeds(y,xi,W,p=1e-3,n=24):
    """dv per unit; W=<hh> at K"""
    A2,E2,X2=[np.einsum('ij,ij...->...',W,z) for z in sp_(D2)]
    k=np.array([1j*y,0,0,1.]); x,wt=np.polynomial.legendre.leggauss(n); out=np.zeros(3,complex)
    for ct,ww in zip(x,wt):
      for sg in (1,-1):
        kk=sg*k; st=np.sqrt(1-ct*ct); pu=p*np.array([1,st,0,ct]); pl=eta@pu; ql=eta@(pu+kk); kl=eta@kk; q2=ql@eta@ql
        # scalar
        h=np.array([B(i) for i in range(10)]); R=np.einsum('a,iab,b->i',eta@kl,h,eta@kl)-(kl@eta@kl)*np.einsum('aa,iaa->i',eta,h)
        v=np.einsum('m,imn,n->i',pl,A1,ql)-xi*R; S=pl@A2@pl-v@W@v/q2
        # fermion, explicit traces, normalised ubar gamma^0 u=2E
        ps=sum(pl[a]*g[a] for a in range(4)); qs=sum(ql[a]*g[a] for a in range(4))
        m=(pl+ql)/2; Vx=np.einsum('ima,m->ia',E1,m); Vm=[sum(Vx[i,a]*eta[a,a]*(eta[a,a]*g[a]) for a in range(4)) for i in range(10)]
        # e^mu_a eta-contracted: E1[mu,a] is upper a index object times gamma_a
        gl=[eta[a,a]*g[a] for a in range(4)]; Vm=[sum(Vx[i,a]*gl[a] for a in range(4)) for i in range(10)]
        sea=sum((pl@E2)[a]*gl[a] for a in range(4)); F=np.trace(ps@sea)/2
        for i in range(10):
            for j in range(10):
                if W[i,j]!=0: F-=W[i,j]*np.trace(ps@Vm[i]@qs@Vm[j])/2/q2
        # photon
        G=0
        for ep in (np.array([0,ct,0,-st]),np.array([0,0,1.,0])):
            el=eta@ep; f=np.outer(pl,el)-np.outer(el,pl); G+=-.5*np.einsum('mnab,mn,ab',X2,f,f)
            Fu=np.einsum('imnab,ab->imn',X1,f); J=np.einsum('m,imn->in',ql,Fu); G+=np.einsum('ij,in,jm,nm->',W,J,J,eta)/q2
        out+=ww/4*np.array([-S,-F,-G/2])/(2*p*p)
    return out.real
for y in (0.,.4,1.,2.5):
    W=Wdd/(1+y*y)*1.   # <hh>_E = (..)/(M^2 K^2) with sign fixed by static <h00h00>=+1/(M^2k^2)... GR static <h00 h00>=1/(M^2k^2)*Wdd00/... 
    for xi in (0.,1/6,1.):
        S,F,V=speeds(y,xi,W); b=(3*y*y-1)/(1+y*y)**2
        print('y=%.1f xi=%.3f  V-F %.6f (5/6 b=%.6f)  S-F %.6f (theirs %.6f)   S-V %.6f'%(y,xi,V-F,5/6*b,S-F,(1+8*xi-24*xi*xi)/6*b,S-V))
