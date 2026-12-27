"""S and the khronon.  Quadratic action of (h_mu nu, u_i=k_i W) around flat space, c13=0, exactly as Eq.(Lu) of gravity_leakage.tex; S couples to h and, with strength delta, to u.
Fields with LOWER indices, g=eta+h, u_mu=(1+h00/2, u_i).  All tree amplitudes: A = J1^T (K_EH+K_u)^+ J2  with L = 1/2 M^2 f^T K f + J^T f (M=1 here).
1. check: gauge invariance of the sources and of K, and the GR amplitude T1.T2/s.   2. SM SM -> S Sbar with khronon, relative to GR.   3. on-shell khronon: residue -> decay rates to S Sbar and SM pairs."""
import os; os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
import numpy as np
from rates import uL,cur,T_s,pol,T_v
g=np.diag([1.,-1,-1,-1]); IDX=[(m,n) for m in range(4) for n in range(m,4)]; N=11
def hmat(e): h=np.zeros((4,4),complex); h[IDX[e]]=1; h[IDX[e][::-1]]=1; return h
HB=[hmat(e) for e in range(10)]
def K(w,k,c14,c2):   # hermitian form: L=(M^2/2) f^dag K f ; k along z ; plane wave e^{-iwt+ikz}; p_mu=(w,0,0,-k)
    p=np.array([w,0,0,-k]); pu=g@p; p2=p@pu; Q=np.zeros((N,N),complex)
    for a in range(10):
        for b in range(10):
            A,B=HB[a],HB[b]; Bu=g@B@g; trA,trB=np.trace(g@A),np.trace(g@B); va,vb=A@pu,B@pu
            Q[a,b]=.25*p2*np.sum(A*Bu)-.25*p2*trA*trB+.25*(trA*(pu@B@pu)+trB*(pu@A@pu))-.5*(va@g@vb)
    a=np.zeros(N,complex); t=np.zeros(N,complex)            # a_z=udot_z-d_z h00/2 ; theta=-d_i u_i + d_i h_0i - hdot_ii/2
    a[10]=-1j*w; a[0]=-.5j*k; t[10]=-1j*k; t[IDX.index((0,3))]=1j*k
    for i in (1,2,3): t[IDX.index((i,i))]=.5j*w
    return Q+c14*np.outer(a.conj(),a)-c2*np.outer(t.conj(),t)      # L=(M^2/2) f^dag K f
def gauge(w,k,x):    # delta h_mn=d_m xi_n+d_n xi_m, delta u_i=d_i xi^0
    p=np.array([w,0,0,-k]); d=-1j*p; h=np.outer(d,x)+np.outer(x,d); f=np.array([h[i] for i in IDX]+[0j]); f[10]=1j*k*x[0]; return f
def src_T(T):        # L=-1/2 h_mn T^mn
    return np.array([-.5*T[m,n]*(1 if m==n else 2) for m,n in IDX]+[0j])
def boost(q,P):      # q given in the rest frame of P
    m=np.sqrt(P@g@P); b=P[1:]/P[0]; ga=P[0]/m; b2=b@b; 
    if b2<1e-24: return q
    bp=b@q[1:]; return np.r_[ga*(q[0]+bp),q[1:]+((ga-1)*bp/b2+ga*q[0])*b]
EPS=np.zeros((4,4,4)); 
for i,j,l in ((1,2,3),(2,3,1),(3,1,2)): EPS[i,j,l]=1; EPS[j,i,l]=-1
SGN=-1
def src_S(p,q,de):   # S(p) Sbar(q) -> vacuum operators; L1=(1+de)(-h_a^m/2)O^a_m - de[du_a u^m O^a_m + u_a du^m O^a_m], O^a_m=Sbar g^a (i/2)<->d_m S
    J=cur(uL(q),uL(p)); d=g@(p-q)/2; O=np.outer(J,d); f=np.zeros(N,complex); z=3
    for e in range(10):
        h=HB[e]
        # vierbein e_a^m=delta-1/2 h_a^m, h_a^m=h_{an}g^{nm}
        f[e]+=(1+de)*(-.5)*np.sum((h@g)*O)
        kv=(p+q)[1:]; om=np.zeros((4,4),complex); om[1:,1:]=.5j*(np.outer(h[0,1:],kv)-np.outer(kv,h[0,1:]))   # spin connection w_0ij=(d_j h_0i-d_i h_0j)/2
        f[e]+=-de*SGN*.25*np.einsum('ijk,ij,k',EPS,om,-J)
        dua=np.r_[0,-.5*h[0,1:]]; dum=np.r_[-.5*h[0,0],h[0,1:]]; f[e]+=-de*(dua@O[:,0]+O[0]@dum)
    dua=np.zeros(4); dua[z]=1; dum=np.zeros(4); dum[z]=-1; f[10]=-de*(dua@O[:,0]+O[0]@dum); return f
def Spair(w,k,th,ph,de):   # on-shell pair with E=(1+de)|p| and total (w,k zhat): solve |p| on the direction
    n=np.array([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)]); W=w/(1+de); a=(W*W-k*k)/(2*(W-k*n[2])); p=a*n; q=np.array([0,0,k])-p
    return np.r_[(1+de)*a,p],np.r_[(1+de)*np.linalg.norm(q),q]
def pinv(Kt): return np.linalg.pinv(Kt,rcond=1e-12,hermitian=True)
if __name__=='__main__':
    de=.01; rng=np.random.default_rng(3); w,k=1.,.6
    KE=K(w,k,0,0); Kt=K(w,k,1e-3,1e-2); x=rng.normal(size=4)+1j*rng.normal(size=4); G=gauge(w,k,x)
    p,q=Spair(w,k,1.1,.4,de); JS=src_S(p,q,de); a,b=Spair(w,k,.7,2.,0.); JF=src_S(a,b,0.); 
    print('gauge: |K_EH G| %.1e  |K_tot G| %.1e ; source S with delta: %.1e (size %.2f), matter: %.1e'%(abs(KE@G).max(),abs(Kt@G).max(),abs(JS.conj()@G),abs(JS).max(),abs(JF.conj()@G)))
    # note: sources carry e^{-i(w t-kz)} for annihilation; contraction J^dagger with field
    for X_ in np.eye(4): print('   xi=',X_,'%.2e'%abs(JS.conj()@gauge(w,k,X_)),end=';')
    print()
    J0=src_S(*Spair(w,k,1.1,.4,0.),0.); s=w*w-k*k
    def Tof(p,q): J=cur(uL(q),uL(p)); d=p-q; return .25*(np.outer(J,d)+np.outer(d,J))
    T1,T2=Tof(a,b),Tof(*Spair(w,k,1.1,.4,0.)); ref=abs(np.sum((g@T1@g).conj()*T2))/s
    val=abs(JF.conj()@pinv(KE)@J0); print('GR: |J K^+ J| = %.5f , |T1.T2|/s = %.5f , ratio %.5f'%(val,ref,val/ref)); nor=ref/val
    print('\nSM SM -> S Sbar: sum over angles of |A|^2 with khronon and delta, divided by GR with delta=0')
    th,wt=np.polynomial.legendre.leggauss(6); PH=np.arange(5)*np.pi*.4+.1
    for lab,c14,c2 in (('A',2e-7,2.8e-4),('B',2e-7,2.47e-3),('B, c14=3.2e-9',3.2e-9,2.47e-3)):
        s0=(c2*(2-c14)/(c14*(2+3*c2)))**.5
        for typ in ('fermion','scalar'):
            o=[]
            for v in (.01,.1,.3,.6,.9):
                w,k=1.,v; X0=pinv(K(w,k,0,0)); X=pinv(K(w,k,c14,c2)); n=d=0; LS=[(wc,src_S(*Spair(w,k,np.arccos(c_),f_,de),de),src_S(*Spair(w,k,np.arccos(c_),f_,0.),0.)) for c_,wc in zip(th,wt) for f_ in PH]
                for i,c in enumerate(th):
                    for f in PH:
                        P=np.r_[w,0,0,k]; m=(w*w-k*k)**.5; nn=np.array([np.sqrt(1-c*c)*np.cos(f),np.sqrt(1-c*c)*np.sin(f),c]); a=boost(np.r_[m/2,m/2*nn],P); b=P-a
                        J1=src_S(a,b,0.) if typ=='fermion' else src_T(T_s(a,b)+np.diag(g)[:,None]*np.eye(4)*(a@g@b))
                        for wc,Sd,S0 in LS: n+=wt[i]*wc*abs(J1.conj()@X@Sd)**2; d+=wt[i]*wc*abs(J1.conj()@X0@S0)**2
                o.append('%.3f'%(n/d))
            print('  %-14s s0=%6.0f %-8s k/w=.01,.1,.3,.6,.9:'%(lab,s0,typ),' '.join(o))
    print('\non-shell khronon (energy w=1, k=w/s0): Gamma = <|A|^2>/(16 pi w), A from the residue of K^+; units w^3/M^2')
    for lab,c14,c2 in (('A',2e-7,2.8e-4),('B',2e-7,2.47e-3),('B, c14=3.2e-9',3.2e-9,2.47e-3)):
        s0=(c2*(2-c14)/(c14*(2+3*c2)))**.5; k=1/s0; e=3e-3; out={}
        XA=(pinv(K(1+e,k,c14,c2))-pinv(K(1-e,k,c14,c2)))*((1+e)**2-1)/2      # K^+ ~ Z/(w^2-w_k^2)
        def rate(fn,npol=1):
            t=0
            for c,wc in zip(th,wt):
                for f_ in PH: J=fn(c,f_); t+=wc/2/len(PH)*abs(J.conj()@XA@J)
            return t/(16*np.pi)
        def sc(c,f_,xi=0): 
            a,b=Spair(1.,k,np.arccos(c),f_,0.); P=a+b; return src_T(T_s(a,b)+g*(a@g@b))
        print('  %-14s to S Sbar (one species) %.2e = %.2f delta^2/c2 x 1e-3 ; one Weyl matter pair < %.1e (limited by the finite step) ; one complex scalar (xi=0) %.2e = %.2e c2'%(lab,*(lambda a:(a,a/(de**2/c2)*1e3))(rate(lambda c,f_:src_S(*Spair(1.,k,np.arccos(c),f_,de),de))),rate(lambda c,f_:src_S(*Spair(1.,k,np.arccos(c),f_,0.),0.)),*(lambda a:(a,a/c2))(rate(sc))))
    M=2.435e18; from math import pi
    print('\nkhronon rates against H=3.42 T^2/M at w=3T (inverse decays; no Bose factors): HH* (2 complex scalars) %.2e c2 T/M ; S Sbar (3 species) %.2e (delta^2/c2) T/M'%(2/(64*pi)*27/3.42,3*2.68e-3*27/3.42))
    for n,c2,s0 in (('A',2.8e-4,37.4),('B',2.47e-3,111)): print('  %s: at T=1e10 GeV %.1e and %.1e ; scales sqrt(c2)M=%.2e, sqrt(c14)M=%.2e GeV (c14=2e-7), sqrt(c2)M/delta=%.1e ; Delta N_eff of a khronon in equilibrium at g*=106.75: %.1e'%(n,2/(64*pi)*27/3.42*c2*1e10/M,3*2.68e-3*27/3.42*1e-4/c2*1e10/M,c2**.5*M,2e-7**.5*M,c2**.5*M/.01,(4/7)*(10.75/106.75)**(4/3)/s0**3))
