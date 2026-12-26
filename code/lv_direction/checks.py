"""Numerical checks: neutrino oscillation from a Lorentz-violating same-chirality partner chi.
H (6x6, preferred frame) = [[p + V, a],[a^dag, (1+kappa)p]] ; antineutrino: a->-a*, V->-V
M2_eff = -(2/kappa) a a^dag.  All eV units."""
import numpy as np, mpmath as mp
hc=1.973269804e-7 # eV m
km=1e3/hc
d21,d31=7.50e-5,2.509e-3           # JUNO 2511.14593, 2609.37895
s12,s13,s23,dcp=0.3092,0.022,0.47,1.2*np.pi  # s13,s23,dcp: from memory (global-fit like)
def pmns():
    a,b,c=[np.arcsin(np.sqrt(x)) for x in (s12,s13,s23)]
    R23=np.array([[1,0,0],[0,np.cos(c),np.sin(c)],[0,-np.sin(c),np.cos(c)]],complex)
    e=np.exp(-1j*dcp);R13=np.array([[np.cos(b),0,np.sin(b)*e],[0,1,0],[-np.sin(b)*np.conj(e),0,np.cos(b)]])
    R12=np.array([[np.cos(a),np.sin(a),0],[-np.sin(a),np.cos(a),0],[0,0,1]],complex)
    return R23@R13@R12
U=pmns()
m2=np.array([0,d21,d31])-d31        # NO, sign-definite <=0: (-d31, -(d31-d21), 0)
def amat(kap): return U@np.diag(np.sqrt(np.abs(m2)*abs(kap)/2)).astype(complex)
def Prob(H,L,n=3):
    w,v=np.linalg.eigh(H); S=(v*np.exp(-1j*w*L))@v.conj().T
    return np.abs(S[:n,:n])**2 # P[b,a] a->b
def H6(p,kap,V=0.,anti=False):
    # subtract p*1 for precision
    a=amat(kap); 
    if anti: a=-a.conj(); V=-V
    v=np.zeros((3,3),complex); v[0,0]=V
    # neutral-current potential relative to sterile: V_n=-Ve/2 (Yn=Ye)
    v-=0.5*V*np.eye(3)
    return np.block([[v,a],[a.conj().T,kap*p*np.eye(3)]])
def H3(p,V=0.,anti=False):
    u=U.conj() if anti else U; V=-V if anti else V
    return u@np.diag(np.array([0,d21,d31])/(2*p)).astype(complex)@u.conj().T+np.diag([V,0,0])
VE=7.63e-14*2.8*0.5; 
print("== 1. six-state LV theory vs standard 3-flavour, max |dP| over energies ==")
sets=[("Daya Bay 1.6km antinu",np.linspace(1.8e6,8e6,300),1.6*km,0,True),
("JUNO/KamLAND 52.5km antinu",np.linspace(1.8e6,8e6,600),52.5*km,VE,True),
("KamLAND 180km antinu",np.linspace(1.8e6,8e6,600),180*km,VE,True),
("T2K 295km nu",np.linspace(.2e9,2e9,300),295*km,VE,False),
("NOvA 810km antinu",np.linspace(1e9,4e9,300),810*km,VE,True),
("SK/IceCube up-going 12000km nu",np.geomspace(1e9,1e12,600),12000*km,7.63e-14*5*.5,False)]
for kap in (): # block 1 superseded by checks_mp.py (needs >16 digits)
  for n,E,L,V,an in sets:
    d=max(np.abs(Prob(H6(e,kap,V,an),L)-Prob(H3(e,V,an),L)).max() for e in E)
    print(f"kappa={kap:.0e} {n:34s} max|dP|={d:.1e}")
print("\n== 2. solar adiabatic Pee: LV vs LMA ==")
def solar(E,kap,ne=100*0.67): # rho*Ye ~ 100 mol/cc (core)
    V=7.63e-14*ne
    w,vp=np.linalg.eigh(H3(E,V)); w0,v0=np.linalg.eigh(H3(E))
    st=np.sum(np.abs(vp[0])**2*np.abs(v0[0])**2)
    w,vp=np.linalg.eigh(H6(E,kap,V)); w0,v0=np.linalg.eigh(H6(E,kap))
    lv=np.sum(np.abs(vp[0])**2*np.abs(v0[0])**2)
    return st,lv
for E in (.3e6,.86e6,1.44e6,3e6,5e6,10e6): print(f"E={E/1e6:5.2f} MeV  std={solar(E,1e-6)[0]:.4f}  LV(1e-6)={solar(E,1e-6)[1]:.4f}")
print("\n== 3. scales vs kappa (m=sqrt(d31)) ==")
m=np.sqrt(d31)
for k in (1e-8,1e-7,1e-6,1e-5,1e-4,1e-2):
    a=m*np.sqrt(k/2); print(f"kappa={k:.0e} a={a:.2e} eV  y={a*np.sqrt(2)/246e9:.1e} p_c=a/kappa={a/k:.2e} eV  mix2@0.3MeV={d31/2/k/(3e5)**2:.1e} @3MeV={d31/2/k/(3e6)**2:.1e} @100MeV={d31/2/k/1e16:.1e}")
print("\n== 4. boost covariance: p^2 vs direction (det of 4x4 Weyl system) ==")
mp.mp.dps=60
s=[mp.matrix([[0,1],[1,0]]),mp.matrix([[0,-1j],[1j,0]]),mp.matrix([[1,0],[0,-1]])];I2=mp.eye(2)
def sb(q0,q): return q0*I2+sum((s[i]*q[i] for i in range(3)),mp.zeros(2))
def disp(cth,beta,a,k,p=mp.mpf(1),beta2=None):
    p3=[p*mp.sqrt(1-cth**2),mp.mpf(0),p*cth]
    def u(b): g=1/mp.sqrt(1-b*b); return (g,[0,0,g*b])
    u0=u(mp.mpf(beta)); u1=u(mp.mpf(beta if beta2 is None else beta2)) # u1 for 'a', u0 for kappa
    def f(E):
        P=sb(E,p3); w=u0[0]*E-u0[1][2]*p3[2]
        Us=sb(u0[0],u0[1]); Ua=sb(u1[0],u1[1])
        D=P+k*(P-Us*w); A=a*Ua
        M=mp.zeros(4)
        for i in range(2):
            for j in range(2): M[i,j]=P[i,j];M[i+2,j+2]=D[i,j];M[i,j+2]=A[i,j];M[i+2,j]=A[i,j]
        return mp.re(mp.det(M))
    g=-a*a/(k*p)
    E=mp.findroot(f,(p+g*mp.mpf('1.01'),p+g*mp.mpf('0.99')),tol=1e-90,verify=False)
    return E*E-p*p
for (a,k) in ((1e-5,1e-2),(1e-6,1e-2),(1e-6,1e-3)):
  a,k=mp.mpf(a),mp.mpf(k)
  for beta in (1.23e-3,0.1):
    r=[disp(mp.mpf(c),beta,a,k)/(-2*a*a/k) for c in (-1,0,1)]
    r2=[disp(mp.mpf(c),beta,a,k,beta2=0)/(-2*a*a/k) for c in (-1,0,1)]
    print(f"theta^2=a^2/(k p)^2={float((a/k)**2):.0e} beta={beta}: (p^2/M2-1) at cos=-1,0,1:",[mp.nstr(x-1,3) for x in r],"| misaligned a^mu:",[mp.nstr(x-1,3) for x in r2])
