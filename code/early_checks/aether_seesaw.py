"""Numerics: massless nu_L mixed with hidden left-handed Weyl S (speed 1+d) through a dimension-3 aether term.
H(p) = [[p + V, m'],[m'^dag,(1+d)p]];  M^2_eff = -(2/d) m' m'^dag.   Units eV."""
import numpy as np
np.set_printoptions(precision=5,suppress=False)
hc=1.973269804e-7 # eV m
D21,D31=7.49e-5,2.534e-3
s12,s13,s23,dcp=0.307**.5,0.0220**.5,0.50**.5,np.radians(212) # round NuFIT-like angles
def U():
    c12,c13,c23=[(1-x*x)**.5 for x in(s12,s13,s23)]
    R23=np.array([[1,0,0],[0,c23,s23],[0,-s23,c23]],complex)
    R13=np.array([[c13,0,s13*np.exp(-1j*dcp)],[0,1,0],[-s13*np.exp(1j*dcp),0,c13]])
    R12=np.array([[c12,s12,0],[-s12,c12,0],[0,0,1]],complex)
    return R23@R13@R12
U=U()
absM2=np.array([D31,D31-D21,0.])          # |M^2_i| ; true order NO, lightest coupling zero for i=3
def mp(d): return U@np.diag(np.sqrt(d*absM2/2))
Vcc=lambda rho,Ye=.5: 7.63e-14*rho*Ye
Vnc=lambda rho,Ye=.5: -7.63e-14*rho*(1-Ye)/2
def Hfull(E,d,rho,anti,):
    s=-1 if anti else 1; m=mp(d); 
    if anti: m=-m.conj()
    H=np.zeros((6,6),complex)
    H[:3,:3]=np.diag([s*(Vcc(rho)+Vnc(rho)),s*Vnc(rho),s*Vnc(rho)])  # common p removed
    H[:3,3:]=m; H[3:,:3]=m.conj().T; H[3:,3:]=np.eye(3)*d*E
    return H
def Hstd(E,rho,anti):
    s=-1 if anti else 1; u=U.conj() if anti else U
    return u@np.diag([0,D21,D31])@u.conj().T/(2*E)+np.diag([s*Vcc(rho),0,0])
def Peff(E,d,rho,anti,L):
    """Schur complement: [H_A - m'(dE - lam)^-1 m'^dag] v = lam v, lam/(dE)<1e-10 iterated once; norm keeps S admixture"""
    H=Hfull(E,d,rho,anti); A,m=H[:3,:3],H[:3,3:]
    w,v=np.linalg.eigh(A-m@m.conj().T/(d*E))
    n=1/(1+np.sum(abs(m.conj().T@v)**2,axis=0)/(d*E)**2)     # active weight of light states
    return abs((v*n)@np.diag(np.exp(-1j*w*L/hc))@v.conj().T)**2, w, v, n
def P(H,L):
    w,v=np.linalg.eigh(H); return abs(v@np.diag(np.exp(-1j*w*L/hc))@v.conj().T)**2
print("max |P_model - P_3nu| over grid, all active flavour pairs")
grids={'reactor 1-9 MeV, 1.7 km':(np.linspace(1e6,9e6,300),1.7e3,2.8,True),
 'JUNO 52.5 km':(np.linspace(1.8e6,9e6,400),52.5e3,2.6,True),'KamLAND 180 km':(np.linspace(1.8e6,9e6,300),180e3,2.7,True),
 'T2K 295 km':(np.linspace(2e8,2e9,300),295e3,2.6,False),'NOvA 810 km nubar':(np.linspace(1e9,5e9,300),810e3,2.8,True),
 'atm 12700 km nu 1-100 GeV':(np.geomspace(1e9,1e11,300),1.27e7,5.5,False),'atm 12700 km nubar':(np.geomspace(1e9,1e11,300),1.27e7,5.5,True)}
for d in(5e-6,1e-3,3e-2):
    print("delta =",d," m' =",np.sqrt(d*absM2/2))
    for k,(Es,L,rho,a) in grids.items():
        r=max(np.max(abs(Peff(E,d,rho,a,L)[0]-P(Hstd(E,rho,a),L))) for E in Es); print("   %-28s %.1e"%(k,r))
print("solar adiabatic P_ee (centre rho=150,Ye=.67) model vs 3nu")
def solar(E,d):
    vecs=np.linalg.eigh
    f=Vcc(150,.67)/Vcc(150)*150; w,v=Peff(E,d,f,False,0)[1:3]; w0,v0=Peff(E,d,0.,False,0)[1:3]
    a=float(np.sum(abs(v[0])**2*abs(v0[0])**2))   # Vnc is common to the active block
    h=Hstd(E,150.,False); h[0,0]+=Vcc(150,.67)-Vcc(150)
    x,y=vecs(h); x0,y0=vecs(Hstd(E,0,False)); return a,float(np.sum(abs(y[0])**2*abs(y0[0])**2))
for E in(.3e6,.86e6,1.44e6,3e6,5e6,8e6,12e6): print("   E=%.2f MeV"%(E/1e6),solar(E,1e-3))
print("beta-decay density of states: sum over both branches, one flavour, |M2|=2.5e-3")
def dos(E,d,M2=2.5e-3):
    m2=d*M2/2; c=1+d # (E-p)(E-cp)=m2
    b=E*(1+c); disc=b*b-4*c*(E*E-m2); tot=0
    for sg in(1,-1):
        p=(b+sg*disc**.5)/(2*c)
        if p<=0: continue
        r=m2/(E-c*p)**2; cos2=1/(1+r); v=(1+c*r)/(1+r)   # nu admixture, group velocity
        tot+=cos2*p*p/abs(v)
    return tot
for d in(1e-5,1e-3,3e-2):
    for E in(.05,.3,1.,5.): 
        x=dos(E,d); print("   d=%.0e E=%.2f eV  m2_eff=-2(rho-E^2)= %.3e  predicted -d|M2|/(1+d)= %.3e"%(d,E,-2*(x-E*E),-d*2.5e-3/(1+d)))
Ue=abs(U[0])**2
print("m_beta^2(model) = -d/(1+d)*",(Ue*absM2).sum()," eV^2;  standard NO min m_beta=",np.sqrt(Ue[1]*D21+Ue[2]*D31))
print("cosmology: Sum_eff=-sum m'_i"); 
for d in(5e-6,1e-3,1e-2,3e-2): print("   d=%.0e Sum_eff=%.2e eV, p*=m'/d=%.3g eV, z*(3.15T=p*)=%.3g"%(d,-np.sqrt(d*absM2/2).sum(),np.sqrt(d*absM2[0]/2)/d,np.sqrt(d*absM2[0]/2)/d/(3.15*1.676e-4)))
v=1.74e11; Mmt=abs((U@np.diag(absM2)@U.conj().T)[1,2])
print("radiative LV: c_mutau = d*|M2_mutau|/(2v^2)/(8pi^2)*ln(Lambda/mu); |M2_mt|=",Mmt)
for n,LN in(('Lambda=M_Pl',np.log(1.22e28/1.74e11)),('Lambda=1e10 GeV',np.log(1e19/1.74e11))):
    k=Mmt/(2*v*v)/(8*np.pi**2)*LN; print("   ",n,"c/d=%.2e -> d< %.3g (90CL 2.7e-28)"%(k,2.7e-28/k))
print("supernova: V_max=7.63e-14*3e14*Yn/2 (Yn=.7)=",7.63e-14*3e14*.35," eV; d_res=V/p for p=5,10,30 MeV:",[7.63e-14*3e14*.35/p for p in(5e6,1e7,3e7)])
print("   LZ exponent pi|M2|h/p, h=3 km, p=10 MeV:",np.pi*2.5e-3*3e3/hc/1e7)
print("Yukawa-like portal y=m'/v:",[np.sqrt(d*absM2[0]/2)/v for d in(5e-6,3e-2)])
print("if c_S=1-d instead: Cohen-Glashow-like nu->S nu nubar at 1 PeV, d=1e-5: theta^2 G_F^2E^5 d^3/192pi^3, length m:",hc/((2.5e-3/2/1e-5/1e30)*(1.166e-23)**2*1e75*1e-15/(192*np.pi**3)))
