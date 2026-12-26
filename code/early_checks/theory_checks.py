"""Independent numerical checks for the first draft of the theory paper (not in this repository) (aether seesaw).  Units: eV, hbar=c=1.
Left-helicity block:  H(p) = [[p+V, m'^dag],[m', (1+d)p]],  M^2 = -(2/d) m'^dag m'."""
import numpy as np
hc=1.973269804e-7; GF=1.1663788e-23; vH=1.74104e11; MPl=1.22089e28; T0=1.676e-4
D21,D31=7.50e-5,2.509e-3                              # 2511.14593 , 2609.37895 (NO)
s12,s13,s23,dcp=0.3092**.5,0.022**.5,0.47**.5,1.2*np.pi  # last three: representative, from memory
def pmns():
    c12,c13,c23=[(1-x*x)**.5 for x in(s12,s13,s23)]; e=np.exp(-1j*dcp)
    return np.array([[1,0,0],[0,c23,s23],[0,-s23,c23]],complex)@np.array([[c13,0,s13*e],[0,1,0],[-s13/e,0,c13]])@np.array([[c12,s12,0],[-s12,c12,0],[0,0,1]],complex)
U=pmns(); Ue2=abs(U[0])**2
m2std={'NO':np.array([0,D21,D31]),'IO':np.array([2.482e-3-D21*0,2.482e-3+D21,0.])}   # |Dm31|(IO)=2.482e-3
def absM2(o='NO',mu0=0.): return m2std[o].max()+mu0-m2std[o]      # |M_i^2| (all M_i^2<=0)
def mpr(d,o='NO',mu0=0.): return np.sqrt(d*absM2(o,mu0)/2)
print("== 1. oscillations: full 6x6 (nonlinear Schur reduction, exact) minus 3-flavour, max |dP| over 9 channels")
Vcc=lambda rho,Ye: 7.63e-14*rho*Ye;  Vnc=lambda rho,Ye:-7.63e-14*rho*(1-Ye)/2
def light(E,d,rho,Ye,anti,mu0=0.,it=6):
    """solve [A - m^dag (dE-lam)^-1 m] v = lam v for the 3 light states; returns lam, v (active part), Z"""
    s=-1 if anti else 1; u=U.conj() if anti else U
    B=u@np.diag(mpr(d,'NO',mu0)**2)@u.conj().T; A=s*np.diag([Vcc(rho,Ye)+Vnc(rho,Ye),Vnc(rho,Ye),Vnc(rho,Ye)])
    lam=np.zeros(3); V=np.zeros((3,3),complex); Z=np.zeros(3)
    for k in range(3):
        l=0.
        for _ in range(it):
            w,v=np.linalg.eigh(A-B/(d*E-l)); l=w[k]
        lam[k]=l; V[:,k]=v[:,k]; Z[k]=1/(1+(v[:,k].conj()@B@v[:,k]).real/(d*E-l)**2)
    return lam,V,Z
def Pmod(E,d,rho,Ye,anti,L,mu0=0.):
    l,V,Z=light(E,d,rho,Ye,anti,mu0); return abs((V*Z)@np.diag(np.exp(-1j*(l-l[0])*L/hc))@V.conj().T)**2
def Pstd(E,rho,Ye,anti,L):
    s=-1 if anti else 1; u=U.conj() if anti else U
    w,v=np.linalg.eigh(u@np.diag([0,D21,D31])@u.conj().T/(2*E)+np.diag([s*Vcc(rho,Ye),0,0]))
    return abs(v@np.diag(np.exp(-1j*(w-w[0])*L/hc))@v.conj().T)**2
G={'Daya Bay nubar 1.7km 1.8-9MeV':(np.linspace(1.8e6,9e6,300),1.7e3,2.7,True),'JUNO nubar 52.5km 1.8-9MeV':(np.linspace(1.8e6,9e6,600),5.25e4,2.6,True),
 'KamLAND nubar 180km':(np.linspace(1.8e6,9e6,400),1.8e5,2.7,True),'T2K nu 295km':(np.linspace(2e8,2e9,300),2.95e5,2.6,False),
 'NOvA nu 810km':(np.linspace(1e9,5e9,200),8.1e5,2.8,False),'NOvA nubar 810km':(np.linspace(1e9,5e9,200),8.1e5,2.8,True),
 'atm nu 12700km 1-100GeV':(np.geomspace(1e9,1e11,300),1.27e7,5.5,False),'atm nubar 12700km':(np.geomspace(1e9,1e11,300),1.27e7,5.5,True)}
pts=[(5e-6,0.),(1e-2,0.),(1e-2,0.1),(2.7e-2,0.)]
for k,(Es,L,rho,a) in G.items():
    print("   %-32s"%k,"  ".join("%.1e"%max(np.max(abs(Pmod(E,d,rho,.5,a,L,mu)-Pstd(E,rho,.5,a,L))) for E in Es) for d,mu in pts))
print("   columns (d,mu0^2) =",pts)
# validation of the Schur solver against brute-force 6x6 where double precision suffices
E,d,L=1e3,1e-3,.05; m=mpr(d); H=np.zeros((6,6),complex); H[:3,3:]=U@np.diag(m)@U.conj().T; H[3:,:3]=H[:3,3:].conj().T; H[3:,3:]=np.eye(3)*d*E
w,v=np.linalg.eigh(H); l,V,Z=light(E,d,0,.5,False)
print("   solver check at 1 keV: light eigenvalues 6x6",w[:3]," Schur",l," closed form",np.sort((d*E-np.sqrt((d*E)**2+4*m*m))/2))
print("== 2. solar: adiabatic day P_ee, centre rho=150, Ye=0.67")
for E in(.1e6,.3e6,.86e6,1.44e6,3e6,5e6,8e6,12e6):
    r=[]
    for d,mu in pts:
        _,V,Z=light(E,d,150,.67,False,mu); _,V0,Z0=light(E,d,0,.5,False,mu); r.append(np.sum(abs(V[0])**2*abs(V0[0])**2*Z*Z0))
    h=U@np.diag([0,D21,D31])@U.conj().T/(2*E); x=np.linalg.eigh(h+np.diag([Vcc(150,.67),0,0]))[1]; ref=np.sum(abs(x[0])**2*Ue2)
    print("   E=%5.2f MeV  3nu %.5f   model-3nu:"%(E/1e6,ref)," ".join("%.1e"%(q-ref) for q in r))
print("== 3. density of states seen by the weak current (one channel): claim rho=E^2+m'^2/(1+d) exactly")
def dos(E,m,d,filled):
    c=1+d; b=E*(1+c); D=b*b-4*c*(E*E-m*m); t=0
    for sg in(1,-1):
        p=(b+sg*D**.5)/(2*c)
        if p<0 and not filled: continue        # p<0 root = opposite-helicity hole, present only if pocket filled
        r=m*m/(E-c*p)**2; t+=p*p/(1+r)/abs((1+c*r)/(1+r))
    return t
for d in(1e-2,.3): print("   d=%.2f, m'=1:"%d,[(E,"%.10f"%(dos(E,1,d,True)-E*E-1/(1+d)),"%.4f"%(dos(E,1,d,False)-E*E)) for E in(.1,.5,.99,1.01,3,30)],"(E, filled residual, unfilled rho-E^2)")
print("== 4. observables")
def obs(d,o,mu0):
    m=mpr(d,o,mu0); return m, -2*np.sum(Ue2*m*m)/(1+d), -m.sum(), m.max()/d
print("   ordering d mu0^2 | m'_i [eV] | m_beta^2_eff [eV^2] | Sum_eff [eV] | p*max [eV] | y_max | theta^2(1MeV) | z*")
for o in('NO','IO'):
    for d,mu0 in((5e-6,0),(1e-3,0),(1e-2,0),(1e-2,.03),(1e-2,.1),(2.7e-2,0)):
        m,mb,S,ps=obs(d,o,mu0); print("  ",o,"%.1e %.2f"%(d,mu0),["%.2e"%x for x in m],"%.2e  %.2e  %.3g  %.1e  %.1e  %.0f"%(mb,S,ps,m.max()/vH,absM2(o,mu0).max()/(2*d*1e12),ps/(3.15*T0)))
print("   massive minimum: m_beta NO %.4f IO %.4f ; Sum NO %.4f IO %.4f"%(np.sqrt((Ue2*m2std['NO']).sum()),np.sqrt((Ue2*m2std['IO']).sum()),np.sqrt(m2std['NO']).sum(),np.sqrt(m2std['IO']).sum()))
print("   degenerate portal: m_beta^2(1+d) = -(2/9) Sum^2 ; Sum=-0.101 -> %.2e eV^2"%(-2/9*.101**2))
print("== 5. relic neutrinos: energy shift summed over channels, averaged over FD momenta, vs redshift")
x=np.linspace(1e-4,30,6000); f=x*x/(np.exp(x)+1); f/=f.sum()
for d,mu0 in((1e-2,0),(1e-2,.1),(2.7e-2,0)):
    print("   d=%.1e mu0^2=%.2f"%(d,mu0),[(z,"%.2e"%sum((f*(x*T0*(1+z)*d/2-np.sqrt((x*T0*(1+z)*d/2)**2+mm*mm))).sum() for mm in mpr(d,'NO',mu0))) for z in(0,10,100,1100,1e4)])
cap=lambda o:sum(Ue2[i]*(.5 if absM2(o)[i]>0 else 1) for i in range(3)); print("   relic capture factor NO %.3f IO %.3f (relative to massless active)"%(cap('NO'),cap('IO')))
print("== 6. radiative active-sector term: dc = d |M^2| ln(Lam/mu)/(16 pi^2 v^2)")
MM=abs((U@np.diag(absM2())@U.conj().T)); 
for Lam in(1.22e28,1e22):
    LN=np.log(Lam/1.25e11); k=MM[1,2]*LN/(16*np.pi**2*vH**2)
    print("   Lam=%.1e eV ln=%.1f |M2_mutau|=%.3e  c_mutau/d=%.2e  d<%.3f (IceCube 2.7e-28, 90%%)  E for O(1) shift of Dm2, d=0.01: %.2f TeV"%(Lam,LN,MM[1,2],k,2.7e-28/k,vH*np.sqrt(8*np.pi**2/(.01*LN))/1e12))
for E in(1e9,1e10,1e11,1e12,1e13): print("   fractional Dm2 shift d=0.01 at %.0e eV: %.1e"%(E,.01*39*E*E/(8*np.pi**2*vH**2)))
print("== 7. supernova: V=7.63e-14*rho*Yn/2, rho=3e14,Yn=.7:",V7:=7.63e-14*3e14*.35,"eV; d_res(5,10,30,100 MeV)=",["%.1e"%(V7/p) for p in(5e6,1e7,3e7,1e8)],"LZ exponent pi|M2|h/p (3km,10MeV)=%.1f"%(np.pi*D31*3e3/hc/1e7))
print("== 8. d<0: Gamma ~ theta^2 (1/14) G_F^2 E^5 (2|d|)^3/192pi^3, decay length")
for E,d in((1e14,1e-6),(1e15,1e-6),(1e15,1e-12),(6e15,1e-12)): print("   E=%.0e |d|=%.0e  L=%.1e m (1 Gpc=3.1e25 m)"%(E,d,hc/(D31/(2*d*E*E)/14*GF**2*E**5*(2*d)**3/(192*np.pi**3))))
g=lambda E:(3.09e25/hc*D31*2/7*GF**2*E**3/(192*np.pi**3))**-.5; print("   |d| max for 1 Gpc survival: 100TeV %.1e, 1PeV %.1e, 6PeV %.1e"%(g(1e14),g(1e15),g(6e15)))
print("== 9. S production before BBN, Delta N_eff per channel (order of magnitude)")
def dN(d,B=22.,M2=D31):
    T=np.geomspace(1e6,8e10,4000); p=3.15*T; gs=np.interp(np.log10(T),[5,6,7,8,8.3,9,9.7,10.5,11],[10.75,10.75,10.75,17,50,70,80,90,100])
    W=np.minimum(1.2*GF**2*p*T**4*np.where(T>1e8,3,1),1e-2*T); th=d*M2/2/((d+B*GF**2*T**4)*p)**2
    return np.sum(th*W/(1.66*np.sqrt(gs)*T*T/MPl)*(10.75/gs)**(4/3)*np.gradient(np.log(T)))
print("  ",[("%.0e"%d,"%.1e"%dN(d)) for d in(5e-6,1e-4,1e-2)])
print("== 10. Fermi pocket (particles+antiparticles): -m'^4/(12 pi^2) per channel; rho_Lambda=2.6e-11 eV^4")
for d,mu0 in((1e-2,0),(2.7e-2,0),(1e-2,.1)):
    m=mpr(d,'NO',mu0); m5=(m**5).sum(); print("   d=%.1e mu0^2=%.2f  %.1e eV^4 ; weak filling G_F^2 m'^10 t0=%.0e eV^4 ; aether: (m'/F)^2 m'^5 t0<2.6e-12 -> F>%.0e GeV"%(d,mu0,-(m**4).sum()/12/np.pi**2,GF**2*(m**10).sum()*6.6e32,np.sqrt((m**7).sum()*6.6e32/2.6e-12)/1e9))
print("== 11. low-energy active-S mixing sin^2(2theta)/2 = averaged active loss, d=5e-6 / 1e-2")
for E in(1e0,1e1,1e2,1e3,1e4,1e5,1e6): print("   E=%.0e eV "%E,["%.1e"%(.5/(1+(d*E)**2/(4*mpr(d)[0]**2))) for d in(5e-6,1e-2)])
print("== 12. rejected refractive option: nu-like eigenvalue/M^2 at y=E/E_R=0.01, M=0.05 eV")
for mc in(1.,.01):
    M=.05; w,v=np.linalg.eigh([[M*M,M*mc],[M*mc,mc*mc*1.01]]); i=np.argmax(v[0]**2); print("   m_chi=%.2f: %.4f  nu content %.2f"%(mc,w[i]/M**2,v[0,i]**2))
print("   loop M^4/16pi^2 / rho_DM = %.3f"%(D31**2/16/np.pi**2/3.07e-6))
print("   time of flight, 10 kpc, 10 MeV: early by %.1e s"%(D31/(2e14)*3.086e20/2.998e8))
