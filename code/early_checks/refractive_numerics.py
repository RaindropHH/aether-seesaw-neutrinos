"""Numerics for a refractive (dark-matter-induced) neutrino mass with zero vacuum mass.  numpy only. Natural units, eV."""
import numpy as np
hbc=1.97327e-5; hb=6.58212e-16; yr=3.156e7/hb; GeVcc=1e9*hbc**3
rho=0.4*GeVcc; dm21,dm31=7.50e-5,2.52e-3      # JUNO first data; dm31 = DayaBay dm32 + dm21
M2,M3=np.sqrt(dm21),np.sqrt(dm31); H0=67.4*1e3/3.0857e22*hb; Om,Or,OL=0.315,9.2e-5,0.685
rhoc=3*H0**2*(2.435e27)**2; rDM0=0.265*rhoc; xi=rDM0/rho
print(f"rho_loc={rho:.3e} eV^4  xi=mean/local={xi:.3e}  M2={M2*1e3:.2f} M3={M3*1e3:.2f} meV")
for m in (1e-20,3e-20,1e-19): # circular field: rho=2 m^2 F^2
    F=np.sqrt(rho/2)/m; print(f"m={m:.0e}: F={F:.3e} eV, g2={M2/F:.2e}, g3={M3/F:.2e}, 2pi/m={2*np.pi/m*hb/86400:.2f} d")
print("\n-- 1. exact branches: H=(1/2p)[[M^2,M mx],[M mx,mx^2+2 p s w]] (Dirac mediator) vs gas formula")
def br(p,M,mx,w,s=1):
    e,v=np.linalg.eigh(np.array([[M*M,M*mx],[M*mx,mx*mx+2*p*s*w]])); return e,v[0]**2
for M,mx in ((1e-3,1.),(0.05,1.),(0.05,1e-2),(0.05,1e-4)):
    ER=100.; w=mx*mx/2/ER
    for p in (1.,1e6):
        e,c=br(p,M,mx,w); i=np.argmax(c); y=p/ER
        print(f"M={M:g} mx={mx:g} p={p:g} (y={y:g}): nu-like m2/M^2={e[i]/M**2:.4g} (nu frac {c[i]:.4f}); gas y/(1+y)={y/(1+y):.4g}")
print("\n-- 2. coherence: Gaussian field, drifting Maxwellian v0=220, ve=230 km/s")
c=2.998e5; v0,ve=220/c,230/c; rng=np.random.default_rng(1)
v=rng.normal(size=(400000,3))*v0/np.sqrt(2); v[:,2]+=ve; k=.5*(v**2).sum(1)
def drift(m,T,sig,obs,N=400000):
    C=np.exp(-1j*m*k*T).mean(); a=abs(C)
    z=lambda:(rng.normal(size=N)+1j*rng.normal(size=N))/np.sqrt(2)
    p1=z(); p2=a*p1+np.sqrt(max(0,1-a*a))*z(); l=np.log(abs(p2)**2/abs(p1)**2)
    return a,np.median(abs(l)),np.exp(-(l-obs)**2/2/sig**2).mean()/np.exp(-obs**2/2/sig**2)
sig=np.hypot(.18/7.53,.12/7.50); obs=np.log(7.50/7.53)
print(f"KamLAND(~2007) vs JUNO(2025): dln(dm21)={obs:.4f}+-{sig:.4f}")
for m in (3e-21,1e-20,3e-20,1e-19,3e-19,1e-18,1e-17,1e-16):
    a,med,L=drift(m,18*yr,sig,obs); print(f"m={m:.0e} tcoh={2*np.pi/m/v0**2/yr:9.3g} yr |C|={a:.5f} median|dln|={med:.4f} L/L_const={L:.3f}")
print("\n-- 3. ellipticity eta: M^2(1+eta cos2wt) -> cosX -> J0(eta X)cosX")
J0=lambda x:np.cos(x*np.sin(np.linspace(0,np.pi,2001))).mean()
for eta in (.01,.02,.05,.1):
    print(eta,"T2K dip filling",round((1-J0(eta*np.pi))/2,4),"JUNO fast-ripple damping at 3 MeV",round(J0(eta*2.534*dm31*52500/3),3))
print("\n-- 4. relic neutrinos and the S transition")
H=lambda z:H0*np.sqrt(Om*(1+z)**3+Or*(1+z)**4+OL)
nnu=112*hbc**3; q=np.linspace(.01,25,3000)*1.676e-4; f=q**2/(np.exp(q/1.676e-4)+1); f/=f.sum()
def Vnu(z,x=1): # energy gained by CNB when S -> x S0, states 2,3 at cosmic-mean DM density
    n=xi*(1+z)**3; return sum(nnu*(1+z)**3*(f*(np.sqrt((q*(1+z))**2+(x*M)**2*n)-q*(1+z))).sum() for M in (M2,M3))
def curv(z): n=xi*(1+z)**3; return sum(nnu*(1+z)**3*M*M*n*(f/(q*(1+z))).sum() for M in (M2,M3)) # = S0^2 d2V/dS2
for V0 in (1e-13,1e-12,1e-11,1e-10):
    # V=V0(1-x^2)^2 : tachyonic curvature 4V0
    zz=np.linspace(0,200,4001); C=np.array([curv(z) for z in zz]); zc=zz[np.argmax(C>4*V0)]
    n=xi*(1+zc)**3; print(f"V0={V0:.0e}: z_c={zc:.1f}, M3(z_c)={M3*np.sqrt(n)*1e3:.2f} meV, <p>={3.15*1.676e-4*(1+zc)*1e3:.2f} meV, V0/rho_tot={V0/(rhoc*(H(zc)/H0)**2):.1e}, rho_extra/rho_DM={Vnu(zc)/(rDM0*(1+zc)**3):.1e}")
print(f"mean Sum m today={(M2+M3)*np.sqrt(xi)*1e3:.3f} meV; ungated M3 at z=1100: {M3*np.sqrt(xi*1101**3):.2f} eV; <p>={3.15*1.676e-4*1101:.2f} eV")
print(f"local CNB energy n_nu*(M2+M3)={nnu*(M2+M3):.2e} eV^4 (must be < V0)")
print("\n-- 5. S sector: S0, Lambda from M3=(v/sqrt2) F S0/Lambda^2")
for m in (3e-20,1e-19):
    F=np.sqrt(rho/2)/m; zo=np.sqrt(m/(H0*np.sqrt(Or)))-1; Fosc=F*np.sqrt(xi*(1+zo)**3)
    for S0 in (1e16,3e21):
        L=np.sqrt(1.74e11*F*S0/M3); mu=np.sqrt(8*1e-11)/S0
        print(f"m={m:.0e} z_osc={zo:.2e} F_osc={Fosc/1e9:.1e} GeV S0={S0/1e9:.0e} GeV: Lambda={L/1e9:.1e} GeV, Y_nuchiS(BBN)={M3*Fosc/F/S0:.1e}, m_S(V0=1e-11)={mu:.1e} eV ({hbc/mu/3.0857e21:.2e} kpc), H(z=15)={H(15):.1e}")
print("\n-- 6. loop-induced DM self-interaction")
cw=(M2**4+M3**4)/(16*np.pi**2); print(f"M^4/16pi^2 / rho = {cw/rho:.2e}; halo v0^2={v0**2:.1e}; c_s^2~2x ratio={2*cw/rho:.1e}; cancellation needed ~{v0**2/(2*cw/rho):.1e}")
print("\n-- 7. kinematics"); s13,s12=.0218,.3092
mb=np.sqrt((1-s13)*s12*dm21+s13*dm31); print(f"m_beta(NO,m1=0)={mb*1e3:.2f} meV, m_beta^2={mb**2:.2e} eV^2 (KATRIN -0.14 +0.13-0.15)")
print(f"IO: m_beta={np.sqrt((1-s13)*(2.45e-3)+0)*1e3:.1f} meV")
print("asymmetry nu/nubar of m2 = w/E at 1 MeV:",3e-20/1e6)
