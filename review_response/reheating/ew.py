"""S production by the portal coupling: (a) symmetric phase, H <-> L S with the ubar-vertex; (b) Higgs phase, nu-S mixing with the full one-loop W,Z potential.
nu self-energy on the light cone (Feynman gauge; the longitudinal terms cancel on shell): p^2=mu2(p), coupling^2 G2= g^2/2 (W) + g^2/4c^2 (Z).
mu2 = 4 G2 int d3k/((2pi)^3 2E) [ f_F (p.k) (1/(2p.k+M^2)+1/(2p.k-M^2)) + f_B (p.q)(1/(2p.q+M^2)+1/(2p.q-M^2)) ], V=mu2/2p."""
import numpy as np
from scipy.special import zeta
from scipy.interpolate import interp1d
pi=np.pi; MP=2.435e18; GF=1.16638e-5; v0=174.1; gg=.648; gp=.358; c2w=gg**2/(gg**2+gp**2); de=.01
GS=lambda T:np.interp(np.log(T),np.log([1e-3,2e-3,.1,.15,.2,.5,2,10,40,80,160,1e4]),[10.6,10.7,14,20,55,65,75,86,92,99,104,106.75])
H=lambda T:np.sqrt(pi**2*GS(T)/90)*T*T/MP; nq=.75*zeta(3)*2/pi**2; m={'A':3.54e-12,'B':22.6e-12}
def vT(T): return v0*np.sqrt(np.clip(1-(T/160.)**2,0,1))         # crossover near 160 GeV, mean-field shape
n=700; u=(np.arange(n)+.5)/n; KX=30*u**2; dK=60*u/n; 
def PV(p,T,Mx):   # int over angle done analytically: x=2p.k, ranges between 2p(E-|k|) and 2p(E+|k|)
    a=Mx**2; k=KX*T; w=dK*T; o=0
    for sp in 'FB':
        E=k if sp=='F' else np.sqrt(k*k+a); f=1/(np.exp(E/T)+(1 if sp=='F' else -1)); lo=np.maximum(2*p*(E-k),0) if sp=='F' else 2*p*a/(E+k); hi=2*p*(E+k)
        # int dx x/2 (1/(x+a)+1/(x-a)) = (hi-lo) - a/2 [ln((hi+a)/(lo+a)) - ln|(hi-a)/(lo-a)|]
        J=(hi-lo)-a/2*(np.log((hi+a)/(lo+a))-np.log(np.abs((hi-a)/(lo-a))+1e-300)); o+=np.sum(w*k*k/(8*pi**2*E)*f*J/(4*p*k)*2)   # d3k/((2pi)^3 2E)=k^2dk dcos/(8pi^2 E); dcos=dx/(2pk)
    return 4*o
def V(p,T):
    r=vT(T)/v0; return (gg**2/2*PV(p,T,80.4*r+1e-3*T)+gg**2/4/c2w*PV(p,T,91.2*r+1e-3*T))/(2*p)
if __name__=='__main__':
    print('check, T=2 GeV, p=3.15T: V/low-T formula = %.4f ; T=160 (v=0): 2pV/T^2 = %.4f, HTL (3g^2+gp^2)/16 = %.4f'%(V(6.3,2.)/(-7*pi**2/45*(gg**2/2/80.4**4+gg**2/4/c2w/91.2**4)*6.3*2.**4),2*500*V(500,159.9999)/160**2,(3*gg**2+gp**2)/16))
    print('\n T[GeV]  v(T)   V/(delta p) at p/T=1, 2, 3, 5, 8   (resonance where it equals 1; delta=+.01)')
    for T in (1,5,10,15,20,25,30,40,60,80,100,120,140,150,158): print('  %5g %6.1f  '%(T,vT(T)),' '.join('%+9.2e'%(V(x*T,T)/(de*x*T)) for x in (1,2,3,5,8)))
    # production: dn_S/dt = int d3p/(2pi)^3 2 f * Gam m^2/((de p - V)^2+Gam^2/4), Gam=2 Im part: damping of nu
    X=np.array([.3,.6,1,1.5,2,2.5,3,4,5,6.5,8,11]); 
    def gam(T,p,c): low=1.27*GF**2*p*T**4; return low*c*T/(low+c*T)      # Fermi rate at low T, saturating at c*T near the W scale
    lT=np.linspace(np.log(1e-3),np.log(159.9),150)
    print('\n(b) Higgs phase, T=1 MeV to 160 GeV: n_S/n_S(eq) for one species with mprime of A and B; Gamma_nu=1.27 G_F^2 p T^4 going over to c T'); print('    c      A          B       with V=0 (B)   from T>10 GeV only (B)')
    VT=np.array([[V(x*np.exp(l),np.exp(l)) if np.exp(l)>.3 else 0 for x in X] for l in lT])
    xf=np.linspace(.3,11,1500); wx=xf**2/(np.exp(xf)+1); wx/=np.trapezoid(wx,xf)
    for c in (.003,.01,.03,.1,.3,1.):
        o=[]
        for mm,v1,Tm in ((m['A'],1,0),(m['B'],1,0),(m['B'],0,0),(m['B'],1,10)):
            y=[]
            for l,vt in zip(lT,VT):
                T=np.exp(l); p=xf*T; vv=np.interp(xf,X,vt*X)/xf*v1; G=gam(T,p,c); mt=mm*vT(T)/v0; y.append(np.trapezoid(wx*G*mt**2/((de*p-vv)**2+G**2/4),xf)/H(T)*(T>Tm))
            o.append(np.trapezoid(y,lT))
        print('  %5g '%c,'  '.join('%.1e'%q for q in o))
    print('    upper bound for ANY Gamma_nu at a given detuning is mprime^2/|detuning| (Gamma=2|detuning|); at exact resonance 4mprime^2/Gamma')
    # (a) symmetric phase, 1<->2 with thermal masses: |M|^2=2 y^2 (2 E_S E_L - k.p) summed over SU(2)=x2 ; S on E=(1+de)p
    gt=.94; lam=.13; mH2=(3*gg**2+gp**2)/16+gt**2/4+lam/2; mL2=(3*gg**2+gp**2)/16; print('\n(a) T>160 GeV: m_H/T=%.3f, m_L/T(asymptotic)=%.3f'%(mH2**.5,mL2**.5))
    def R12(aeth,dl):   # rate density / (y^2 T^4) for H->L S (one SU(2) doublet): int dPi_H fB int dPhi2 |M|^2 (1-f_L)(no S blocking)
        kH=np.linspace(.02,25,500); s=0; pS=np.linspace(.01,25,900)
        for k in kH:
            E=np.sqrt(k*k+mH2); ES=(1+dl)*pS; EL=E-ES; pl2=EL**2-mL2; ok=(EL>mL2**.5); pl=np.sqrt(np.where(ok,pl2,1)); c=(k*k+pS**2-pl**2)/(2*k*pS); ok&=abs(c)<1     # k_L^2=k^2+pS^2-2k pS c
            kp=(k*pS*c-pS**2); m2=2*2*((2*pS*EL-(pS*EL-kp)) if aeth else (pS*EL-kp))        # spinor normalisation 2p for S
            # dPhi2=d3pS/((2pi)^3 2pS) 2pi delta(E-ES-EL)/(2EL) = pS dpS dphi dc/(8 pi^2 pS..)-> pS^2 dpS 2pi dc delta/(...): dc=EL dEL/(k pS)
            ph=pS**2*2*pi/((2*pi)**3*2*pS)*2*pi/(2*EL)*EL/(k*pS); I=np.trapezoid(np.where(ok,ph*m2*(1-1/(np.exp(np.maximum(EL,0))+1)),0),pS); s+=I*k*k/(4*pi**2*E)/(np.exp(E)-1)*(kH[1]-kH[0])
        return s
    RA,R0,Rd=R12(1,de),R12(1,0),R12(0,0); print('   H -> L S, rate density / y^2 T^4: aether vertex, delta=.01: %.2e ; delta=0: %.2e ; ordinary Dirac Yukawa: %.2e'%(RA,R0,Rd))
    HT=np.sqrt(pi**2*106.75/90)*160**2/MP
    for nme,mm in m.items():
        y=mm/v0; z=2*RA*y*y*160/nq/(HT/160**2*160**2)     # S+Sbar from H and H*: 2R/(n_eq H), integrated over ln T: n_S/n_eq ~ 1/T -> factor 1
        print('   %s: y=%.1e, n_S/n_eq from T>160 GeV: 1->2 %.1e ; generous bound with a rate y^2 T/8 per S: %.1e ; for equilibrium y would have to be > %.1e'%(nme,y,z,y*y*160/8/HT,(8*HT/160)**.5))
    print('   independent of T_RH: the yield comes from the lowest temperatures (rate/H ~ 1/T).')
    print('   literature: ordinary Dirac neutrinos, Delta N_eff=7.5e-12 (m/.1 eV)^2 [2011.13059]; with m -> mprime: A %.1e, B %.1e'%tuple(7.5e-12*(q*1e9/.1)**2 for q in m.values()))
