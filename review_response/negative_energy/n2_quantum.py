"""Quantised relic Hamiltonian in an expanding universe, one channel. Rescaled fields a^(3/2)psi, comoving momentum q, physical p=q/a.
 helicity -1/2: h_-(p)=[[p,m],[m,(1+d)p]]      (energies E_-,E_+)
 helicity +1/2: h_+(p)=[[-p,m],[m,-(1+d)p]]    (energies -E_-,-E_+ ; antiparticles)
A symbolic: spectra, vacuum constant, mixing-angle rate.  B Fock space of one momentum (4 field modes, 16 states): m'(t) switched on suddenly.
C two-level integration E_- <-> E_+ with rescaled m'/H.  D true numbers along the history for B and A."""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
p,m,d,H=sp.symbols('p m d H',positive=True); R=sp.sqrt(d**2*p**2/4+m**2); Em,Ep=(1+d/2)*p-R,(1+d/2)*p+R
hm=sp.Matrix([[p,m],[m,(1+d)*p]]); hp=sp.Matrix([[-p,m],[m,-(1+d)*p]]); I=sp.eye(2); z=lambda e:sp.simplify(sp.expand(e))
print('A. det(h_- - E_-)=%s, det(h_- - E_+)=%s, det(h_+ + E_-)=%s, det(h_+ + E_+)=%s'%tuple(z((h-e*I).det()) for h,e in((hm,Em),(hm,Ep),(hp,-Em),(hp,-Ep))))
print('   vacuum constant of the empty state, trace of h_+ = %s : no m\''%z(hp.trace()))
print('   E_- E_+ = det h_- = %s, zero only at p_F=m/sqrt(1+d); dE_-/dp there = %.6f for d=.01 (not zero: a simple crossing)'%(z(hm.det()),float(sp.diff(Em,p).subs(p,m/sp.sqrt(1+d)).subs({m:1,d:sp.Rational(1,100)}))))
th=sp.atan(2*m/(d*p))/2; thd=sp.diff(th,p)*(-H*p)
print('   dtheta/dt - H m d p/(4R^2) =',z(thd-H*m*d*p/(4*R**2)),'   (also (H/4) sin 4theta, so <= H/4); adiabaticity g=thetadot/(2R)=H m d p/(8R^3)')
X=sp.symbols('X',positive=True); G=X/(4*(1+X**2)**sp.Rational(3,2)); s=sp.solve(sp.diff(G,X),X); print('   at fixed H: g=(H/m) X/[4(1+X^2)^1.5], X=d p/2m; largest at X=%s, g=%.4f H/m'%(s,float(G.subs(X,s[0]))))
# B
def ann(n,i):
    a=np.array([[0,1],[0,0.]]); Z=np.diag([1,-1.]); o=np.eye(1)
    for j in range(n): o=np.kron(o,Z if j<i else (a if j==i else np.eye(2)))
    return o
c=[ann(4,i) for i in range(4)]; bil=lambda h,k:sum(h[i,j]*c[k+i].T@c[k+j] for i in(0,1) for j in(0,1))
hh=lambda P,M,D,s:np.array([[s*P,M],[M,s*(1+D)*P]]); Hf=lambda P,M,D:bil(hh(P,M,D,1),0)+bil(hh(P,M,D,-1),2)
D=.01; vac=np.zeros(16); vac[0b0011]=1 # helicity - modes empty, helicity + (negative-energy) modes full
from scipy.linalg import expm
print('B. Fock space. P(empty->empty) and number expectation in the h=- modes after a sudden switch-on m\'=0->1 with p falling from 3 to .05 (p_F=%.4f):'%(1/np.sqrt(1.01)))
psi=vac.astype(complex); one=(c[0].T@vac).astype(complex); T=np.linspace(0,60,6001); N=c[0].T@c[0]+c[1].T@c[1]
for t in T[:-1]:
    dt=T[1]-T[0]; P=3*np.exp(-(t+dt/2)/14.65); M=0. if t<5 else 1.; U=expm(-1j*dt*Hf(P,M,D)); psi=U@psi; one=U@one
w,v=np.linalg.eigh(hh(P,M,D,1)); up=v[0,1]*c[0].T@vac+v[1,1]*c[1].T@vac
print('   p_end=%.4f: 1-|<empty|U|empty>|^2=%.1e, N_h-=%.1e ; ground state has N_h-=%d (pocket mode filled) and overlap %.1e with the evolved state'%(P,1-abs(vac@psi)**2,(psi.conj()@N@psi).real,round(1),abs((v[0,0]*c[0].T@vac+v[1,0]*c[1].T@vac)@psi)**2))
print('   one neutrino put in before the sudden switch: stays one particle (N=%.12f); share in E_+ %.3f (rest in E_-)'%((one.conj()@N@one).real,abs(up@one)**2))
# C
print("C. two-level integration, a~t^n, start X=d p/2m'=50 in the state E_-, end X=.02. K=m'/H at X=1. E_-=0 is at X=d/(2 sqrt(1+d)), e.g. %.4f for d=.1, inside the range;\n   it does not enter: the evolution depends on E_+ - E_- only, (E_+ + E_-)/2 is a common phase"%(.1/2/np.sqrt(1.1)))
def P2(K,n,Xi=50.,Xf=.02):
    ts=n*K; X=lambda t:(ts/t)**n; ti=ts*Xi**(-1/n); tf=ts*Xf**(-1/n)   # t in units 1/m'
    # interaction picture: c=(c-,c+), dc-/dt=-thd e^{-i phi}c+, dc+/dt=thd e^{i phi}c-, phi=int 2R
    def f(l,y): t=np.exp(l); x=X(t); th=(n/t)*x/(2*(1+x*x)); e=np.exp(1j*y[2]); return [t*(-th*y[1]/e),t*th*y[0]*e,t*2*np.sqrt(1+x*x)]
    def f2(l,y): z=f(l,[y[0]+1j*y[1],y[2]+1j*y[3],y[4]]); return [z[0].real,z[0].imag,z[1].real,z[1].imag,z[2]]
    r=solve_ivp(f2,(np.log(ti),np.log(tf)),[1,0,0,0,0],rtol=1e-10,atol=1e-13,method='DOP853'); y=r.y[:,-1]; gi=(n/ti)*Xi/(4*(1+Xi**2)**1.5); gf=(n/tf)*Xf/(4*(1+Xf**2)**1.5); return y[2]**2+y[3]**2,(gi+gf)**2,(gi-gf)**2,abs(y[:4]@y[:4]-1),gi**2
for n,nm in((.5,'radiation'),(2/3,'matter')):
    print('   era: %s\n      K        P(E_+)      K^2 P     first order: min..max     |norm-1|'%nm)
    for K in(.1,.3,1,3,10,30): a=P2(K,n); print('   %6g   %.3e   %.3e   %.3e..%.3e   %.0e'%(K,a[0],K*K*a[0],a[2],a[1],a[3]),flush=True)
# D
print('D. true history (omega_m=.142, omega_r with g->1, h=.6736). K_B=8.617333e-5')
T0=1.6825e-4; Hz=lambda a:2.1332e-33*np.sqrt(.142/a**3+4.17e-5/a**4+.6736**2-.142)
a=np.geomspace(1e-9,1,20001)
for nm,ms in(('B',(.02262,.02239)),('A',(.003542,.00349))):
    for M in ms[:1]:
        for x in(.01,.1,1,3.15,10):
            pp=x*T0/a; RR=np.sqrt((D*pp/2)**2+M*M); g=Hz(a)*M*D*pp/(8*RR**3); j=g.argmax(); aF=x*T0/M*np.sqrt(1.01); aX=x*T0*D/2/M
            print("   %s m'=%.5f eV q/T=%-5g E_-=0 at z=%-9.3g m'/H there=%.1e | d p=2m' at z=%-8.3g m'/H=%.1e | largest g after z=1e9: %.1e -> P<=(2g)^2=%.0e | E_+ share at decoupling T=2 MeV, m'^2/(d p)^2=%.0e"%(nm,M,x,1/aF-1,M/Hz(aF),1/aX-1,M/Hz(aX),g[j],4*g[j]**2,(M/(D*x*2e6))**2))
