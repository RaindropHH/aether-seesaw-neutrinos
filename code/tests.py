"""Independent checks of the solver and of the numbers in the first draft of the theory paper (not in this repository). Output: tests.out"""
import numpy as np
from core import *
from core import _edges,_rho
rng=np.random.default_rng(1)
np.set_printoptions(precision=6,linewidth=170)
MeV,GeV=1e6,1e9
print('== A. solver validation')
# A1 long-double cyclic Jacobi eigen-solver: a brute-force diagonalisation of the same 6x6 matrix
def jacobi(H):
    A=H.astype(np.clongdouble).copy(); n=len(A); Q=np.eye(n,dtype=np.clongdouble)
    for _ in range(60):
        off=max(abs(A[i,j])/np.sqrt(abs(A[i,i].real*A[j,j].real)+np.longdouble(1e-60)) for i in range(n) for j in range(i))
        if off<1e-19: break
        for p in range(n):
            for q in range(p+1,n):
                a=A[p,q]
                if abs(a)==0: continue
                ph=a/abs(a); th=(A[q,q].real-A[p,p].real)/(2*abs(a)); t=(1 if th>=0 else -1)/(abs(th)+np.sqrt(1+th*th))
                c=1/np.sqrt(1+t*t); s=t*c; G=np.eye(n,dtype=np.clongdouble); G[p,p]=c; G[q,q]=c; G[p,q]=s*ph; G[q,p]=-s*np.conj(ph)
                A=G.conj().T@A@G; Q=Q@G
    return np.real(np.diag(A)),Q
def Pjac(m,E,L,V,VNC,anti):
    w,Q=jacobi(m.H6([E],V,VNC,anti)[0]); A=(Q*np.exp(-1j*w*np.longdouble(L)))@Q.conj().T; return np.abs(A[:3,:3]).astype(float)**2
for tag,E,L,V,d,mu,anti in [('1 keV, 1 m',1e3,1/HBARC,0,5e-6,0,False),('50 keV, 5 km',5e4,5*KM,0,5e-6,0,True),('3 MeV, 180 km, matter',3e6,180*KM,VCC_UNIT*1.35,5e-6,0,True),
                      ('3 MeV, 52.5 km',3e6,52.5*KM,VCC_UNIT*1.225,1e-3,0,True),('1 GeV, 295 km',1e9,295*KM,VCC_UNIT*1.3,5e-6,0.1,False)]:
    m=Model('as',delta=d,mu02=mu); Pj=Pjac(m,E,L,V,0,anti); Pl=m.prob(E,L,V,anti,solver='light')[0]; P3=Model('3nu').prob(E,L,V,anti)[0]
    print(f'  {tag:24s} d={d:g}: |light-Jacobi| {np.abs(Pl-Pj).max():.1e}   |light-3nu| {np.abs(Pl-P3).max():.1e}   |double eigh-Jacobi| {np.abs(m.prob(E,L,V,anti,solver="full6")[0]-Pj).max():.1e}')
# A2 time-domain RK4 integration of the 6-component Schroedinger equation, no diagonalisation
m=Model('as',delta=1e-3,mu02=0.); 
for E in (0.5,3.,30.):
    H=m.H6([E])[0]; pstar=np.sqrt(m.mp2.max())/m.delta; L=2*2*np.pi*2*E/2.5e-3 if E>5 else 6/np.sqrt(m.mp2.max())
    N=int(40*np.abs(np.linalg.eigvalsh(H)).max()*L)+4000; h=L/N; y=np.zeros(6,complex); y[0]=1
    for _ in range(N):
        k1=-1j*H@y; k2=-1j*H@(y+h/2*k1); k3=-1j*H@(y+h/2*k2); k4=-1j*H@(y+h*k3); y=y+h/6*(k1+2*k2+2*k3+k4)
    print(f'  RK4 E={E} eV (p*={pstar:.2f} eV), {N} steps: max|P_RK4-P_eig|={np.abs(np.abs(y[:3])**2-m.prob(E,L,solver="full6")[0][:,0]).max():.1e}  P_ee={abs(y[0])**2:.4f}  3nu formula={Model("3nu").prob(E,L)[0][0,0]:.4f}')
print('== B. all-channel |P_model - P_3nu| with updated inputs (JUNO 2609.37895), both orderings, without / with the radiative term (ln=39.1)')
cfg=[('Daya Bay nubar 1.66 km, 1.8-9 MeV',np.linspace(1.8,9,300)*MeV,1.66,2.6*.5,True),('JUNO nubar 52.5 km',np.linspace(1.8,9,2000)*MeV,52.5,2.45*.5,True),
     ('KamLAND nubar 180 km',np.linspace(1.8,9,2000)*MeV,180,2.7*.5,True),('T2K nu 295 km, 0.2-3 GeV',np.linspace(.2,3,600)*GeV,295,2.6*.5,False),('T2K nubar',np.linspace(.2,3,600)*GeV,295,2.6*.5,True),
     ('NOvA nu 810 km, 0.8-5 GeV',np.linspace(.8,5,600)*GeV,810,2.84*.5,False),('NOvA nubar',np.linspace(.8,5,600)*GeV,810,2.84*.5,True),
     ('atm nu 12742 km, 1-100 GeV',np.geomspace(1,100,3000)*GeV,12742,5.5*.48,False),('atm nubar',np.geomspace(1,100,3000)*GeV,12742,5.5*.48,True),
     ('atm nu 12742 km, 0.1-30 TeV',np.geomspace(100,3e4,3000)*GeV,12742,5.5*.48,False)]
ds=[(5e-6,0.),(1e-2,0.),(1e-2,.1),(2.8e-2,0.)]
print('   columns: (delta,mu0^2)=',ds)
for nm,E,L,rhoY,anti in cfg:
    r=[]
    for lnL in (None,39.1):
        for d,mu in ds:
            r.append(max(np.abs(Model('as',delta=d,mu02=mu,lnL=lnL,d31=s).prob(E,L*KM,VCC_UNIT*rhoY,anti)-Model('3nu',d31=s).prob(E,L*KM,VCC_UNIT*rhoY,anti)).max() for s in (2.509e-3,-2.482e-3)))
    print(f'   {nm:36s} no loop: '+' '.join(f'{x:.1e}' for x in r[:4])+'   with loop: '+' '.join(f'{x:.1e}' for x in r[4:]))
print('== C. loop term: old-fashioned (Hamiltonian) perturbation theory, independent of the covariant calculation in the draft')
# H_int = y S^dag phi^dag nu + h.c. (u frame, no time derivative). dE = |y|^2 int d3k/(2pi)^3 1/(2q) [ (1+c)/2/(p-k-q) + (1-c)/2/(p+k+q) ], q=|p-k|, c=angle(k,p)
def dE_over_p(L1,L2,p=1.,nk=4000,nc=400):
    x,w=np.polynomial.legendre.leggauss(nc); u,wu=np.polynomial.legendre.leggauss(nk); a,b=np.log(L1),np.log(L2)
    k=np.exp(.5*(b-a)*u+.5*(a+b)); wk=.5*(b-a)*wu*k; K,C=np.meshgrid(k,x,indexing='ij'); q=np.sqrt(p*p+K*K-2*p*K*C)
    f=((1+C)/2/(p-K-q)+(1-C)/2/(p+K+q))/(2*q); return (f@w@(wk*k**2))*2*np.pi/(2*np.pi)**3/p
for L1,L2 in ((30,300),(100,1e4)):
    num=dE_over_p(L1,L2); print(f'   shell {L1:g}-{L2:g} p: dE/p = {num:.6e} y^2 ; draft -2A = {-np.log(L2/L1)/(8*np.pi**2):.6e} y^2 ; ratio {num/(-np.log(L2/L1)/(8*np.pi**2)):.5f}')
M2=lambda o:(pmns(o['s12'],o['s13'],o['s23'],o['dcp'])*np.array([0,o['d21'],o['d31']]))@pmns(o['s12'],o['s13'],o['s23'],o['dcp']).conj().T
old=dict(s12=.3092,s13=.022,s23=.47,dcp=1.2*np.pi,d21=7.5e-5,d31=2.509e-3)
for tag,o in (('draft inputs',old),('JUNO 2609.37895 inputs',BEST)):
    for nm,Lam in (('1.22e19 GeV (Planck)',1.22e28),('2.4e18 GeV (reduced Planck)',2.4e27),('1e13 GeV',1e22),('1e11 GeV (draft Sec.12 needs this for d=0.01)',1e20)):
        ln=np.log(Lam/1.25e11); c=abs(M2(o)[1,2])*ln/(16*np.pi**2*V_HIGGS**2)
        print(f'   {tag:24s} Lambda={nm:46s} ln={ln:5.1f} |c_mutau|/d={c:.3e}  d_max(2.7e-28)={2.7e-28/c:.4f}  E_LV(d=.01)={V_HIGGS*np.sqrt(8*np.pi**2/(.01*ln))/1e12:.2f} TeV')
print('== D. density of states (numerical, 3 channels and both branches), claim rho = E^2 + m\'^2/(1+d)')
for d,mp in ((1e-2,1.),(.3,1.),(5e-6,1.)):
    out=[]
    for E in (.3,1.5,5.):
        # brute force: N(E)=int p^2 dp sum w theta(E-E_i(p)) differentiated; p>0 helicity -, p<0 = opposite helicity hole
        def cum(E):
            pr=np.sort(np.roots([1+d,-(2+d)*E,E*E-mp*mp]).real); g=0.
            u,w=np.polynomial.legendre.leggauss(400)
            for sgn in (-1,1):
                # branch energies E_-+(p) monotonic in p; integrate weight from fixed lower limit -60 to root
                r=pr[1] if sgn==-1 else pr[0]; lo=-60.
                p=.5*(r-lo)*u+.5*(r+lo); R=np.sqrt(d*d*p*p/4+mp*mp); wt=.5*(1-sgn*d*p/2/R); g+=.5*(r-lo)*np.sum(w*wt*p*p)
            return g
        h=1e-3; out.append((cum(E+h)-cum(E-h))/(2*h)-E*E)
    print(f'   d={d:g}: numerical rho-E^2 at E=.3,1.5,5 m\' : {np.array(out)}   claim {mp**2/(1+d):.6f}')
print('== E. observables recomputed with updated inputs')
def fd(f):
    x=np.linspace(1e-4,40,40000); w=x*x/(np.exp(x)+1); return np.sum(w*f(x))/np.sum(w)
T0=1.95*8.617333e-5
for o,tg in ((old,'draft inputs'),(BEST,'new inputs')):
  for d31 in (2.509e-3,-2.482e-3):
    for d,mu in ((1e-2,0.),(1e-2,.1)):
        m=Model('as',delta=d,mu02=mu,**{**o,'d31':d31}); U2=np.abs(m.U[0])**2; mp=np.sqrt(m.mp2)
        sh=lambda z:sum(fd(lambda x:d*x*T0*(1+z)/2-np.sqrt((d*x*T0*(1+z)/2)**2+q*q)) for q in mp)
        print(f'   {tg} {"NO" if d31>0 else "IO"} d={d:g} mu0^2={mu:g}: m\'={mp*1e3} meV  m_beta^2={-2/(1+d)*(U2@m.mp2):.2e}  Sum={-mp.sum():.4f} (z=0 {sh(0):.4f}, z=1100 {sh(1100):.4f})  p*={mp.max()/d:.3g} eV  relic={np.sum(U2*np.where(mp>0,.5,1)):.3f}')
    m2=np.array([0,o['d21'],d31]); m2=m2-m2.min(); print(f'   massive minimum {"NO" if d31>0 else "IO"}: m_beta={np.sqrt(np.abs(pmns(o["s12"],o["s13"],o["s23"],0)[0])**2@m2)*1e3:.2f} meV  Sum={np.sqrt(m2).sum():.4f} eV')
print('== F. other estimates')
nn=3e14*.7/1.67493e-24*(HBARC*100)**3; V=GF*nn/np.sqrt(2); print(f'   SN core |V_NC|={V:.2f} eV ; d(5 MeV)={V/5e6:.2e}; LZ exponent 2pi m\'^2/|dV/dr| at V=dp, V/h gradient: {np.pi*2.5e-3*(3e3/HBARC)/1e7:.1f}')
print(f'   pocket m\'^4/12pi^2 (A) summed over channels: {2*(3.54e-3)**4/12/np.pi**2:.2e} eV^4 ; pocket integral check {sum(2*getattr(np,"trapezoid",getattr(np,"trapz",None))((lambda p:p*p/2/np.pi**2*(-(1.005*p-np.sqrt((.005*p)**2+1))))(np.linspace(0,1/np.sqrt(1.01),20001)),np.linspace(0,1/np.sqrt(1.01),20001)) for _ in [0])*12*np.pi**2:.4f} x m\'^4/12pi^2')
G=(2/7)*GF**2*2.5e-3*1e-12*1e45/(192*np.pi**3); print(f'   d=-1e-6, 1 PeV decay length {HBARC/G:.2e} m ; |d| for 1 Gpc: {np.sqrt(HBARC/3.086e25/(G/1e-12)):.1e}')
E=1e2; d=1e-2; mp=5e-2; ex=d*E/2-np.sqrt((d*E/2)**2+mp**2); p2=2*E*ex+ex**2; M=-2*mp**2/d; print(f'   covariant relation p^2/M^2-1 = {p2/M-1:.6e}, draft -theta^2 = {-(mp/d/E)**2:.6e}, with (1+d/2): {-(mp/d/E)**2*(1+d/2):.6e}')
sh=np.sum(_rho*4/3*np.pi*(_edges[1:]**3-_edges[:-1]**3))*1e15; print(f'   Earth mass from the shells {sh/1e27:.3f}e27 g (true 5.972e27)')
print(f'   largest delta-dependent effect on oscillations at 1 MeV: 2theta^2={2.5e-3/(5e-6*1e12):.1e}; at 0.1 MeV {2.5e-3/(5e-6*1e10):.1e}')
print("== G. not in the draft: M^2<0 makes nu nubar emission by a free fast charged particle kinematically open (k < gamma*|M| in the u frame)")
for M in (.05,.32): R=GF**2*M**5/(192*np.pi**3); print(f'   |M|={M} eV: rest-frame rate ~ G_F^2 |M|^5/192pi^3 = {R:.1e} eV, lifetime {6.582e-16/R:.1e} s (dimensional estimate): harmless')
print(f'   draft consistency: weak point 3 wants Lambda<~1e11 GeV at d=0.01, benchmarks use Lambda=M_Pl; with 1e11 GeV E_LV={V_HIGGS*np.sqrt(8*np.pi**2/(.01*np.log(1e20/1.25e11)))/1e12:.2f} TeV and d_max={2.7e-28/(abs(M2(BEST)[1,2])*np.log(1e20/1.25e11)/(16*np.pi**2*V_HIGGS**2)):.3f}')
