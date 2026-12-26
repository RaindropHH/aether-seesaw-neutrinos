import numpy as np, sympy as sp, io, contextlib
from scipy.optimize import brentq
with contextlib.redirect_stdout(io.StringIO()):
    from assemble import B,s_L,s_T
    import rge
f={k:sp.lambdify((s_L,s_T),v) for k,v in B.items()}
M=2.4e18; k16=16*np.pi**2; Ls=[1e9,1e10,1e11,1e13]; dl=.01
bm={'A':(2.8e-4,2),'B':(2.4e-3,3)}; c14=2e-7
print('=== (0) regulator demonstration: Delta M^2 from R3 (static S^3) and from shear K_ijK_ij, units L^2/pi^2')
# sharp cut: Sum_n n = N^2/2 averaged. scalar: E0=1/2 Sum n^2 sqrt(n^2-1); Weyl: E0=-Sum n(n+1)(n+1/2)
for nm,E,shift in (('scalar',lambda n:.5*n**2*np.sqrt(n**2-1),0),('Weyl',lambda n:-n*(n+1)*(n+.5),.5)):
    # smooth cut f=exp(-(w/L)^4) stands for 'mode-energy' cut; subtract L^4 term
    for lab,cut in (('exp(-w^4/L^4)',lambda x:np.exp(-x**4)),('exp(-w^2/L^2)',lambda x:np.exp(-x**2))):
        out=[]
        for L in (100.,200.):
            n=np.arange(1,2500.); w=np.sqrt(n**2-1) if nm=='scalar' else n+.5
            out.append((E(n)*cut(w/L)).sum())
        a,b=out; c2=(16*a-b)/(16*100.**2-200.**2)   # removes L^4
        x=np.linspace(0,12,200001); I=np.trapezoid(x*cut(x),x); 
        print(f'  {nm:7s}{lab}: coefficient of L^2 a in E0 = {c2:+.5f}; divided by Int x f dx: {c2/I:+.5f}; Delta M^2 = {-c2/6/I/2:+.6f} L_eff^2/pi^2 (L_eff^2=2 Int x f)')
print('  analytic, mode-energy cut: scalar and Weyl -1/48=%.6f; covariant proper-time cut: both +1/96=%.6f (opposite sign)'%(-1/48,1/96))
print('  shear part (adiabatic, frame cut): scalar 1/240, Weyl 1/80  => induced c13 at delta=0: scalar -(1/48+1/240)=-1/40, Weyl -(1/48+1/80)=-1/30 (units L^2/pi^2 M^2)')
print('\n=== (1) S loop, Delta c13=-Delta c2 = N_S (1-(1+d)^-2)/(1+d) L^2/(96 pi^2 M^2); Delta c14=0; c1=-c4=-(s-1/s)^2/2*...; frame-tied cut N_S L^2/(30 pi^2 M^2)')
for b,(c2,N) in bm.items():
    for L in Ls:
        s=1+dl; r=N*L**2/(96*np.pi**2*M**2)/s
        print(f'  {b} L={L:.0e}: dM2/M2={r:.2e} dc13={r*(1-s**-2):.2e} dc1={-r*(s*s-1)**2/(2*s*s):.2e}  c_T-1={r*(1-s**-2)/2:.1e} | frame-tied |dc13|={N*L**2/(30*np.pi**2*M**2):.1e}')
    r=N*(1-1.01**-2)/1.01/(96*np.pi**2*M**2); print(f'  {b}: |dc13|<1e-15 needs L<{np.sqrt(1e-15/r):.1e} (covariant), L<{np.sqrt(1e-15*30*np.pi**2*M**2/N):.1e} (frame-tied)')
mp={'A':(3.54e-3,3.49e-3),'B':(22.6e-3,22.6e-3,22.4e-3)}
for b,m in mp.items():
    s=sum(x*x for x in m)*1e-18; y={'A':2.0e-14,'B':1.3e-13}[b]
    print(f"  {b}: m' loop dc1=-dc3=dc14= Sum m'^2 ln(L/mu)/(6 pi^2 M^2) = {s*np.log(1e11/1e-11)/(6*np.pi**2*M*M):.1e} (L=1e11, mu=0.01 eV); y two-loop size y^2 L^2/(16pi^2)^2M^2 = {y*y*1e22/k16**2/M**2:.1e}")
print('\n=== (2) aether self-loops: Delta c_i=(beta_i - c_i beta_R) L_E^2/(16 pi^2 M^2)')
for b,(c2,N) in bm.items():
    sL=np.sqrt(c2/c14)
    for sT in (1.,3.,sL):
        be={k:v(sL,sT) for k,v in f.items()}
        print(f'  {b}: s_L={sL:.1f} s_T={sT:.1f} (c1={c14*sT**2:.1e}) beta:',{k:float('%.3g'%v) for k,v in be.items()})
        for L in Ls:
            u=L**2/(k16*M**2); 
            print(f'     L={L:.0e}: energy cut dc13={be["c13"]*u:+.1e} dc14/c14={be["c14"]*u/c14:+.1e} dc2/c2={be["c2"]*u/c2:+.1e} | all freq. to s_L*L (x s_L^2; exact momentum cut only if s_T=s_L) dc13={be["c13"]*u*sL**2:+.1e} dc14/c14={be["c14"]*u*sL**2/c14:+.1e} dc2/c2={be["c2"]*u*sL**2/c2:+.1e}')
        u=1/(k16*M**2); g=lambda x,lim:np.sqrt(lim/abs(x)/u)
        print(f'     max L: c13<1e-15: {g(be["c13"],1e-15):.1e} (E) {g(be["c13"],1e-15)/sL:.1e} (k); |dc14|<c14: {g(be["c14"],c14):.1e} (E) {g(be["c14"],c14)/sL:.1e} (k)')
    print(f'   strong coupling (power counting) E ~ M (c14 c2)^1/4 = {M*(c14*c2)**.25:.1e}, k ~ M c14^3/4 c2^-1/4 = {M*c14**.75*c2**-.25:.1e} GeV')
print('\n=== (3) RG-fed speed differences, X=c2 L^2/(16 pi^2 M^2) times O(1) kappa differences')
T={}
for L in Ls: T[L]=rge.low(rge.transfer(L))
def out(L,U=None):
    o=U or rge.low(rge.transfer(L)); return {k:max(abs(v@rge.S),abs(v@rge.F),abs(v@rge.V)) for k,v in o.items()}
for b,(c2,N) in bm.items():
    for L in Ls:
        X=c2*L**2/(k16*M**2); o=out(L,T[L]); 
        print(f'  {b} L={L:.0e} X={X:.2e} |',' '.join(f'{k}={o[k]*X:.1e}' for k in ('numt_nm','num_ne','e_gam','mu_gam','mu_e','nue_e','u_gam')))
    for k,lim in (('numt_nm',1e-29),('e_gam',6e-21),('e_gam',2.5e-20),('mu_gam',3e-11),('nue_e',2.1e-22),('u_gam',3e-23)):
        h=lambda l:np.log(out(10**l)[k]*c2*10**(2*l)/(k16*M**2)/lim)
        lo,hi=5,18; print(f'     {b}: {k}<{lim:.1e} -> L < ',(f'{10**brentq(h,lo,hi,xtol=1e-3):.1e}' if h(hi)>0 else '>1e18'))
print('\n=== (4) SUSY: W = kappa u^m S d_m S^c  -> fermion pair: (w-sp)S + kappa w S^c*; spectrum')
for kap in (.1,.1414):
    # helicity component: [[w-p, kap w],[kap w, w+p]] det=0 -> w^2(1-kap^2)=p^2
    print(f'  kappa={kap}: w/p={1/np.sqrt(1-kap**2):.5f}, 1+kappa^2/2={1+kap**2/2:.5f}')
print('  adding Dirac Yukawa m S^c nu (allowed by same quantum numbers): v=(kap w, m); w^2-p^2 = {0, kap^2 w^2+m^2}: numerically')
for kap,m,p in ((.1414,.02,1.),(.1414,.02,.01)):
    # basis (S,nu | S^c): H eq  (w-p)a_i + v_i b=0 ; (w+p) b + v_i a_i=0
    fdet=lambda w:np.linalg.det(np.array([[w-p,0,kap*w],[0,w-p,m],[kap*w,m,w+p]]))
    co=np.polyfit(np.linspace(-2,2,7),[fdet(x) for x in np.linspace(-2,2,7)],3); print('   p=%g roots w:'%p,np.sort(np.roots(co).real),' -> one root exactly w=p: massless, no 1/E term')
