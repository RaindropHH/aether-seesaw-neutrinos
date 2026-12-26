import sys; sys.dont_write_bytecode=True
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','combined'))
from lib import *
from scipy.integrate import quad
from scipy.optimize import brentq
print('== 0 reproduce headline flavour/e-gamma/c13 at xi=0')
B={'A':(1e-2,0.,2),'B':(1e-2,.1,3)}; C2={n:c2req(d,m) for n,(d,m,_) in B.items()}; cc=ccrit(1e-2); print(C2,cc)
for n in B:
    for s in('O4','k','c2','LV'): o=limits(s,C2[n],2e-7,1e-2,cc,NS=B[n][2]); print(n,s,{k:'%.1e'%v for k,v in o.items()})
print('== 1 calibrate flavour criterion on the published c_tautau=2e-31 (delta=0, no aligned term)')
def shift(d,c,E=1e14,lnL=np.log(1e10/125),sg=1,scale=1.):
    X2=M2-np.eye(3)*BEST['d31']; H0=X2/(2*E)+scale*d*X2*lnL/(16*np.pi**2*V_HIGGS**2)*E; H0=H0/BEST['d31']; f0=frac(H0)
    return np.abs(frac(H0-sg*c*E/BEST['d31']*np.diag([0,0,1.]))-f0).max()
for E in(6e13,1e14,1e15,2e15): print('E=%.0e eV'%E,'max shift of a fraction for c=+-2e-31: %.3f %.3f'%(shift(0,2e-31,E),shift(0,2e-31,E,sg=-1)))
s0_=max(shift(0,2e-31),shift(0,2e-31,sg=-1)); 
for sh in(.05,.2,min(s0_,.99)*.999):
    c=ccrit(1e-2,sh); print('shift %.3f -> c_crit(delta=.01)=%.2e'%(sh,c),{n+s:'%.1e'%limits(s,C2[n],2e-7,1e-2,c,NS=B[n][2])['tau'] for n in B for s in('O4','k','c2','LV')})
print('dependence of c_crit(0.01) on the size of the aligned loop term (counterterm):')
def cc2(scale,sh=.05):
    for c in np.geomspace(1e-34,1e-25,361):
        if max(shift(1e-2,c,sg=1,scale=scale),shift(1e-2,c,sg=-1,scale=scale))>sh: return c
for sc in(1,.3,.1,0,-1): print('   aligned term x',sc,'%.1e'%cc2(sc))
print('== 2 c2 cosmology limit: effect of the log-flat prior [-13,0.1] of 2005.14705')
lo=-13.
for lab,ul in(('massless',-3.2),('massive',-2.8)):
    step=lo+(ul-lo)/.95
    def G(ls):   # likelihood exp(-c2^2/2s^2)
        f=lambda x:np.exp(-10**(2*x)/(2*10**(2*ls))); x=np.linspace(lo,.1,40001); y=f(x); cum=np.cumsum(y); return np.interp(.95,cum/cum[-1],x)-ul
    ls=brentq(G,-6,-1); 
    def Gl(ls):  # exp(-c2/s)
        x=np.linspace(lo,.1,40001); y=np.exp(-10**(x-ls)); cum=np.cumsum(y); return np.interp(.95,cum/cum[-1],x)-ul
    l2=brentq(Gl,-6,-1)
    s=10**ls; e=10**l2
    print(lab,'quoted %.2e | sharp-edge likelihood: edge %.2e | gaussian sigma %.2e, flat-prior 95%% %.2e, Delta chi2 at A %.2f B %.2f | exponential: Delta chi2 A %.2f B %.2f'%(10**ul,10**step,s,1.96*s,(C2['A']/s)**2,(C2['B']/s)**2,2*C2['A']/e,2*C2['B']/e))
print('== 3 gravitational Cherenkov, Moore-Nelson eq 3.4/4.1: n-1<sqrt(mpl^2/(p^3 t)), p=0.1E/A')
mpl=1.22e19; kpc=1.57e35
for lab,E,A,D in(('their galactic p',3e11,1,10),('p 3e11, 10 Mpc',3e11,1,1e4),('p 1e11, 50 Mpc',1e11,1,5e4),('p 1e10, 100 Mpc',1e10,1,1e5),('N 1e11, 50 Mpc',1e11,14,5e4),('Fe 3e11, 10 Mpc',3e11,56,1e4),('Fe 3e11, 10 kpc',3e11,56,10)):
    x=np.sqrt(mpl**2/((.1*E/A)**3*D*kpc)); print('  %-20s n-1<%.1e  c13>-%.1e'%(lab,x,2*x),{n+s:'%.1e'%(M*np.sqrt(16*np.pi**2*2*x/abs(coef(s,C2[n],2e-7)[2]))) for n in B for s in('O4','k')})
print('  their Z-burst neutrino: 3e11 GeV point-like, 2 Gpc: %.1e'%np.sqrt(mpl**2/((3e11)**3*3e41)))
print('== 4 c14 at the pulsar value, s_T=1')
for n in B:
    for c14 in(2e-7,3.2e-9): print(n,c14,'k_sc(s_T=1)=%.1e'%ksc(C2[n],c14),{s:'%.1e'%min(v for k,v in limits(s,C2[n],c14,1e-2,cc,NS=B[n][2]).items() if k in('tau','egam','nue','c13','ksc')) for s in('O4','k')})
print('== 5 completion Lorentz violation at the size of delta instead of c2 (regulator cone 1+eta, eta=0.01)')
for n in B:
    f,Sx=5*1e-2/24,1e-2/24*6-1e-2*5/24*1
    a=5*1e-2/24; b=1e-2/24
    print(n,'flavour %.1e  e-gamma %.1e'%(lam_max(lambda L:abs(lowE(L,a,b)[0]),cc),lam_max(lambda L:abs(lowE(L,a,b)[1]),6e-21)))
print('== 6 Lambda=1e11 with O4: smallest delta that passes flavour, xi=0 and xi=1')
for xi in(0.,1.):
    for d in(1e-5,1e-4,3e-4,1e-3,1e-2,5e-2):
        a,b,k=coef('O4',c2req(d,0.),2e-7,xi); print('  xi',xi,'delta %.0e'%d,'ratio to c_crit %.2f'%(abs(lowE(1e11,a,b)[0])/ccrit(d)))
