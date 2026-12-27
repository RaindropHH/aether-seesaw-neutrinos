"""Numbers for version 3 of the gravity paper: c_crit(delta) row with the corrected loop logarithm, old one-energy definition,
reduction factor r, muon-damped sources, and the change of the (delta, mu0^2) map. Self-contained except for the stored map."""
import os,numpy as np
from scipy.integrate import quad
v,mH,d31,d21=174.,125.,2.509e-21,7.388e-23   # GeV, GeV^2
D=(2e-6,1e-5,1e-4,1e-3,1e-2,.05); PUB=2e-31; EXPO=1/2.04          # Lambda ~ c^(1/2.04): review_response/icecube/lam.out
def ell(E,d,L=1e10):
    s=1+d; a=lambda x:x*s*s+1-x
    return quad(lambda x:.5*(1-x)*(a(x)**-1.5+s*a(x)**-2.5)*np.log(L*L/((1-x)*(mH**2+x*(1-x)*E*E*(s*s-1)/a(x)))),0,1,limit=500,points=[1e-6,1e-4,1e-2,.99])[0]
S=lambda E,d,l=None:2*E*E*d*(ell(E,d) if l is None else l)/(16*np.pi**2*v*v); l0=np.log(1e10/mH)
print('logarithm at 100 TeV, delta=.01: old %.1f, corrected %.1f ; aligned/(1/E term): old %.0f, corrected %.0f'%(l0,ell(1e5,.01),S(1e5,.01,l0),S(1e5,.01)))
# effective energy that reproduces the likelihood dilution 736-762 (icecube/final_table.out)
E=np.linspace(9e4,1.3e5,401); dil=np.array([1+S(e,.01) for e in E]); Ee=np.interp(749,dil,E); print('dilution 736-762 <-> E = %.0f-%.0f TeV, middle %.0f TeV'%(*np.interp([736,762],dil,E)/1e3,Ee/1e3))
row=np.array([PUB*(1+S(Ee,d)) for d in D]); print('delta          '+' '.join('%9g'%d for d in D)); print('new c_crit row '+' '.join('%9.1e'%c for c in row))
lik={2e-6:2.3e-31,1e-4:1.9e-30,1e-3:1.6e-29,5e-2:6.8e-28}; print('event likelihood (final_table.out, sec. 4): '+' '.join('%g:%.1e'%q for q in lik.items()))
# old definition: shift of an averaged fraction of a (1:2:0) source at 100 TeV
def U(s12=.3036,s23=.51,s13=.0217,dl=1.2*np.pi):
    a,b,c=np.sqrt([s12,s23,s13]); A,B,C=np.sqrt([1-s12,1-s23,1-s13]); e=np.exp(1j*dl)
    return np.array([[A*C,a*C,c/e],[-a*B-A*b*c*e,A*B-a*b*c*e,b*C],[a*b-A*B*c*e,-A*b-a*B*c*e,B*C]])
M2=(U()*np.array([0,d21,d31]))@U().conj().T
def f(c,E,s=0):
    h=(M2*(1+s)).astype(complex); h[2,2]-=2*c*E*E; w,q=np.linalg.eigh(h/abs(h).max()); q=abs(q)**2; return q@(q.T@np.array([1/3,2/3,0]))
sh=lambda c,E,s=0:abs(f(c,E,s)-f(0,E)).max(); g=np.geomspace(1e-32,1e-26,12001)
print('shift at 2e-31, delta=0: 100 TeV c>0 %.3f c<0 %.3f ; 60 TeV %.2f ; 1 PeV %.2f'%(sh(PUB,1e5),sh(-PUB,1e5),sh(PUB,6e4),sh(PUB,1e6)))
t=.25
for lab,l in(('old log',l0),('corrected log',None)):
    print('one-energy definition, %-13s: '%lab+' '.join('%g:%.2e/%.2e'%(d,*[next(c for c in g if sh(sg*c,1e5,S(1e5,d,l))>=t) for sg in(1,-1)]) for d in D))
print('cut-offs, case (iii) eta=c2, scaled from 4.78e10 (A), 1.64e10 (B) at 1.54e-28 (fast_mode/tables_fm.out)')
for lab,c in [('r=%g'%r,PUB*(1+r*S(Ee,.01))) for r in(1,.3,.1,.03)]+[('(0:1:0), 5 times stricter',3e-29),('own likelihood 4.4e-28',4.4e-28),('one-energy 1.2e-28',1.23e-28),('c_crit/3',.5e-28),('3 c_crit',4.5e-28),('few 1e-30: 2.2e-30',2.2e-30),('few 1e-30: 8.3e-30',8.3e-30)]:
    print('  %-28s c_crit %.1e  A %.1e  B %.1e GeV'%(lab,c,*[L*(c/1.54e-28)**EXPO for L in(4.78e10,1.64e10)]))
print('predicted |c_tautau| at 1e10 GeV: A 6.4e-30, B 5.6e-29 ; ratio to 1.5e-28: %.2f %.2f ; to 3e-29: %.2f %.2f'%(6.4e-30/1.5e-28,5.64e-29/1.5e-28,6.4e-30/3e-29,5.64e-29/3e-29))
# map: old and corrected criterion
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/gravity_leakage/'; z=np.load(R+'final/grid2.npz'); G=np.load(R+'fast_mode/grid_fm.npz'); dg,cc=z['d'],z['cc']
new=np.array([PUB*(1+S(Ee,d)) for d in dg]); ok=(dg>=1.9e-6)&(dg<=.052); q=(new/cc)**EXPO; print('map: Lambda(flavour) new/old between %.3f and %.3f ; '%(q[ok].min(),q[ok].max())+' '.join('%g:%.3f'%(d,np.interp(np.log(d),np.log(dg),q)) for d in D))
for k in G.files:
    if k[:3] in('khr','vec'):
        A=G[k].copy(); o=A[:,ok].min(-1); A[...,0]*=q[None,:]; n=A[:,ok]; w=(n.argmin(-1)==0).mean(); n=n.min(-1); print('  %-9s old %.2e-%.2e  new %.2e-%.2e  flavour limits %.3f of the map ; case at 1e11: largest delta that fails anywhere %.1e'%(k,o.min(),o.max(),n.min(),n.max(),w,dg[ok][(n<1e11).any(0)].max() if (n<1e11).any() else 0))
