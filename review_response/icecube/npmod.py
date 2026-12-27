"""Flavour composition at Earth with mass term, aligned loop term and a pure c_tautau.
H = M^2/2E - r chat E - c E P_tautau (paper's Hamiltonian; M^2 = U diag(0,d21,d31) U^dag up to a multiple of 1),
chat = delta(-M^2+const) ell(E)/(16 pi^2 v^2).  2E H = M^2 (1+s(E)) - 2 c E^2 P_tautau, s = 2E^2 delta ell_r(E)/(16 pi^2 v^2).
Because M^2 -> (M^2)^* for antineutrinos and c is real, H(anti)=H^*, so nu and antinu have the same averaged probabilities."""
from hese_like import *
from loop import ell
from functools import lru_cache
EV=ET*1e9; V=174e9
NF6=dict(NO=((.308,.0115),(.470,.015),(.02215,.00057),(212,33),7.49e-5,2.513e-3),IO=((.308,.0115),(.550,.0135),(.02231,.00056),(274,24),7.49e-5,-2.484e-3+7.49e-5)) # NuFIT 6.0 (2410.05380, with SK); IO: d31=d32+d21
NF5=dict(NO=((.304,.0125),(.570,.021),(.02221,.00065),None,7.42e-5,2.514e-3))                                                             # values in 2111.04654
def pmns(s12,s23,s13,d):
    a,c,b=np.sqrt([s12,s23,s13]); ca,cc,cb=np.sqrt([1-s12,1-s23,1-s13]); e=np.exp(1j*d)
    return np.array([[ca*cb,a*cb,b/e],[-a*cc-ca*c*b*e,ca*cc-a*c*b*e,c*cb],[a*c-ca*cc*b*e,-ca*c-a*cc*b*e,cc*cb]])
def osc_set(tab,order,n,freedcp=False,octant=False,seed=1):
    """n quasi-random draws of mixing parameters -> list of M^2 matrices (eV^2)"""
    t=tab[order]; u=qmc.Sobol(4,seed=seed).random(n) if n>1 else np.full((1,4),.5); g=gauss.ppf(np.clip(u,1e-6,1-1e-6)); out=[]
    for i in range(n):
        s12,s23,s13=[t[k][0]+t[k][1]*g[i,k] for k in range(3)]
        if octant: s23=.43+.16*u[i,1]
        d=2*np.pi*u[i,3] if (t[3] is None or freedcp) else np.radians(t[3][0]+t[3][1]*g[i,3])
        U=pmns(s12,s23,s13,d); out.append((U*np.array([0,t[4],t[5]]))@U.conj().T)
    return np.array(out)
@lru_cache(None)
def logs(d,mode): return np.full(len(ET),np.log(1e10/125)) if mode=='paper' else np.array([ell(E,d) for E in ET])
def saligned(d,r=1.,mode='loop',kappa=None):
    """s(E). uniform reduction r, or (kappa given) constant counterterm: ell -> ell(E)-kappa"""
    if d==0: return np.zeros(len(ET))
    l=logs(d,mode); l=r*l if kappa is None else l-kappa; return 2*EV**2*d*l/(16*np.pi**2*V**2)
def probs(M2,s,c):
    """M2[n,3,3], s[E], c scalar -> P[n,E,beta,alpha] averaged"""
    h=M2[:,None]*(1+s)[None,:,None,None]; h=h.copy(); h[...,2,2]-=2*c*EV**2
    h/=(np.abs(h).max((-1,-2))+1e-300)[...,None,None]; w,Q=np.linalg.eigh(h); q=np.abs(Q)**2; return q@np.swapaxes(q,-1,-2)
def fracs(Pr,x): return Pr@np.array([x,1-x,0.])                                                                # [n,E,beta]
def Fof(f): return np.broadcast_to(3*f.T[None],(2,3,len(ET)))                                                 # f[E,beta] -> F
def avgcomp(f,g=2.9,lo=6e4,hi=2e6):
    w=np.where((ET>=lo)&(ET<=hi),ET**(1-g),0); a=(w[:,None]*f).sum(0)/w.sum(); return np.broadcast_to(a,f.shape)
