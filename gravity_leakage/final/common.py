"""Corrected limits after the two referee reports. Loop coefficients are unchanged (../combined/lib.py); criteria and cases are new."""
import sys; sys.dont_write_bytecode=True
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','combined'))
from grid import *          # coef, c2req, lowE, X0, ksc, table, ccrit ...
from scipy.integrate import quad
from functools import lru_cache
C6=6e-21; C13P,C13M=1.4e-15,6e-15        # GW170817 alone, independent of cosmic-ray composition
def shift(d,c,E=1e14,scale=1.,lnL=np.log(1e10/125)):
    """largest change of an averaged flavour fraction, (1:2:0) source, c_tautau=+-c ; scale multiplies the aligned loop term"""
    X2=M2-np.eye(3)*BEST['d31']; H0=(X2/(2*E)+scale*d*X2*lnL/(16*np.pi**2*V_HIGGS**2)*E)/BEST['d31']; f0=frac(H0)
    return max(np.abs(frac(H0-sg*c*E/BEST['d31']*np.diag([0,0,1.]))-f0).max() for sg in (1,-1))
SH=shift(0,2e-31)                         # what the published limit c_tautau=2e-31 does at 100 TeV
CG=np.geomspace(1e-33,1e-25,641)
def crit(d,sh=None,scale=1.):
    sh=.9999*SH if sh is None else sh
    for c in CG:
        if shift(d,c,scale=scale)>=sh: return c
    return np.nan
def k13K(l,t):     # matter-type cut-off w^2+k^2<L^2 ; method of ../referee_calculation/c13_o4b.py (O(1) estimate)
    LL,LT,TT=2/15,1/5,7/15
    def f(w):
        gl,gt=1/(w*w+l*l),1/(w*w+t*t); pp=lambda E:-(E*E-w*w)/2/(w*w+E*E)**4
        return (.5*(LL*gl+4*LT*gt+TT*gt)-.5*4*LT*w*w*gl*gt+LL*l*l*gl**2-LL*t*t*gt**2-LL*l**4*pp(l)-2*LL*t**4*pp(t))/(1+w*w)
    P=sorted({0,.3*t,t,3*t,10*t,.3*l,l,3*l,10*l,100*l}); q=sum(quad(f,a,b,epsabs=1e-13,epsrel=1e-10)[0] for a,b in zip(P,P[1:]))+quad(f,P[-1],np.inf)[0]
    return -np.log((1+l)/2)/6+2/3*np.log((1+t)/2)-16*q/(2*np.pi)
def coef2(case,c2,c14,xi=0.,sT=1.,eta=None,both=False):
    """case 'sym' (Lorentz-symmetric), 'k' (wave number, Einstein part subtracted), 'eta' (cone tilted by eta), 'full' (wave number, Einstein part kept)"""
    s=s0(c2,c14); a,b,k=coef('k' if case in('k','full') else 'O4',c2,c14,xi,sT)
    if case=='sym' and both: k=max((k,k13K(s,sT)),key=lambda q:abs(q)/(C13P if q>0 else C13M))
    if case in('eta','full'):
        e=c2 if eta is None else eta
        g=(5/24*e,e/24*(1+8*xi-24*xi*xi)) if case=='eta' else (5/3,1/3+8/3*xi-8*xi*xi); a,b=a+g[0],b+g[1]; k=coef('k',c2,c14,xi,sT)[2]
    return a,b,k
def top(fun,lim,lo=1e4,hi=1e18):
    if fun(hi)<lim: return hi
    for _ in range(70): m=np.sqrt(lo*hi); lo,hi=(m,hi) if fun(m)<lim else (lo,m)
    return lo
def lims(case,c2,d,cc,c14=2e-7,xi=0.,sT=1.,eta=None,NS=3,both=True):
    a,b,k=coef2(case,c2,c14,xi,sT,eta,both); s=np.sign(lowE(1e10,a,b)); o={}
    o['flav']=top(lambda L:abs(lowE(L,a,b)[0]),cc); o['face']=top(lambda L:abs(lowE(L,a,b)[0]),2e-31); o['f05']=top(lambda L:abs(lowE(L,a,b)[0]),crit5(d))
    o['egam']=top(lambda L:abs(lowE(L,a,b)[1]),C6 if s[1]>0 else 3e-20); o['nue']=top(lambda L:max(-lowE(L,a,b)[2],0),9e-22)
    kt=k+2*d*NS/6; o['c13']=M*np.sqrt(16*np.pi**2*(C13P if kt>0 else C13M)/abs(kt)); o['ksc']=float(ksc(c2,c14,sT*sT*c14)); o['k13']=kt; o['kVF'],o['kSF']=a,b; return o
@lru_cache(None)
def crit5(d): return crit(d,.05)
def natural(o,flav=True): return min([o['egam'],o['nue'],o['c13'],o['ksc']/3]+([o['flav']] if flav else []))
BM={'A':(1e-2,0.,2),'B':(1e-2,.1,3)}
