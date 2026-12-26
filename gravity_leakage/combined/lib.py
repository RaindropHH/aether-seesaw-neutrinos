"""Shared pieces for steps 2-4. Units GeV unless stated. Speeds: v; deficits c=-dv. X0=L^2/(16 pi^2 M^2).
Coefficients per scheme: kVF=(v_V-v_F)/X0, kSF=(v_S-v_F)/X0 at Lambda (matter loops, verified in compare.py), k13=Dc13/X0 (aether_c13.py)."""
import sys,os,re,numpy as np
sys.dont_write_bytecode=True
H=os.path.dirname(os.path.abspath(__file__)); ROOT=H+'/../..'; sys.path[:0]=[ROOT+'/code',H+'/../calc_hidden']
from core import BEST,HBARC,pmns,V_HIGGS
import rge
from scipy.interpolate import interp1d
M=2.4e18; X0=lambda L:L*L/(16*np.pi**2*M*M)
# ---- stability c2: functions copied at run time from code/rev_tilt.py (not imported, because importing rewrites its output files)
src=open(ROOT+'/code/rev_tilt.py').read(); g=dict(np=np,BEST=BEST,HBARC=HBARC)
def cut(a,b): i=src.index(a); return src[i:src.index(b,i)]
exec('M=2.435e27; '+cut('T0=1.95','# reduced')+'\n'+cut('def d2E','pr(')+cut('X=np.linspace(.02','def growth'),g)
def c2req(d,mu): w,h,hd=g['scan'](d,mu); return (w/(3*g['M']**2*h**2*np.abs(hd))).max()
Smp=lambda d,mu:g['portal'](d,mu).sum()
s0=lambda c2,c14:np.sqrt(c2*(2-c14)/(c14*(2+3*c2)))
# ---- matter coefficients, xi in the covariant convention (conformal = 1/6)
def coef(sch,c2,c14,xi=0.,sT=1.):
    s=s0(c2,c14); D=s*(2+3*c2)
    if sch=='O4':
        H_=-2*c2*(s+5)/(3*D*(s+1)**2)-xi*4*c2*(s*s-3*s-2)/(D*(s+1)**3)+xi**2*4*c2*(17*s**3+14*s*s-s-2)/(3*D*(s+1)**4); f=-c2*(3*s*s+9*s+8)/(6*D*(s+1)**3); k13=b13(s,sT)
    elif sch=='k':
        H_=2*c2*(3*s-5)/(3*D*(s+1))-xi*8*c2*(3*s*s-1)/(D*(s+1)**2)+xi**2*8*c2*(27*s**3+33*s*s+9*s-1)/(3*D*(s+1)**3); f=-2*c2*(s+2)/(3*D*(s+1)**2); k13=b13k(s,sT)
    elif sch=='c2':  f=-5*c2/24; H_=f+c2*(1+8*xi-24*xi**2)/24; k13=b13k(s,sT)          # completion violates Lorentz invariance at O(c2): regulator cone 1+c2 (calc_physical, xi sign flipped)
    elif sch=='LV':  f=-5/3; H_=-4/3+8/3*xi-8*xi**2; k13=b13k(s,sT)                    # |k| cut-off on the Einstein part as well
    return -f,H_-f,k13
def b13(l,t): return -(20*l**4*t**2+36*l**4+15*l**3*t**3+36*l**3*t-5*l**2*t**4-24*l**2*t**2+21*l*t**3+21*t**4)/(30*l**3*t**3*(l+t))
def b13k(l,t): return -l/3+4*t/3-3/(5*l)-12/(5*t)+8/(5*(l+t))
def ksc(c2,c14,c1=None):
    """s-wave unitarity, strong*.py/unitarity.py of calc_physical: 3.5 M c14^3/4 c2^-1/4 (c1>=c2), 2.4 (c1/c2)^1/2 x same (c1<<c2)"""
    c1=c14 if c1 is None else c1; return M*c14**.75*c2**-.25*np.minimum(3.54,2.4*np.sqrt(c1/c2))
# ---- running
f=H+'/transfer.npz'
if not os.path.exists(f):
    Ls=np.geomspace(1e5,1e17,25); R=[]
    for L in Ls: o=rge.low(rge.transfer(L)); R.append([[o[k]@v for v in (rge.S,rge.F,rge.V)] for k in ('numt_nm','e_gam','nue_e')])
    np.savez(f,L=Ls,R=np.array(R))
z=np.load(f); TR=interp1d(np.log(z['L']),z['R'],axis=0,kind='cubic',fill_value='extrapolate')
def lowE(L,kVF,kSF):
    """low-energy differences: v_mu(nu)-v_tau(nu), v_gamma-v_e, v_e-v_nue"""
    c=np.array([kVF-kSF,kVF,0.]); return X0(L)*(TR(np.log(L))@c)
# ---- flavour criterion: smallest |c_tautau| that shifts an averaged flavour fraction by `sh`, (1:2:0) source, normal ordering
U=pmns(**{k:BEST[k] for k in ('s12','s13','s23','dcp')}); M2=(U*np.array([0,BEST['d21'],BEST['d31']]))@U.conj().T
def frac(Hm): w,Q=np.linalg.eigh(Hm); P=np.abs(Q)**2; return P@(P.T@(np.array([1,2,0])/3))
def ccrit(d,sh=.05,E=1e14,lnL=np.log(1e10/125)):
    X2=M2-np.eye(3)*BEST['d31']; H0=X2/(2*E)+d*X2*lnL/(16*np.pi**2*V_HIGGS**2)*E; H0=H0/BEST['d31']; f0=frac(H0); r=[]
    for c in np.geomspace(1e-34,1e-25,361):
        m=max(np.abs(frac(H0-sg*c*E/BEST['d31']*np.diag([0,0,1.]))-f0).max() for sg in (1,-1))
        if m>sh: return c
    return np.nan
LIM=dict(gam_fast=6e-21,e_fast=3e-20,nu_fast=9e-22,c13p=1.4e-15,c13m=4e-15)
def lam_max(fun,lim,lo=1e5,hi=1e17):
    """largest L with fun(L)<lim; fun rising"""
    if fun(hi)<lim: return hi
    if fun(lo)>lim: return lo
    for _ in range(60):
        m=np.sqrt(lo*hi); lo,hi=(m,hi) if fun(m)<lim else (lo,m)
    return lo
def limits(sch,c2,c14,d,cc,xi=0.,sT=1.,NS=3):
    a,b,k=coef(sch,c2,c14,xi,sT); o={}
    o['tau']=lam_max(lambda L:abs(lowE(L,a,b)[0]),cc)
    s=np.sign(lowE(1e10,a,b)); o['egam']=lam_max(lambda L:abs(lowE(L,a,b)[1]),LIM['gam_fast'] if s[1]>0 else LIM['e_fast'])
    o['nue']=lam_max(lambda L:max(-lowE(L,a,b)[2],0),LIM['nu_fast'])
    kt=k+ (2*d*NS/6 if sch in('O4','k') else 0)                   # S loop, 2 delta N_S L^2/(96 pi^2): same sign for both benchmarks
    o['c13']=M*np.sqrt(16*np.pi**2*(LIM['c13p'] if kt>0 else LIM['c13m'])/abs(kt)); o['c13sign']=np.sign(kt)
    o['ksc']=float(ksc(c2,c14,sT**2*c14)); o['gm_iron']=M*np.sqrt(16*np.pi**2*9.2e-21/abs(a)); o['gm_proton']=M*np.sqrt(16*np.pi**2*1.4e-23/abs(a)); return o
