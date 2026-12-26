"""Revision item 2. What the energy shift does to DESI DR2 BAO + compressed CMB, background expansion only.
Data: DESI DR2 BAO, arXiv:2503.14738 Table IV; Gaussian CMB prior on (theta*, omega_b, omega_bc), same paper, Eqs. (A1)-(A2).
Models: flat LCDM with a neutrino energy density (i) ordinary mass, (ii) effective mass of Elbers et al. (2407.10965 Eq. 7), (iii) this theory, exact E_-(p).
NOT included: CMB lensing, ISW, growth, tilt of u.  Output: rev_cosmo.out, rev_cosmo.npz"""
import numpy as np, os
from core import BEST,lm
H_=os.path.dirname(os.path.abspath(__file__)); out=open(H_+'/rev_cosmo.out','w')
def pr(*a): print(*a); print(*a,file=out)
C=299792.458; OG=2.4728e-5; T0=(4/11)**(1/3)*2.7255*8.617333e-5*(3.044/3)**.25; ONU1=OG*7/8*(4/11)**(4/3)*3.044/3      # per species, massless
X=np.linspace(.005,30,1200); F=X**2/(np.exp(X)+1); I3=np.sum(F*X)
dat=[(.295,'V',7.942,.075),(.510,13.588,.167,21.863,.425,-.459),(.706,17.351,.177,19.455,.330,-.404),(.934,21.576,.152,17.641,.193,-.416),(1.321,27.601,.318,14.176,.221,-.434),(1.484,30.512,.760,12.817,.516,-.500),(2.330,38.988,.531,8.632,.101,-.431)]
MU=np.array([.01041,.02223,.14208]); CI=np.linalg.inv(1e-9*np.array([[.006621,.12444,-1.1929],[.12444,21.344,-94.001],[-1.1929,-94.001,1488.4]]))
ag=np.geomspace(1e-7,1,1600)
def nu_mass(m): r=np.sqrt(X[:,None]**2+(ag*m/T0)**2); return ONU1*(F[:,None]*r).sum(0)/I3/ag**4
M0=3*ONU1/ag**4
def split(S,no=True):
    """normal-ordering spectrum with sum S"""
    d21,d31=BEST['d21'],BEST['d31']; lo,hi=0,S/2
    if S<=np.sqrt(d21)+np.sqrt(d31): return np.array([0,0,0.])+S/3
    for _ in range(60):
        c=(lo+hi)/2; lo,hi=(c,hi) if c+np.sqrt(c*c+d21)+np.sqrt(c*c+d31)<S else (lo,c)
    return np.array([lo,np.sqrt(lo**2+d21),np.sqrt(lo**2+d31)])
def nu_eff(S):                                   # degenerate masses, as in the DESI baseline
    return M0+np.sign(S)*(3*nu_mass(abs(S)/3)-M0) if S else M0
def nu_th(d,mu):
    mp=np.sqrt(d/2*(mu+BEST['d31']-np.array([0,BEST['d21'],BEST['d31']]))); o=0; T=T0/ag
    for q in mp: p=X[:,None]*T; sh=d*p/2-np.sqrt((d*p/2)**2+q*q); o=o+ONU1*(F[:,None]*(X[:,None]+sh/T)).sum(0)/I3/ag**4
    return o,mp
lin=np.log(ag)
def cum(y,x): return np.concatenate([[0],np.cumsum((y[1:]+y[:-1])/2*np.diff(x))])
def obs(wb,wc,h,nu,cal=(1.,1.)):
    ol=h*h-OG-nu[-1]-wb-wc; Hz=100*np.sqrt(OG/ag**4+(wb+wc)/ag**3+nu+ol); R=3*wb/(4*OG)*ag
    chi=cum(C/(Hz*ag**2)*ag,lin); chi=chi[-1]-chi; rs=cum(C/np.sqrt(3*(1+R))/(Hz*ag)  ,lin)+C/np.sqrt(3)/(Hz[0]*ag[0])
    wm=wb+wc; g1=.0783*wb**-.238/(1+39.5*wb**.763); g2=.56/(1+21.1*wb**1.81); zs=1048*(1+.00124*wb**-.738)*(1+g1*wm**g2)          # Hu & Sugiyama fit for z*
    zd=1060.*(wb/.02237)**.012                                                                                    # drag redshift, weak omega_b scaling
    f=lambda z,y:np.interp(np.log(1/(1+z)),lin,y); ths=f(zs*cal[1],rs)/f(zs*cal[1],chi); rd=f(zd,rs)*cal[0]; return Hz,chi,rd,ths,f
# calibrate the two fitting formulae on the Planck best fit: r_d=147.05 at (0.02236,0.1432,3.04) [2503.14738 Eq. 2] and 100 theta*=1.0411 at Planck 2018 parameters (from memory)
q=obs(.02236,.1432-.02236,.6736,nu_eff(.06)); c0=147.05/q[2]
a,b=.99,1.01
for _ in range(40):
    m=(a+b)/2; t=obs(.02237,.1200,.6736,nu_eff(.06),(c0,m))[3]; a,b=(m,b) if t>.010411 else (a,m)
CAL=(c0,m); pr(f'calibration factors: r_d {c0:.4f}, z* {m:.5f}')
def pred(o):
    Hz,chi,rd,ths,f=o; P=[]
    for t in dat:
        dm=f(t[0],chi)/rd; dh=C/f(t[0],Hz)/rd; P+=[(t[0]*dm*dm*dh)**(1/3)] if t[1]=='V' else [dm,dh]
    return np.array(P)
Y=[];CB=np.zeros((13,13));i=0
for t in dat:
    if t[1]=='V': Y.append(t[2]); CB[0,0]=t[3]**2; i=1
    else: Y+=[t[1],t[3]]; CB[i,i]=t[2]**2; CB[i+1,i+1]=t[4]**2; CB[i,i+1]=CB[i+1,i]=t[5]*t[2]*t[4]; i+=2
Y=np.array(Y); BI=np.linalg.inv(CB)
LB,LC=np.linalg.cholesky(BI).T,np.linalg.cholesky(CI).T
X0=np.array([.0223,.1185,.68]); SC=np.array([1.5e-4,1e-3,5e-3])
def fit(nu,y=Y,mu=MU,early=0.):
    def res(x): o=obs(x[0],x[1],x[2],nu,CAL); return np.r_[LB@(pred(o)-y),LC@(np.array([o[3],x[0],x[0]+x[1]+early])-mu)]
    x,c,_=lm(res,X0,SC*.1,tol=1e-9); return c,x
def fitS(**k):
    """profile the Elbers effective sum: returns best value and 1-sigma"""
    s=np.linspace(-.35,.2,23); c=np.array([fit(nu_eff(v),**k)[0] for v in s]); i=c.argmin(); i=min(max(i,2),len(s)-3); p=np.polyfit(s[i-2:i+3],c[i-2:i+3],2); b=-p[1]/2/p[0]; return b,1/np.sqrt(p[0]),np.polyval(p,b),s,c
ia=np.argmin(abs(ag-1/1101.))
if __name__=='__main__':
    pr('== 1. fits to the real data (13 BAO numbers + 3 CMB numbers, 3 free parameters + sum)')
    b,e,cb,s,c=fitS(); pr(f'   Elbers effective sum: {b:+.3f} +- {e:.3f} eV, chi2={cb:.2f}   (published full-likelihood value -0.101 +0.047 -0.056)')
    R={}
    for n,nu in (('ordinary mass, NO minimum 0.0587 eV',sum(nu_mass(v) for v in split(.0587))),('ordinary mass, IO minimum 0.100 eV',sum(nu_mass(v) for v in (.0,.0495,.0503))),('three massless neutrinos',M0)): R[n]=fit(nu)[0]; pr(f'   {n:42s} chi2={R[n]:.2f}  chi2-chi2(best eff)={R[n]-cb:+.2f}')
    A=[('A',1e-2,0.),('B',1e-2,.1),('5e-6, mu0=0',5e-6,0.),('1e-3, mu0^2=1',1e-3,1.)]
    for n,d,mu in A:
        nu,mp=nu_th(d,mu); e_=(nu-M0)[ia]*ag[ia]**3
        for lab,ea in (('prior read as clustering density',0.),('prior read as total early matter  ',e_)): x=fit(nu,early=ea); pr(f'   theory {n:14s} [{lab}] chi2={x[0]:.2f}  chi2-chi2(best eff)={x[0]-cb:+.2f}  minus ordinary NO {x[0]-R["ordinary mass, NO minimum 0.0587 eV"]:+.2f}   (late-time shift {-mp.sum():.4f} eV)')
    pr('== 2. effective sum that a standard analysis would report if the theory were true (noiseless data, real covariances)')
    fid=(.02223,.1194,.68); sv=[]
    def mock(nu,ea): o=obs(*fid,nu,CAL); return dict(y=pred(o),mu=np.array([o[3],fid[0],fid[0]+fid[1]+ea]))
    for S in (-.068,.06): b,e,*_=fitS(**mock(nu_eff(S),0.)); pr(f'   closure: Elbers model with {S:+.3f} eV is returned as {b:+.4f} eV')
    for n,d,mu in A:
        nu,mp=nu_th(d,mu); e_=(nu-M0)[ia]*ag[ia]**3; r=[fitS(**mock(nu,ea))[:2] for ea in (0.,e_)]
        pr(f'   theory {n:14s}: late-time shift {-mp.sum():+.4f} eV, shift at z=1100 {e_*93.14:+.4f} eV -> reported {r[0][0]:+.4f} (clustering) or {r[1][0]:+.4f} (total) eV, error {r[0][1]:.3f};  shift/one massless species at z=1100: {(nu-M0)[ia]/(M0[ia]/3):+.3f}'); sv.append((r[0][0],r[1][0],-mp.sum()))
    np.savez(H_+'/rev_cosmo.npz',s=s,c=c,sv=np.array(sv),ag=ag,A=(nu_th(1e-2,0.)[0]-M0)*ag**3*93.14,B=(nu_th(1e-2,.1)[0]-M0)*ag**3*93.14,E=(nu_eff(-.068)-M0)*ag**3*93.14)
