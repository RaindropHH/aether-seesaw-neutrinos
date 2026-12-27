"""full DES Y1 3x2pt likelihood (cobaya native, data of public CosmoMC) with P(k,z) from the public 2019 EFTCAMB, nuisance parameters marginalised (Gauss-Newton + Laplace).
As in EFTCosmoMC with default flags: nonlinear matter P(k) (halofit_version=5), GR lensing equation (wl_use_weyl=F)."""
import sys,os,logging,shutil; logging.disable(logging.ERROR); import numpy as np
from cobaya.component import get_component_class
from scipy.interpolate import RectBivariateSpline,CubicSpline
from oldcamb import run; from oldbg import BG,H0of
HERE=os.path.dirname(os.path.abspath(__file__))
if not os.path.exists(HERE+'/data/des_data'): os.symlink(HERE+'/public_code/EFTCosmoMC/data/DES',HERE+'/data/des_data')
class Prov: pass
NU=['DES_b%d'%i for i in range(1,6)]+['DES_m%d'%i for i in range(1,5)]+['DES_DzL%d'%i for i in range(1,6)]+['DES_DzS%d'%i for i in range(1,5)]+['DES_AIA','DES_alphaIA']
Q0=np.array([1.45,1.55,1.65,1.8,2.]+[.012]*4+[.001,.002,.001,.003,0.]+[-.001,-.019,.009,-.018]+[.5,0.]); PM=np.array([0]*5+[.012]*4+[.001,.002,.001,.003,0.]+[-.001,-.019,.009,-.018]+[0,0]); PS=np.array([1e9]*5+[.023]*4+[.008,.007,.007,.01,.01]+[.016,.013,.011,.022]+[2.9,2.9]); ST=np.array([.05]*5+[.01]*4+[.005]*9+[.2,.5])
ZT=np.array([0,.1,.2,.3,.4,.55,.7,.85,1.,1.25,1.5,1.8,2.2,2.7,3.5])
class PKI:
    def __init__(s,z,k,P):   # P (nz,nk) at k in 1/Mpc ; power-law extrapolation in k
        kk=np.r_[k,np.geomspace(k[-1]*1.2,4000,12)]; L=np.log(P); sl=(L[:,-1]-L[:,-6])/(np.log(k[-1])-np.log(k[-6])); L=np.hstack([L,L[:,-1:]+sl[:,None]*np.log(kk[len(k):]/k[-1])[None]]); s.kmax=3000.; s.f=RectBivariateSpline(z,np.log(kk),L)
    def P(s,z,k,grid=None):
        z=np.atleast_1d(z); k=np.atleast_1d(k)
        if grid is None: grid=(z.ndim==1 and k.ndim==1 and len(z)>1 and len(k)>1 and len(z)!=len(k))
        return np.squeeze(np.exp(s.f(z,np.log(k),grid=grid)))
def lik():
    cl=get_component_class('des_y1.joint',kind='likelihood'); d={a:b for a,b in cl.get_defaults().items() if a not in('params','prior')}; d['path']=HERE+'/data/des_data'
    type(cl).__name__; cl.is_installed=classmethod(lambda c,**k:True)
    L=cl(d,packages_path=HERE,name='desy1',standalone=False); L.provider=Prov(); return L
def theory(x,ton,c2,eta,mnu=0.,th=1):
    H0=H0of(x[0],x[1],x[2],c2,eta,mnu); n=len(ZT); ex='\n'.join('transfer_redshift(%d)=%g\ntransfer_filename(%d)=tr%d.dat\ntransfer_matterpower(%d)=mp%d.dat'%(i+1,z,i+1,i+1,i+1,i+1) for i,z in enumerate(ZT[::-1]))
    a=run(th=th,H0=H0,ombh2=x[1],omch2=x[2],As=np.exp(x[3])*1e-10,ns=x[4],tau=x[5],lam=c2,eta=eta,ton=ton,mnu=mnu,nl=3,kmax=6000,lmax=2200,keep=True,PKZ=ex,kpk=15,npk=n)
    P=[np.loadtxt(a['dir']+'/o_mp%d.dat'%(i+1)) for i in range(n)][::-1]; shutil.rmtree(a['dir']); h=H0/100; k=P[0][:,0]*h; b=BG(H0,x[1],x[2],c2,eta,mnu)
    a.update(pk=PKI(ZT,k,np.array([p[:,1] for p in P])/h**3),bg=b,H0=H0,Om=(x[1]+x[2]+(mnu/94.07*(3.046/3)**.75))/h**2); return a
def chi2(L,t,full=False):
    """returns -2 ln of the marginalised likelihood (constant dropped), best chi2, nuisance"""
    zz=np.linspace(0,4,400); b=t['bg']; Hz=100*np.sqrt(b.E2(1/(1+zz)))/299792.458; f=CubicSpline(zz,1/Hz).antiderivative(); p=L.provider
    p.get_param=lambda n:{'H0':t['H0'],'omegam':t['Om']}[n]; p.get_comoving_radial_distance=lambda z:f(z)-f(0); p.get_Hubble=lambda z,units='':100*np.sqrt(b.E2(1/(1+z)))/(299792.458 if 'Mpc' in units and 'km' not in units else 1); p.get_Pk_interpolator=lambda *a,**k:t['pk']
    def vec(q):
        v=dict(zip(NU,q)); g=lambda s,n:[v[s+str(i)] for i in range(1,n+1)]
        return L.make_vector(L.get_theory(t['pk'],None,bin_bias=g('DES_b',5),wl_photoz_errors=g('DES_DzS',4),lens_photoz_errors=g('DES_DzL',5),shear_calibration_parameters=g('DES_m',4),intrinsic_alignment_A=v['DES_AIA'],intrinsic_alignment_alpha=v['DES_alphaIA'],intrinsic_alignment_z0=.62))
    q=Q0.copy(); d=L.data_vector; Ci=L.covinv; c=np.inf
    for it in range(5):
        v=vec(q); J=np.array([(vec(q+ST*(np.arange(20)==i))-v)/ST[i] for i in range(20)]).T; r=d-v; new=r@Ci@r+(((q-PM)/PS)**2).sum(); H=J.T@Ci@J+np.diag(1/PS**2)
        if it and c-new<.02: c=min(c,new); break
        c=new; q=q+np.linalg.solve(H,J.T@Ci@r-(q-PM)/PS**2); q[18:]=np.clip(q[18:],-5,5)
    return c+np.linalg.slogdet(H)[1],c,q
if __name__=='__main__':
    import time; from emdesign import X0; L=lik(); t0=time.time(); t=theory(X0,1e-8,1e-9,1e-9); print(t.get('err'),t['s8'],t['Om'],'%.0fs'%(time.time()-t0)); print(chi2(L,t),'%.0fs'%(time.time()-t0),'n data',len(L.data_vector))
